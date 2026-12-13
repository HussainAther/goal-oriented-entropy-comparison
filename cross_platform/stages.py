"""Execution adapters for the eight scientific stages."""

import json
import shutil
import sys

from pathlib import Path

import numpy as np

from cross_platform.isolation import (
    snapshot_repository,
    remove_generated_outputs,
    run_logged,
    run_python,
    collect_outputs,
    require,
    sha256,
    write_json_exclusive,
)

from cross_platform.contracts import (
    CONTRACTS,
    compare_stage,
)

from cross_platform.comparison import (
    read_csv,
    compare_tables,
)

from cross_platform.acceptance import ACCEPTANCE

COMPARTMENT = Path("code/compartment")
COMPARATOR = Path("code/comparator")

RUNNERS = {
    "synthetic_original":
        COMPARTMENT / "run_benchmark.py",
    "synthetic_trajectory":
        COMPARTMENT / "run_state_sensitivity.py",
    "synthetic_prospective":
        COMPARTMENT / "run_target_confirmation.py",
    "ecological_bootstrap":
        COMPARATOR / "run_bootstrap_robustness.py",
    "geometry":
        COMPARTMENT / "run_geometry_validation.py",
    "elementary":
        COMPARTMENT / "run_elementary_verification.py",
}


def prefixed_outputs(prefix, suffixes):
    return [
        COMPARTMENT / f"{prefix}_{suffix}"
        for suffix in suffixes
    ]


def stage_outputs(stage):
    if stage in CONTRACTS:
        return sorted({
            Path(contract.path)
            for contract in CONTRACTS[stage]
        })

    if stage == "geometry":
        return prefixed_outputs(
            "geometry_validation",
            ["cases.csv", "pointwise.csv", "summary.csv"],
        )

    if stage == "independent_numerical":
        return prefixed_outputs(
            "independent_verification",
            [
                "cases.csv",
                "levels.csv",
                "trajectories.csv",
                "initial_residuals.csv",
                "summary.csv",
                "convergence_summary.csv",
                "failures.csv",
                "environment.json",
            ],
        )

    if stage == "elementary":
        return prefixed_outputs(
            "elementary_verification",
            [
                "cases.csv",
                "pointwise.csv",
                "summary.csv",
                "failures.csv",
                "environment.json",
            ],
        )

    raise ValueError(f"Unknown stage: {stage}")


def check_scientific_findings(stage, root):
    root = Path(root)

    if stage == "synthetic_prospective":
        summary = read_csv(
            root / COMPARTMENT
            / "target_confirmation_summary.csv"
        ).set_index("comparison")

        divergence = summary.loc[
            "auc_delta_divergence"
        ]

        trajectory = summary.loc[
            "auc_delta_trajectory"
        ]

        require(
            divergence["estimate"] > 0
            and divergence["ci_low"] > 0
            and trajectory["estimate"] < 0
            and trajectory["ci_high"] < 0,
            "Prespecified target reversal not reproduced.",
        )

        return {
            "prespecified_reversal_supported": True
        }

    if stage == "ecological_bootstrap":
        summary = read_csv(
            root / COMPARATOR
            / "bootstrap_robustness_summary.csv"
        )

        primary = summary[
            summary["comparator"] == "fisher_norm"
        ]

        require(
            len(primary) == 8,
            "Incorrect primary interval inventory.",
        )

        require(
            (
                (primary["ci_low"] <= 0)
                & (primary["ci_high"] >= 0)
            ).all(),
            "Primary ecological interpretation changed.",
        )

        return {
            "primary_intervals_include_zero": True,
            "primary_intervals": len(primary),
        }

    return {}


def compare_original(reference, regenerated, scratch):
    """Handle the known historical cases.csv schema difference."""

    relative = COMPARTMENT / "cases.csv"

    archived = read_csv(reference / relative)
    current = read_csv(regenerated / relative)

    require(
        set(current.columns) - set(archived.columns)
        == {"state_error1"},
        "Unexpected original benchmark schema evolution.",
    )

    require(
        not (set(archived.columns) - set(current.columns)),
        "Missing historical benchmark fields.",
    )

    trajectory_reference = read_csv(
        reference / COMPARTMENT
        / "state_sensitivity_cases.csv"
    )

    extra = compare_tables(
        trajectory_reference,
        current,
        keys=["split", "case_id"],
        numeric_fields={
            "state_error1": "trajectory_error"
        },
        expected_rows=336,
    )

    require(
        extra["passed"],
        "Original trajectory-error comparison failed.",
    )

    identity = current["max_identity_error"].to_numpy(float)

    require(
        np.isfinite(identity).all()
        and (identity >= 0).all()
        and (identity <= 1e-9).all(),
        "Bregman identity acceptance failed.",
    )

    # Preserve the complete regenerated CSV.
    # Construct a separate historical-schema comparison view.
    for path in stage_outputs("synthetic_original"):
        destination = scratch / path
        destination.parent.mkdir(
            parents=True, exist_ok=True
        )

        if path == relative:
            current[archived.columns].to_csv(
                destination,
                index=False,
                float_format="%.17g",
            )
        else:
            shutil.copy2(
                regenerated / path,
                destination,
            )

    result = compare_stage(
        "synthetic_original",
        reference,
        scratch,
    )

    result["additional_trajectory_error"] = extra
    result["maximum_identity_error"] = float(
        identity.max()
    )

    return result


def check_additional_acceptance(stage, root):
    """Enforce remaining scientific execution safeguards."""

    root = Path(root)
    result = {}

    if stage in (
        "synthetic_original",
        "synthetic_trajectory",
        "synthetic_prospective",
    ):
        filenames = {
            "synthetic_original": "cases.csv",
            "synthetic_trajectory":
                "state_sensitivity_cases.csv",
            "synthetic_prospective":
                "target_confirmation_cases.csv",
        }

        cases = read_csv(
            root / COMPARTMENT / filenames[stage]
        )

        identity = cases[
            "max_identity_error"
        ].to_numpy(float)

        require(
            np.isfinite(identity).all()
            and (identity >= 0).all()
            and (identity <= 1e-9).all(),
            "Synthetic Bregman identity check failed.",
        )

        result["maximum_identity_error"] = float(
            identity.max()
        )

    if stage == "ecology":
        metrics = read_csv(
            root / COMPARATOR / "matched_metrics.csv"
        )

        losses = metrics["log_loss"].to_numpy(float)

        require(
            np.isfinite(losses).all()
            and (losses >= 0).all(),
            "Invalid ecological log-loss values.",
        )

        result["finite_log_loss_records"] = len(losses)

    if stage == "geometry":
        cases = read_csv(
            root / COMPARTMENT
            / "geometry_validation_cases.csv"
        )

        fields = [
            field for field in cases.columns
            if field.startswith(
                "reconstruction_error_"
            )
        ]

        require(
            len(fields) == 8,
            "Geometry reconstruction inventory mismatch.",
        )

        errors = cases[fields].to_numpy(float)

        require(
            np.isfinite(errors).all()
            and (errors >= 0).all(),
            "Invalid geometry reconstruction errors.",
        )

        result["reconstruction_records"] = int(
            errors.size
        )

        result["maximum_reconstruction_error"] = float(
            errors.max()
        )

    if stage == "independent_numerical":
        metadata = json.loads(
            (
                root / COMPARTMENT
                / "independent_verification_environment.json"
            ).read_text()
        )

        require(
            metadata["expected_configurations"] == 1336
            and metadata["completed_configurations"] == 1336
            and metadata["failure_records"] == 0
            and metadata["numerical_acceptance_passed"] is True,
            "Independent reconstruction metadata failed.",
        )

        require(
            metadata["solver"] == "Radau"
            and metadata["solver_rtol"] == 1e-12
            and metadata["solver_atol"] == 1e-14
            and metadata["shift_fractions"] == [
                .04, .02, .01, .005, .0025
            ],
            "Independent reconstruction settings changed.",
        )

        result["completed_configurations"] = 1336

        # This count follows from the fixed algorithm.
        # It is not a separately instrumented solver-call count.
        result["expected_integrations"] = 1336 * 12

    return result


def check_additional_acceptance(stage, root):
    """Enforce remaining scientific execution safeguards."""

    root = Path(root)
    result = {}

    if stage in (
        "synthetic_original",
        "synthetic_trajectory",
        "synthetic_prospective",
    ):
        filenames = {
            "synthetic_original": "cases.csv",
            "synthetic_trajectory":
                "state_sensitivity_cases.csv",
            "synthetic_prospective":
                "target_confirmation_cases.csv",
        }

        cases = read_csv(
            root / COMPARTMENT / filenames[stage]
        )

        identity = cases[
            "max_identity_error"
        ].to_numpy(float)

        require(
            np.isfinite(identity).all()
            and (identity >= 0).all()
            and (identity <= 1e-9).all(),
            "Synthetic Bregman identity check failed.",
        )

        result["maximum_identity_error"] = float(
            identity.max()
        )

    if stage == "ecology":
        metrics = read_csv(
            root / COMPARATOR / "matched_metrics.csv"
        )

        losses = metrics["log_loss"].to_numpy(float)

        require(
            np.isfinite(losses).all()
            and (losses >= 0).all(),
            "Invalid ecological log-loss values.",
        )

        result["finite_log_loss_records"] = len(losses)

    if stage == "geometry":
        cases = read_csv(
            root / COMPARTMENT
            / "geometry_validation_cases.csv"
        )

        fields = [
            field for field in cases.columns
            if field.startswith(
                "reconstruction_error_"
            )
        ]

        require(
            len(fields) == 8,
            "Geometry reconstruction inventory mismatch.",
        )

        errors = cases[fields].to_numpy(float)

        require(
            np.isfinite(errors).all()
            and (errors >= 0).all(),
            "Invalid geometry reconstruction errors.",
        )

        result["reconstruction_records"] = int(
            errors.size
        )

        result["maximum_reconstruction_error"] = float(
            errors.max()
        )

    if stage == "independent_numerical":
        metadata = json.loads(
            (
                root / COMPARTMENT
                / "independent_verification_environment.json"
            ).read_text()
        )

        require(
            metadata["expected_configurations"] == 1336
            and metadata["completed_configurations"] == 1336
            and metadata["failure_records"] == 0
            and metadata["numerical_acceptance_passed"] is True,
            "Independent reconstruction metadata failed.",
        )

        require(
            metadata["solver"] == "Radau"
            and metadata["solver_rtol"] == 1e-12
            and metadata["solver_atol"] == 1e-14
            and metadata["shift_fractions"] == [
                .04, .02, .01, .005, .0025
            ],
            "Independent reconstruction settings changed.",
        )

        result["completed_configurations"] = 1336

        # This count follows from the fixed algorithm.
        # It is not a separately instrumented solver-call count.
        result["expected_integrations"] = 1336 * 12

    return result


def execute_stage(stage, reference, workspace):
    reference = Path(reference).resolve()
    workspace = Path(workspace).resolve()

    execution = workspace / "execution" / stage
    destination = workspace / "evidence" / stage
    logs = workspace / "logs"

    snapshot_repository(reference, execution)

    outputs = stage_outputs(stage)

    result = {
        "stage": stage,
        "passed": False,
        "commands": [],
        "evidence": [],
    }

    generated_root = execution

    try:
        if stage == "independent_numerical":
            generated_root = (
                workspace / "independent_generated"
            )

            status = run_logged(
                stage,
                [
                    sys.executable,
                    "-u",
                    "-m",
                    "cross_platform.independent_runner",
                    "--reference",
                    str(execution),
                    "--destination",
                    str(generated_root / COMPARTMENT),
                ],
                execution,
                logs,
            )

            result["commands"].append(status)

        else:
            remove_generated_outputs(
                reference,
                execution,
                outputs,
            )

            if stage == "elementary":
                relative = (
                    COMPARTMENT
                    / "independent_verification_trajectories.csv"
                )

                source = (
                    workspace / "evidence"
                    / "independent_numerical"
                    / relative
                )

                require(
                    source.is_file(),
                    "Regenerated independent trajectories missing.",
                )

                target = execution / relative

                shutil.copy2(source, target)

                require(
                    sha256(source) == sha256(target),
                    "Trajectory transfer checksum mismatch.",
                )

                result["trajectory_input_sha256"] = (
                    sha256(source)
                )

            if stage == "ecology":
                for step in (
                    "perturbation",
                    "features",
                    "confirmation",
                    "comparator",
                    "figures",
                ):
                    status = run_logged(
                        f"ecology_{step}",
                        ["sh", "run_stages.sh", step],
                        execution,
                        logs,
                    )

                    result["commands"].append(status)

                    if not status["passed"]:
                        break

            else:
                status = run_python(
                    stage,
                    RUNNERS[stage],
                    execution,
                    logs,
                )

                result["commands"].append(status)

        require(
            all(
                status["passed"]
                for status in result["commands"]
            ),
            "Scientific runner failed.",
        )

        if stage == "synthetic_original":
            comparison = compare_original(
                reference,
                generated_root,
                workspace / "comparison_view",
            )

        elif stage in CONTRACTS:
            comparison = compare_stage(
                stage,
                reference,
                generated_root,
            )

        else:
            comparison = ACCEPTANCE[stage](
                reference,
                generated_root,
            )

        result["comparison"] = comparison

        require(
            comparison["passed"],
            "Scientific comparison failed.",
        )

        result["findings"] = check_scientific_findings(
            stage,
            generated_root,
        )

        result["additional_acceptance"] = (
            check_additional_acceptance(
                stage, generated_root
            )
        )

        result["additional_acceptance"] = (
            check_additional_acceptance(
                stage, generated_root
            )
        )

        result["passed"] = True

    except Exception as error:
        result["error"] = repr(error)

    finally:
        available = [
            path for path in outputs
            if (generated_root / path).is_file()
        ]

        result["missing_outputs"] = [
            str(path) for path in outputs
            if path not in available
        ]

        if result["missing_outputs"]:
            result["passed"] = False

        try:
            result["evidence"] = collect_outputs(
                generated_root,
                destination,
                available,
            )

            if stage == "ecology":
                intermediate = []

                for directory in (
                    "perturbation",
                    "features",
                    "confirmation",
                ):
                    stage_directory = (
                        execution / "code" / directory
                    )

                    for file in sorted(
                        stage_directory.glob("*.csv")
                    ):
                        if file.is_file():
                            intermediate.append(
                                file.relative_to(execution)
                            )

                result["ecological_intermediate_evidence"] = (
                    collect_outputs(
                        execution,
                        workspace / "intermediate" / stage,
                        intermediate,
                    )
                )

            if stage == "ecology":
                intermediate = []

                for directory in (
                    "perturbation",
                    "features",
                    "confirmation",
                ):
                    stage_directory = (
                        execution / "code" / directory
                    )

                    for file in sorted(
                        stage_directory.glob("*.csv")
                    ):
                        if file.is_file():
                            intermediate.append(
                                file.relative_to(execution)
                            )

                result["ecological_intermediate_evidence"] = (
                    collect_outputs(
                        execution,
                        workspace / "intermediate" / stage,
                        intermediate,
                    )
                )

        except Exception as error:
            result["passed"] = False
            result["collection_error"] = repr(error)

        write_json_exclusive(
            workspace / "results" / f"{stage}.json",
            result,
        )

    return result
