"""Explicit scientific comparison contracts."""

from dataclasses import dataclass, field
from pathlib import Path

from cross_platform.comparison import (
    compare_tables,
    read_csv,
    require,
)


COMPARTMENT = Path("code/compartment")
COMPARATOR = Path("code/comparator")

PARAMETERS = (
    "alpha", "beta", "k", "K", "rho",
    "x10", "x20", "epsilon",
)

FEATURES = (
    "entropy_exact",
    "goal_linear",
    "fisher_norm",
    "fisher_alignment",
    "state_norm",
)

CASE_NUMERIC = {
    **{name: "parameters" for name in PARAMETERS},
    "D_error1": "divergence_error",
    "D_error2": "divergence_error",
    **{
        name: "diagnostic_feature"
        for name in FEATURES
    },
}

STATE_CASE_NUMERIC = {
    **CASE_NUMERIC,
    "state_error1": "trajectory_error",
}

METRIC_NUMERIC = {
    "auc": "auc",
    "brier": "brier",
}

PREDICTION_NUMERIC = {
    "probability": "probability",
}

ECOLOGICAL_COMPARATORS = (
    "goal_linear",
    "goal_plus_curvature",
    "fisher_norm",
    "fisher_alignment",
    "state_norm",
)

ROBUSTNESS_COMPARATORS = (
    *ECOLOGICAL_COMPARATORS,
    "goal_linear_plus_curvature",
)


@dataclass(frozen=True)
class TableContract:
    path: Path
    rows: int
    keys: tuple
    exact: tuple = ()
    numeric: dict = field(default_factory=dict)
    missing: tuple = ()
    probabilities: tuple = ()
    partition: str = ""
    partition_field: str = ""


def bootstrap_fields(comparators):
    return {
        f"{metric}_entropy_minus_{name}":
            f"bootstrap_{metric}"
        for name in comparators
        for metric in ("auc", "brier")
    }


def case_contract(
    filename,
    rows,
    trajectory=False,
    divergence_label=False,
):
    exact = ("label",)

    if divergence_label:
        exact += ("divergence_label",)

    return TableContract(
        path=COMPARTMENT / filename,
        rows=rows,
        keys=("split", "case_id"),
        exact=exact,
        numeric=(
            STATE_CASE_NUMERIC
            if trajectory
            else CASE_NUMERIC
        ),
    )


def metric_contract(filename, rows=5, target=False):
    return TableContract(
        path=COMPARTMENT / filename,
        rows=rows,
        keys=(
            ("target", "method")
            if target
            else ("method",)
        ),
        numeric=METRIC_NUMERIC,
        probabilities=("auc", "brier"),
    )


def prediction_contract(
    filename,
    rows=720,
    target=False,
):
    return TableContract(
        path=COMPARTMENT / filename,
        rows=rows,
        keys=(
            ("target", "case_id", "method")
            if target
            else ("case_id", "method")
        ),
        exact=("label",),
        numeric=PREDICTION_NUMERIC,
        probabilities=("probability",),
    )


CONTRACTS = {
    "synthetic_original": (
        case_contract("cases.csv", 336),
        metric_contract("metrics.csv"),
        prediction_contract("predictions.csv"),
        TableContract(
            path=COMPARTMENT / "bootstrap.csv",
            rows=1500,
            keys=("iteration",),
            numeric=bootstrap_fields((
                "fisher_norm",
                "fisher_alignment",
            )),
        ),
    ),

    "synthetic_trajectory": (
        case_contract(
            "state_sensitivity_cases.csv",
            336,
            trajectory=True,
            divergence_label=True,
        ),
        metric_contract(
            "state_sensitivity_metrics.csv"
        ),
        prediction_contract(
            "state_sensitivity_predictions.csv"
        ),
        TableContract(
            path=COMPARTMENT /
                "state_sensitivity_bootstrap.csv",
            rows=1500,
            keys=("iteration",),
            numeric=bootstrap_fields((
                "fisher_norm",
                "fisher_alignment",
                "state_norm",
            )),
        ),
    ),

    "synthetic_prospective": (
        case_contract(
            "target_confirmation_cases.csv",
            1000,
            trajectory=True,
        ),
        TableContract(
            path=COMPARTMENT /
                "target_confirmation_counts.csv",
            rows=2,
            keys=("target",),
            exact=(
                "discovery_negative",
                "discovery_positive",
                "confirmation_negative",
                "confirmation_positive",
            ),
            numeric={
                "confirmation_prevalence":
                    "probability",
            },
            probabilities=(
                "confirmation_prevalence",
            ),
        ),
        metric_contract(
            "target_confirmation_metrics.csv",
            rows=10,
            target=True,
        ),
        prediction_contract(
            "target_confirmation_predictions.csv",
            rows=10000,
            target=True,
        ),
        TableContract(
            path=COMPARTMENT /
                "target_confirmation_bootstrap.csv",
            rows=5000,
            keys=("iteration",),
            numeric={
                "auc_delta_divergence":
                    "bootstrap_auc",
                "brier_delta_divergence":
                    "bootstrap_brier",
                "auc_delta_trajectory":
                    "bootstrap_auc",
                "brier_delta_trajectory":
                    "bootstrap_brier",
                "auc_reversal_contrast":
                    "bootstrap_auc",
            },
        ),
        *tuple(
            TableContract(
                path=COMPARTMENT /
                    "target_confirmation_summary.csv",
                rows=rows,
                keys=("comparison",),
                exact=(
                    "valid_replicates",
                    "undefined_replicates",
                ),
                numeric={
                    name: category
                    for name in (
                        "estimate", "ci_low", "ci_high"
                    )
                },
                partition=prefix,
                partition_field="comparison",
            )
            for prefix, rows, category in (
                ("auc_", 3, "bootstrap_auc"),
                ("brier_", 2, "bootstrap_brier"),
            )
        ),
    ),

    "ecology": (
        TableContract(
            path=COMPARATOR /
                "matched_predictions.csv",
            rows=1008,
            keys=(
                "group", "chemostat",
                "draw", "method",
            ),
            exact=("label",),
            numeric=PREDICTION_NUMERIC,
            probabilities=("probability",),
        ),
        TableContract(
            path=COMPARATOR / "matched_metrics.csv",
            rows=7,
            keys=("method",),
            numeric=METRIC_NUMERIC,
            probabilities=("auc", "brier"),
        ),
        TableContract(
            path=COMPARATOR /
                "cluster_bootstrap.csv",
            rows=1500,
            keys=("iteration",),
            numeric=bootstrap_fields(
                ECOLOGICAL_COMPARATORS
            ),
        ),
    ),

    "ecological_bootstrap": (
        TableContract(
            path=COMPARATOR /
                "bootstrap_robustness_replicates.csv",
            rows=20000,
            keys=("scheme", "iteration"),
            numeric=bootstrap_fields(
                ROBUSTNESS_COMPARATORS
            ),
        ),
        *tuple(
            TableContract(
                path=COMPARATOR /
                    "bootstrap_robustness_summary.csv",
                rows=24,
                keys=(
                    "scheme", "comparator", "metric",
                ),
                exact=(
                    "valid_replicates",
                    "undefined_replicates",
                ),
                numeric={
                    name: f"bootstrap_{metric}"
                    for name in (
                        "estimate",
                        "bootstrap_mean",
                        "bootstrap_sd",
                        "ci_low",
                        "ci_high",
                        "ci_width",
                    )
                },
                partition=metric,
                partition_field="metric",
            )
            for metric in ("auc", "brier")
        ),
    ),
}


def select_partition(frame, contract):
    if not contract.partition:
        return frame

    column = contract.partition_field

    require(
        column in frame.columns,
        f"Missing partition field: {column}",
    )

    values = frame[column].astype(str)

    if column == "comparison":
        mask = values.str.startswith(
            contract.partition
        )
    else:
        mask = values.eq(contract.partition)

    return frame.loc[mask].copy()


def compare_contract(
    reference_root,
    regenerated_root,
    contract,
):
    reference = read_csv(
        Path(reference_root) / contract.path
    )

    regenerated = read_csv(
        Path(regenerated_root) / contract.path
    )

    require(
        set(reference.columns)
        == set(regenerated.columns),
        f"Column inventory mismatch: {contract.path}",
    )

    reference = select_partition(
        reference, contract
    )

    regenerated = select_partition(
        regenerated, contract
    )

    result = compare_tables(
        reference,
        regenerated,
        keys=contract.keys,
        exact_fields=contract.exact,
        numeric_fields=contract.numeric,
        missing_fields=contract.missing,
        probability_fields=contract.probabilities,
        expected_rows=contract.rows,
    )

    result["path"] = str(contract.path)
    result["partition"] = contract.partition

    return result


def validate_partition_inventory(
    root,
    contracts,
):
    grouped = {}

    for contract in contracts:
        grouped.setdefault(
            contract.path, []
        ).append(contract)

    for path, group in grouped.items():
        frame = read_csv(Path(root) / path)

        require(
            len(frame) == sum(
                item.rows for item in group
            ),
            f"Incomplete row inventory: {path}",
        )

        if not any(
            item.partition for item in group
        ):
            continue

        selected = []

        for item in group:
            subset = select_partition(frame, item)

            require(
                len(subset) == item.rows,
                f"Partition size mismatch: {path}",
            )

            selected.extend(subset.index.tolist())

        require(
            len(selected) == len(set(selected))
            and set(selected) == set(frame.index),
            f"Partition coverage mismatch: {path}",
        )


def compare_stage(
    stage,
    reference_root,
    regenerated_root,
):
    require(
        stage in CONTRACTS,
        f"Unknown scientific stage: {stage}",
    )

    contracts = CONTRACTS[stage]

    validate_partition_inventory(
        reference_root, contracts
    )

    validate_partition_inventory(
        regenerated_root, contracts
    )

    results = [
        compare_contract(
            reference_root,
            regenerated_root,
            contract,
        )
        for contract in contracts
    ]

    return {
        "stage": stage,
        "tables": len(results),
        "evaluated": sum(
            item["evaluated"] for item in results
        ),
        "failed": sum(
            item["failed"] for item in results
        ),
        "passed": all(
            item["passed"] for item in results
        ),
        "results": results,
    }
