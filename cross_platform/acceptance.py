"""Scientific acceptance checks for numerical verification stages."""

from pathlib import Path

import numpy as np
import pandas as pd

from cross_platform.comparison import (
    align_records,
    compare_tables,
    read_csv,
    require,
)

COMPARTMENT = Path("code/compartment")

SPLIT_COUNTS = {
    "discovery": 192,
    "confirmation": 144,
    "prospective_confirmation": 1000,
}

QUANTITIES = {
    "D_error1": "divergence_error",
    "D_error2": "divergence_error",
    "state_error1": "trajectory_error",
    "entropy_exact": "diagnostic_feature",
    "goal_linear": "diagnostic_feature",
    "fisher_norm": "diagnostic_feature",
    "fisher_alignment": "diagnostic_feature",
    "state_norm": "diagnostic_feature",
}

TIMES = np.linspace(0, 5, 41)


def load(root, filename, rows):
    frame = read_csv(
        Path(root) / COMPARTMENT / filename
    )

    require(
        len(frame) == rows,
        f"{filename}: expected {rows} records; "
        f"found {len(frame)}",
    )

    return frame


def finite(frame, fields):
    values = frame[list(fields)].apply(
        pd.to_numeric, errors="raise"
    ).to_numpy(dtype=float)

    require(
        np.isfinite(values).all(),
        "Nonfinite numerical evidence.",
    )


def flags(frame, field):
    values = frame[field]

    require(
        not values.isna().any(),
        f"{field}: missing flag.",
    )

    require(
        values.isin([True, False, 0, 1]).all(),
        f"{field}: invalid Boolean flag.",
    )

    return values.astype(bool)


def all_true(frame, field):
    require(
        flags(frame, field).all(),
        f"{field}: acceptance failure.",
    )


def all_false(frame, field):
    require(
        not flags(frame, field).any(),
        f"{field}: unexpected violation.",
    )


def exact_keys(frame, fields, expected):
    fields = list(fields)

    require(
        not frame[fields].isna().any().any(),
        "Missing record identifier.",
    )

    require(
        not frame.duplicated(fields).any(),
        "Duplicate record identifier.",
    )

    actual = set(
        frame[fields].itertuples(
            index=False, name=None
        )
    )

    require(
        actual == expected,
        f"Incomplete key inventory: {fields}",
    )


def case_keys():
    return {
        (split, case_id)
        for split, count in SPLIT_COUNTS.items()
        for case_id in range(count)
    }


def compare_labels(
    reference, regenerated, keys, fields
):
    result = compare_tables(
        reference,
        regenerated,
        keys=keys,
        exact_fields=fields,
    )

    require(
        result["passed"],
        "Exact label or acceptance mismatch.",
    )

    return result["evaluated"]


def accept_geometry(reference_root, regenerated_root):
    prefix = "geometry_validation_"

    reference = load(
        reference_root,
        prefix + "pointwise.csv",
        40000,
    )

    points = load(
        regenerated_root,
        prefix + "pointwise.csv",
        40000,
    )

    cases = load(
        regenerated_root,
        prefix + "cases.csv",
        1000,
    )

    reference_cases = load(
        reference_root,
        prefix + "cases.csv",
        1000,
    )

    summary = load(
        regenerated_root,
        prefix + "summary.csv",
        268,
    )

    exact_keys(
        points,
        ["case_id", "time"],
        {
            (case_id, float(t))
            for case_id in range(1000)
            for t in TIMES[1:]
        },
    )

    exact_keys(
        cases,
        ["case_id"],
        {(i,) for i in range(1000)},
    )

    conditions = [
        "condition_a",
        "condition_b",
        "condition_Q",
        "condition_entropy_floor",
        "condition_alignment_floor",
        "condition_remainder",
        "applicable",
    ]

    violations = [
        "violation_B_S",
        "violation_B_C",
        "violation_B_D",
        "violation_B_quad",
        "violation_B_r2",
        "violation_B_alignment",
    ]

    for field in conditions:
        all_true(points, field)

    for field in violations:
        all_false(points, field)

    all_true(cases, "all_times_applicable")
    all_false(cases, "temporal_violation")

    labels = [
        "divergence_label",
        "trajectory_label",
    ]

    compare_labels(
        reference,
        points,
        ["case_id", "time"],
        labels + conditions + violations,
    )

    compare_labels(
        reference_cases,
        cases,
        ["case_id"],
        labels + [
            "all_times_applicable",
            "temporal_violation",
        ],
    )

    numeric = [
        "Q", "H", "L", "r", "c",
        "a", "b", "d1", "S", "C",
        "E_loc", "E_quad",
        "twice_alignment",
    ]

    finite(points, numeric)

    bound_pairs = {
        "B_S": "error_S",
        "B_C": "error_C",
        "B_D": "error_D",
        "B_quad": "error_quad",
        "B_r2": "error_alignment_quad",
        "B_alignment": "error_alignment_exact",
    }

    ratios = {}

    for bound, error in bound_pairs.items():
        finite(points, [bound, error])

        b = points[bound].to_numpy(float)
        e = points[error].to_numpy(float)

        require(
            (b >= 0).all() and (e >= 0).all(),
            f"Negative bound or error: {bound}",
        )

        require(
            (e <= b + 1e-10 + 1e-8 * abs(b)).all(),
            f"Geometry bound exceeded: {bound}",
        )

        ratio = e[b > 0] / b[b > 0]

        ratios[bound] = {
            "median": float(np.median(ratio)),
            "p95": float(np.percentile(ratio, 95)),
            "maximum": float(ratio.max()),
        }

    finite(
        cases,
        ["temporal_error", "temporal_bound"],
    )

    e = cases["temporal_error"].to_numpy(float)
    b = cases["temporal_bound"].to_numpy(float)

    require(
        (e >= 0).all() and (b >= 0).all(),
        "Negative temporal bound or error.",
    )

    require(
        (e <= b + 1e-10 + 1e-8 * abs(b)).all(),
        "Temporal bound exceeded.",
    )

    finite(summary, ["value"])

    align_records(
        load(
            reference_root,
            prefix + "summary.csv",
            268,
        ),
        summary,
        ["scope", "metric", "statistic"],
    )

    correlations = {}

    for field in (
        "E_quad", "twice_alignment", "r"
    ):
        correlations[field] = {
            method: float(
                points["E_loc"].corr(
                    points[field], method=method
                )
            )
            for method in ("pearson", "spearman")
        }

    return {
        "stage": "geometry",
        "configurations": len(cases),
        "positive_time_records": len(points),
        "pointwise_inequalities": len(points) * 6,
        "temporal_inequalities": len(cases),
        "violations": 0,
        "bound_ratios": ratios,
        "correlations": correlations,
        "passed": True,
    }


def accept_independent(
    reference_root, regenerated_root
):
    prefix = "independent_verification_"

    inventory = {
        "cases": 1336,
        "levels": 5344,
        "trajectories": 54776,
        "initial_residuals": 6680,
        "summary": 72,
        "convergence_summary": 144,
        "failures": 0,
    }

    evidence = {
        name: load(
            regenerated_root,
            prefix + name + ".csv",
            count,
        )
        for name, count in inventory.items()
    }

    cases = evidence["cases"]
    levels = evidence["levels"]
    trajectories = evidence["trajectories"]
    residuals = evidence["initial_residuals"]
    summary = evidence["summary"]

    keys = case_keys()

    exact_keys(cases, ["split", "case_id"], keys)

    exact_keys(
        levels,
        ["split", "case_id", "level"],
        {
            (*key, level)
            for key in keys
            for level in range(1, 5)
        },
    )

    exact_keys(
        trajectories,
        ["split", "case_id", "time"],
        {
            (*key, float(t))
            for key in keys
            for t in TIMES
        },
    )

    exact_keys(
        residuals,
        ["split", "case_id", "fraction"],
        {
            (*key, fraction)
            for key in keys
            for fraction in (
                .04, .02, .01, .005, .0025
            )
        },
    )

    reference = load(
        reference_root,
        prefix + "cases.csv",
        1336,
    )

    label_fields = [
        "archived_divergence_label",
        "reconstructed_divergence_label",
        "archived_trajectory_label",
        "reconstructed_trajectory_label",
    ]

    compare_labels(
        reference,
        cases,
        ["split", "case_id"],
        label_fields,
    )

    for target in ("divergence", "trajectory"):
        all_true(cases, target + "_label_passed")

        require(
            cases["archived_" + target + "_label"]
            .eq(
                cases[
                    "reconstructed_"
                    + target + "_label"
                ]
            ).all(),
            f"{target}: label disagreement.",
        )

    decisions = 2 * len(cases)

    for comparison in ("archive", "convergence"):
        for quantity in QUANTITIES:
            stem = comparison + "_" + quantity

            value = stem + "_value"
            ref = stem + "_reference"
            tolerance = stem + "_tolerance"

            finite(cases, [value, ref, tolerance])

            discrepancy = abs(
                cases[value] - cases[ref]
            )

            atol = (
                1e-8 if quantity == "state_error1"
                else 1e-7
            )

            limit = (
                atol + 1e-5 * abs(cases[ref])
            )

            require(
                np.allclose(
                    cases[tolerance],
                    limit,
                    rtol=1e-12,
                    atol=1e-15,
                ),
                f"Incorrect tolerance: {stem}",
            )

            require(
                (discrepancy <= limit).all(),
                f"Numerical acceptance failed: {stem}",
            )

            all_true(cases, stem + "_passed")

            decisions += len(cases)

    require(
        decisions == 24048,
        "Incorrect acceptance decision count.",
    )

    require(
        (summary["failed_count"] == 0).all()
        and (summary["missing_count"] == 0).all()
        and summary["passed_count"].eq(
            summary["expected_count"]
        ).all(),
        "Independent summary acceptance failed.",
    )

    level_reference = load(
        reference_root,
        prefix + "levels.csv",
        5344,
    )

    result = compare_tables(
        level_reference,
        levels,
        keys=["split", "case_id", "level"],
        exact_fields=[
            "divergence_label",
            "trajectory_label",
            "valid_divergence_times",
        ],
        numeric_fields=QUANTITIES,
        expected_rows=5344,
    )

    require(
        result["passed"],
        "Cross-platform Richardson-level mismatch.",
    )

    trajectory_fields = [
        field
        for field in trajectories.columns
        if field not in ("split", "case_id", "time")
    ]

    finite(trajectories, trajectory_fields)

    positive = [
        f"{name}_{component}"
        for name in (
            "reference", "actual", "p1", "p2"
        )
        for component in (1, 2)
    ]

    require(
        (trajectories[positive] > 0).all().all(),
        "Nonpositive reconstructed trajectory.",
    )

    finite(
        residuals,
        [
            "delta",
            "u_initial_residual",
            "w_initial_residual",
        ],
    )

    return {
        "stage": "independent_numerical",
        "configurations": len(cases),
        "richardson_records": len(levels),
        "trajectory_records": len(trajectories),
        "initial_residual_records": len(residuals),
        "acceptance_decisions": decisions,
        "level_comparisons": result["evaluated"],
        "failures": 0,
        "passed": True,
    }


def accept_elementary(
    reference_root, regenerated_root
):
    prefix = "elementary_verification_"

    points = load(
        regenerated_root,
        prefix + "pointwise.csv",
        53440,
    )

    cases = load(
        regenerated_root,
        prefix + "cases.csv",
        4008,
    )

    summary = load(
        regenerated_root,
        prefix + "summary.csv",
        12,
    )

    load(
        regenerated_root,
        prefix + "failures.csv",
        0,
    )

    keys = case_keys()

    exact_keys(
        points,
        ["split", "case_id", "time"],
        {
            (*key, float(t))
            for key in keys
            for t in TIMES[1:]
        },
    )

    exact_keys(
        cases,
        ["split", "case_id", "bound"],
        {
            (*key, bound)
            for key in keys
            for bound in ("S", "C", "D")
        },
    )

    exact_keys(
        summary,
        ["scope", "bound"],
        set(
            load(
                reference_root,
                prefix + "summary.csv",
                12,
            )[["scope", "bound"]].itertuples(
                index=False, name=None
            )
        ),
    )

    reference = load(
        reference_root,
        prefix + "pointwise.csv",
        53440,
    )

    strict_violations = 0
    adjusted_violations = 0
    ratios = {}

    for bound in ("S", "C", "D"):
        all_true(points, bound + "_applicable")
        all_true(points, bound + "_adjusted_pass")

        strict = flags(
            points, bound + "_strict_pass"
        )

        adjusted = flags(
            points, bound + "_adjusted_pass"
        )

        strict_violations += int((~strict).sum())
        adjusted_violations += int((~adjusted).sum())

        fields = [
            bound + "_" + name
            for name in (
                "error", "bound", "excess",
                "tolerance", "ratio",
            )
        ]

        finite(points, fields)

        e = points[bound + "_error"].to_numpy(float)
        b = points[bound + "_bound"].to_numpy(float)
        ratio = points[bound + "_ratio"].to_numpy(float)

        require(
            (e >= 0).all() and (b > 0).all(),
            f"Invalid elementary bound: {bound}",
        )

        require(
            np.allclose(
                ratio, e / b,
                rtol=1e-10,
                atol=1e-12,
            ),
            f"Ratio inconsistency: {bound}",
        )

        compare_labels(
            reference,
            points,
            ["split", "case_id", "time"],
            [
                bound + "_applicable",
                bound + "_adjusted_pass",
            ],
        )

        ratios[bound] = {
            "median": float(np.median(ratio)),
            "p95": float(np.percentile(ratio, 95)),
            "maximum": float(ratio.max()),
        }

    require(
        adjusted_violations == 0,
        "Adjusted elementary acceptance failed.",
    )

    require(
        (cases["potential"] == 40).all()
        and (cases["applicable"] == 40).all()
        and (cases["nonapplicable"] == 0).all()
        and (cases["adjusted_violations"] == 0).all(),
        "Elementary case acceptance failed.",
    )

    require(
        int(cases["strict_violations"].sum())
        == strict_violations,
        "Strict violation count mismatch.",
    )

    return {
        "stage": "elementary",
        "configurations": len(keys),
        "positive_time_records": len(points),
        "case_bound_summaries": len(cases),
        "summary_records": len(summary),
        "inequalities": len(points) * 3,
        "strict_violations": strict_violations,
        "adjusted_violations": adjusted_violations,
        "strict_pass_reproduced": (
            strict_violations == 0
        ),
        "bound_ratios": ratios,
        "passed": True,
    }


ACCEPTANCE = {
    "geometry": accept_geometry,
    "independent_numerical": accept_independent,
    "elementary": accept_elementary,
}
