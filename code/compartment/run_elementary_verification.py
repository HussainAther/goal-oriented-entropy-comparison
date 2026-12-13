"""Independent component-level elementary remainder verification."""

from pathlib import Path
from decimal import Decimal, localcontext
import csv
import json
import platform
import sys
import time

import numpy as np
import pandas as pd

from elementary_remainders import (
    evaluate_with_sensitivity,
    BOUND_NAMES,
    PRIMARY_PRECISION,
    DIAGNOSTIC_PRECISION,
    ABS_TOL,
    REL_TOL,
)


DATA = Path(__file__).resolve().parent

COUNTS = {
    "discovery": 192,
    "confirmation": 144,
    "prospective_confirmation": 1000,
}

TIMES = np.linspace(0.0, 5.0, 41)

KEYS = ["split", "case_id"]

STATE_COLUMNS = [
    "reference_1", "reference_2",
    "p1_1", "p1_2",
    "p2_1", "p2_2",
    "h_1", "h_2",
]

STRUCTURAL_ATOL = 1e-12
STRUCTURAL_RTOL = 1e-10


class ArithmeticEvaluationError(ValueError):
    """Preserve the identity of a failed arithmetic evaluation."""

    def __init__(self, split, case_id, time, cause):
        self.split = split
        self.case_id = case_id
        self.time = time

        super().__init__(
            f"Arithmetic evaluation failed: "
            f"split={split}, "
            f"case_id={case_id}, "
            f"time={time}: {cause!r}"
        )


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_csv(path):
    return pd.read_csv(
        path,
        float_precision="round_trip",
    )


def expected_keys(counts=COUNTS):
    return {
        (split, case_id)
        for split, count in counts.items()
        for case_id in range(count)
    }


def validate_configurations(frame, counts=COUNTS):
    required = KEYS + ["x10", "x20"]

    require(
        set(required).issubset(frame.columns),
        "Missing configuration columns",
    )

    require(
        not frame[required].isna().any().any(),
        "Missing configuration values",
    )

    require(
        not frame.duplicated(KEYS).any(),
        "Duplicate configuration identifiers",
    )

    actual = set(
        frame[KEYS].itertuples(
            index=False, name=None,
        )
    )

    require(
        actual == expected_keys(counts),
        "Incorrect configuration inventory",
    )

    weights = frame[["x10", "x20"]].to_numpy(
        dtype=float,
    )

    require(
        np.isfinite(weights).all(),
        "Nonfinite configuration weights",
    )

    require(
        (weights > 0).all(),
        "Nonpositive configuration weights",
    )

    return frame[required].copy()


def load_configurations(directory=DATA):
    original = read_csv(
        directory / "state_sensitivity_cases.csv"
    )

    prospective = read_csv(
        directory / "target_confirmation_cases.csv"
    )

    frame = pd.concat(
        [original, prospective],
        ignore_index=True,
    )

    return validate_configurations(frame)


def validate_trajectories(
    trajectories,
    configurations,
    counts=COUNTS,
    times=TIMES,
):
    configurations = validate_configurations(
        configurations, counts,
    )

    required = KEYS + ["time"] + STATE_COLUMNS

    require(
        set(required).issubset(trajectories.columns),
        "Missing trajectory columns",
    )

    require(
        not trajectories[required].isna().any().any(),
        "Missing trajectory values",
    )

    require(
        len(trajectories)
        == sum(counts.values()) * len(times),
        "Incorrect trajectory record count",
    )

    require(
        not trajectories.duplicated(
            KEYS + ["time"]
        ).any(),
        "Duplicate configuration-time records",
    )

    actual_keys = set(
        trajectories[KEYS].itertuples(
            index=False, name=None,
        )
    )

    require(
        actual_keys == expected_keys(counts),
        "Incorrect trajectory configuration inventory",
    )

    values = trajectories[
        ["time"] + STATE_COLUMNS
    ].to_numpy(dtype=float)

    require(
        np.isfinite(values).all(),
        "Nonfinite trajectory inputs",
    )

    positive_columns = [
        column for column in STATE_COLUMNS
        if not column.startswith("h_")
    ]

    require(
        (
            trajectories[positive_columns]
            .to_numpy(dtype=float) > 0
        ).all(),
        "Nonpositive represented state",
    )

    ordered = trajectories.sort_values(
        KEYS + ["time"]
    ).reset_index(drop=True)

    weights = configurations.set_index(KEYS)

    max_initial_discrepancy = 0.0
    max_correction_discrepancy = 0.0

    for key, frame in ordered.groupby(
        KEYS, sort=False,
    ):
        require(
            np.array_equal(
                frame["time"].to_numpy(),
                times,
            ),
            f"Incorrect time grid: {key}",
        )

        omega = weights.loc[
            key, ["x10", "x20"]
        ].to_numpy(dtype=float)

        X = frame[
            ["reference_1", "reference_2"]
        ].to_numpy(dtype=float)

        p = frame[
            ["p1_1", "p1_2"]
        ].to_numpy(dtype=float)

        z = frame[
            ["p2_1", "p2_2"]
        ].to_numpy(dtype=float)

        h = frame[
            ["h_1", "h_2"]
        ].to_numpy(dtype=float)

        require(
            np.allclose(
                X[0], omega,
                atol=STRUCTURAL_ATOL,
                rtol=STRUCTURAL_RTOL,
            ),
            f"Initial reference mismatch: {key}",
        )

        require(
            np.allclose(
                z, p + h,
                atol=STRUCTURAL_ATOL,
                rtol=STRUCTURAL_RTOL,
            ),
            f"Archived correction mismatch: {key}",
        )

        max_initial_discrepancy = max(
            max_initial_discrepancy,
            float(np.max(abs(X[0] - omega))),
        )

        max_correction_discrepancy = max(
            max_correction_discrepancy,
            float(np.max(abs(z - (p + h)))),
        )

    metadata = {
        "configuration_count": len(configurations),
        "trajectory_count": len(ordered),
        "positive_time_count": int(
            (ordered["time"] > 0).sum()
        ),
        "max_initial_discrepancy":
            max_initial_discrepancy,
        "max_correction_discrepancy":
            max_correction_discrepancy,
    }

    return ordered, metadata


def load_evidence(directory=DATA):
    configurations = load_configurations(
        directory,
    )

    trajectories = read_csv(
        directory /
        "independent_verification_trajectories.csv"
    )

    trajectories, metadata = validate_trajectories(
        trajectories,
        configurations,
    )

    return configurations, trajectories, metadata


def evaluate_records(
    configurations,
    trajectories,
):
    weights = configurations.set_index(KEYS)

    for row in trajectories.itertuples(index=False):
        if row.time <= 0:
            continue

        key = (row.split, row.case_id)

        omega = weights.loc[
            key, ["x10", "x20"]
        ].to_numpy(dtype=float)

        try:
            result = evaluate_with_sensitivity(
                [row.reference_1, row.reference_2],
                [row.p1_1, row.p1_2],
                [row.p2_1, row.p2_2],
                omega,
            )
        except Exception as exc:
            raise ArithmeticEvaluationError(
                row.split,
                row.case_id,
                row.time,
                exc,
            ) from exc

        yield {
            "split": row.split,
            "case_id": row.case_id,
            "time": row.time,
            **result,
        }


def decimal_percentile(values, probability):
    """Linear-interpolation percentile in Decimal arithmetic."""
    if not values:
        return None

    with localcontext() as context:
        context.prec = PRIMARY_PRECISION

        ordered = sorted(values)

        position = (
            Decimal(len(ordered) - 1)
            * Decimal(str(probability))
        )

        lower = int(position)
        upper = min(lower + 1, len(ordered) - 1)

        fraction = position - lower

        return (
            ordered[lower]
            + fraction
            * (ordered[upper] - ordered[lower])
        )


def summarize_bound(records, name):
    applicable = [
        row for row in records
        if row[f"{name}_applicable"]
    ]

    ratios = [
        row[f"{name}_ratio"]
        for row in applicable
        if row[f"{name}_ratio"] is not None
    ]

    strict_violations = [
        row for row in applicable
        if row[f"{name}_strict_pass"] is False
    ]

    adjusted_violations = [
        row for row in applicable
        if row[f"{name}_adjusted_pass"] is False
    ]

    zero_bounds = [
        row for row in applicable
        if row[f"{name}_bound"] == 0
    ]

    repeated = [
        row for row in applicable
        if row[f"{name}_repeated_80"]
    ]

    changed = [
        row for row in repeated
        if row[f"{name}_strict_changed_80"]
    ]

    worst_excess = (
        max(
            applicable,
            key=lambda row: row[f"{name}_excess"],
        )
        if applicable else None
    )

    ratio_records = [
        row for row in applicable
        if row[f"{name}_ratio"] is not None
    ]

    worst_ratio = (
        max(
            ratio_records,
            key=lambda row: row[f"{name}_ratio"],
        )
        if ratio_records else None
    )

    require(
        len(applicable)
        == len(ratios) + len(zero_bounds),
        "Inconsistent ratio inventory",
    )

    require(
        len(repeated) == len(strict_violations),
        "Incorrect higher-precision inventory",
    )

    return {
        "bound": name,
        "potential": len(records),
        "applicable": len(applicable),
        "nonapplicable":
            len(records) - len(applicable),
        "strict_violations": len(strict_violations),
        "adjusted_violations":
            len(adjusted_violations),
        "zero_bounds": len(zero_bounds),
        "defined_ratios": len(ratios),
        "median_ratio":
            decimal_percentile(ratios, "0.5"),
        "p95_ratio":
            decimal_percentile(ratios, "0.95"),
        "max_ratio": max(ratios) if ratios else None,
        "max_signed_excess": (
            worst_excess[f"{name}_excess"]
            if worst_excess else None
        ),
        "worst_excess_split": (
            worst_excess["split"]
            if worst_excess else None
        ),
        "worst_excess_case_id": (
            worst_excess["case_id"]
            if worst_excess else None
        ),
        "worst_excess_time": (
            worst_excess["time"]
            if worst_excess else None
        ),
        "worst_ratio_split": (
            worst_ratio["split"]
            if worst_ratio else None
        ),
        "worst_ratio_case_id": (
            worst_ratio["case_id"]
            if worst_ratio else None
        ),
        "worst_ratio_time": (
            worst_ratio["time"]
            if worst_ratio else None
        ),
        "repeated_80": len(repeated),
        "strict_changed_80": len(changed),
    }


def summarize_records(records):
    grouped = {}

    for row in records:
        key = (row["split"], row["case_id"])
        grouped.setdefault(key, []).append(row)

    cases = []

    for (split, case_id), rows in sorted(
        grouped.items()
    ):
        for name in BOUND_NAMES:
            cases.append({
                "split": split,
                "case_id": case_id,
                **summarize_bound(rows, name),
            })

    pooled = []

    for scope in (*COUNTS, "all"):
        subset = (
            records
            if scope == "all"
            else [
                row for row in records
                if row["split"] == scope
            ]
        )

        for name in BOUND_NAMES:
            pooled.append({
                "scope": scope,
                **summarize_bound(subset, name),
            })

    return cases, pooled


def write_records(path, records, fieldnames=None):
    if fieldnames is None:
        require(
            bool(records),
            f"Cannot infer CSV schema: {path}",
        )

        fieldnames = list(records[0])

    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=fieldnames,
        )

        writer.writeheader()
        writer.writerows(records)


def validate_output_inventory(
    pointwise,
    cases,
    pooled,
    counts=COUNTS,
    times=TIMES,
):
    expected_cases = sum(counts.values())
    positive_times = int((times > 0).sum())

    require(
        len(pointwise)
        == expected_cases * positive_times,
        "Incorrect pointwise output count",
    )

    expected_points = {
        (split, case_id, float(t))
        for split, case_id in expected_keys(counts)
        for t in times if t > 0
    }

    actual_points = {
        (row["split"], row["case_id"], row["time"])
        for row in pointwise
    }

    require(
        actual_points == expected_points,
        "Incorrect pointwise output identifiers",
    )

    require(
        len(cases) == expected_cases * 3,
        "Incorrect configuration summary count",
    )

    require(
        len(pooled) == (len(counts) + 1) * 3,
        "Incorrect pooled summary count",
    )

    expected_case_keys = {
        (split, case_id, name)
        for split, case_id in expected_keys(counts)
        for name in BOUND_NAMES
    }

    actual_case_keys = {
        (row["split"], row["case_id"], row["bound"])
        for row in cases
    }

    require(
        actual_case_keys == expected_case_keys,
        "Incorrect configuration summary identifiers",
    )

    expected_pool_keys = {
        (scope, name)
        for scope in (*counts, "all")
        for name in BOUND_NAMES
    }

    actual_pool_keys = {
        (row["scope"], row["bound"])
        for row in pooled
    }

    require(
        actual_pool_keys == expected_pool_keys,
        "Incorrect pooled summary identifiers",
    )

    for row in cases + pooled:
        require(
            row["potential"]
            == row["applicable"]
            + row["nonapplicable"],
            "Incorrect applicability accounting",
        )

        require(
            row["adjusted_violations"]
            <= row["strict_violations"]
            <= row["applicable"],
            "Incorrect violation accounting",
        )

    additive = (
        "potential",
        "applicable",
        "nonapplicable",
        "strict_violations",
        "adjusted_violations",
        "zero_bounds",
        "defined_ratios",
        "repeated_80",
        "strict_changed_80",
    )

    for row in pooled:
        selected = [
            case for case in cases
            if case["bound"] == row["bound"]
            and (
                row["scope"] == "all"
                or case["split"] == row["scope"]
            )
        ]

        for field in additive:
            require(
                row[field]
                == sum(case[field] for case in selected),
                f"Summary aggregation mismatch: {field}",
            )


def main():
    started = time.perf_counter()

    prefix = "elementary_verification_"

    paths = {
        suffix: DATA / f"{prefix}{suffix}"
        for suffix in (
            "pointwise.csv",
            "cases.csv",
            "summary.csv",
            "failures.csv",
            "environment.json",
        )
    }

    for path in paths.values():
        require(
            not path.exists(),
            f"Refusing to overwrite evidence: {path}",
        )

    pointwise = []
    cases = []
    pooled = []
    failures = []
    structural = {}

    phase = "structural_validation"
    current = None

    try:
        configurations, trajectories, structural = (
            load_evidence()
        )

        print("Structural validation: PASS")
        print(structural)

        phase = "pointwise_evaluation"

        for row in evaluate_records(
            configurations,
            trajectories,
        ):
            current = row
            pointwise.append(row)

            if len(pointwise) % 5000 == 0:
                print(
                    "Evaluated positive-time records:",
                    len(pointwise),
                    flush=True,
                )

        phase = "summary_generation"

        cases, pooled = summarize_records(pointwise)

        validate_output_inventory(
            pointwise, cases, pooled,
        )

        phase = "inequality_acceptance"

        for row in pointwise:
            for name in BOUND_NAMES:
                if row[f"{name}_adjusted_pass"] is False:
                    failures.append({
                        "split": row["split"],
                        "case_id": row["case_id"],
                        "time": row["time"],
                        "category":
                            "adjusted_inequality_violation",
                        "bound": name,
                        "message": str(
                            row[f"{name}_excess"]
                        ),
                    })

    except Exception as exc:
        failures.append({
            "split": getattr(exc, "split", ""),
            "case_id": getattr(exc, "case_id", ""),
            "time": getattr(exc, "time", ""),
            "category": phase,
            "bound": "",
            "message": repr(exc),
        })

        print("VERIFICATION ERROR:", repr(exc))

    if pointwise:
        write_records(
            paths["pointwise.csv"], pointwise,
        )

    if cases:
        write_records(paths["cases.csv"], cases)

    if pooled:
        write_records(paths["summary.csv"], pooled)

    write_records(
        paths["failures.csv"],
        failures,
        fieldnames=[
            "split", "case_id", "time",
            "category", "bound", "message",
        ],
    )

    passed = (
        not failures
        and len(pointwise) == 53440
        and len(cases) == 4008
        and len(pooled) == 12
    )

    metadata = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "operating_system": platform.platform(),
        "architecture": platform.machine(),
        "primary_precision": PRIMARY_PRECISION,
        "diagnostic_precision": DIAGNOSTIC_PRECISION,
        "arithmetic_absolute_tolerance": str(ABS_TOL),
        "arithmetic_relative_tolerance": str(REL_TOL),
        "structural_absolute_tolerance": STRUCTURAL_ATOL,
        "structural_relative_tolerance": STRUCTURAL_RTOL,
        "expected_positive_time_records": 53440,
        "completed_positive_time_records": len(pointwise),
        "configuration_summary_records": len(cases),
        "pooled_summary_records": len(pooled),
        "failure_records": len(failures),
        "elapsed_seconds": time.perf_counter() - started,
        "numerical_acceptance_passed": passed,
        **structural,
    }

    with paths["environment.json"].open("x") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")

    print("\n=== POOLED ELEMENTARY BOUND RESULTS ===")

    for row in pooled:
        if row["scope"] == "all":
            print(row)

    print("\nExecution metadata:")
    print(json.dumps(metadata, indent=2))

    if not passed:
        print("\nELEMENTARY REMAINDER VERIFICATION FAILED")
        return 1

    print("\nALL ELEMENTARY REMAINDER CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
