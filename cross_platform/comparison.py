"""Protocol-defined cross-platform numerical comparisons."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class Tolerance:
    atol: float
    rtol: float

    def __post_init__(self):
        if not (
            np.isfinite(self.atol)
            and np.isfinite(self.rtol)
            and self.atol >= 0
            and self.rtol >= 0
        ):
            raise ValueError("Invalid tolerance.")


TOLERANCES = {
    "parameters": Tolerance(1e-12, 1e-10),
    "divergence_error": Tolerance(1e-7, 1e-5),
    "trajectory_error": Tolerance(1e-8, 1e-5),
    "diagnostic_feature": Tolerance(1e-7, 1e-5),
    "probability": Tolerance(1e-7, 1e-6),
    "auc": Tolerance(1e-6, 0),
    "brier": Tolerance(1e-7, 1e-6),
    "bootstrap_auc": Tolerance(1e-6, 0),
    "bootstrap_brier": Tolerance(1e-7, 1e-6),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_csv(path, **kwargs):
    return pd.read_csv(
        Path(path),
        float_precision="round_trip",
        **kwargs,
    )


def validate_keys(frame, keys, name):
    keys = list(keys)

    require(bool(keys), "Empty key specification.")

    require(
        len(keys) == len(set(keys)),
        "Duplicate key specification.",
    )

    missing = set(keys) - set(frame.columns)

    require(
        not missing,
        f"{name}: missing key columns {missing}",
    )

    require(
        not frame[keys].isna().any().any(),
        f"{name}: missing key values.",
    )

    require(
        not frame.duplicated(keys).any(),
        f"{name}: duplicate record keys.",
    )


def align_records(reference, regenerated, keys):
    keys = list(keys)

    validate_keys(reference, keys, "reference")
    validate_keys(regenerated, keys, "regenerated")

    left = reference.set_index(keys)
    right = regenerated.set_index(keys)

    missing = left.index.difference(right.index)
    unexpected = right.index.difference(left.index)

    require(
        len(missing) == 0,
        f"Missing regenerated keys: "
        f"{list(missing[:5])}",
    )

    require(
        len(unexpected) == 0,
        f"Unexpected regenerated keys: "
        f"{list(unexpected[:5])}",
    )

    right = right.reindex(left.index)

    require(
        left.index.equals(right.index),
        "Record alignment failed.",
    )

    return left, right


def compare_exact(reference, regenerated, field):
    require(
        field in reference.columns
        and field in regenerated.columns,
        f"Missing exact-comparison field: {field}",
    )

    left = reference[field]
    right = regenerated[field]

    require(
        not left.isna().any()
        and not right.isna().any(),
        f"{field}: missing exact-comparison values.",
    )

    equal = left.eq(right).to_numpy(dtype=bool)

    failures = np.flatnonzero(~equal)

    summary = {
        "field": field,
        "comparison": "exact",
        "evaluated": int(len(equal)),
        "missing": 0,
        "failed": int(len(failures)),
        "passed": bool(equal.all()),
    }

    details = [
        {
            "key": repr(reference.index[i]),
            "field": field,
            "reference": str(left.iloc[i]),
            "regenerated": str(right.iloc[i]),
        }
        for i in failures
    ]

    return summary, details


def compare_numeric(
    reference,
    regenerated,
    field,
    tolerance,
    allow_missing=False,
    probability=False,
):
    require(
        field in reference.columns
        and field in regenerated.columns,
        f"Missing numerical field: {field}",
    )

    left = pd.to_numeric(
        reference[field], errors="raise"
    ).to_numpy(dtype=float)

    right = pd.to_numeric(
        regenerated[field], errors="raise"
    ).to_numpy(dtype=float)

    missing_left = np.isnan(left)
    missing_right = np.isnan(right)

    require(
        np.array_equal(
            missing_left, missing_right
        ),
        f"{field}: missingness mismatch.",
    )

    if not allow_missing:
        require(
            not missing_left.any(),
            f"{field}: unexpected missing values.",
        )

    valid = ~missing_left

    require(
        np.isfinite(left[valid]).all()
        and np.isfinite(right[valid]).all(),
        f"{field}: nonfinite numerical values.",
    )

    if probability:
        require(
            (
                (left[valid] >= 0)
                & (left[valid] <= 1)
                & (right[valid] >= 0)
                & (right[valid] <= 1)
            ).all(),
            f"{field}: probability outside [0, 1].",
        )

    positions = np.flatnonzero(valid)

    with np.errstate(over="raise", invalid="raise"):
        difference = np.abs(
            right[valid] - left[valid]
        )

        limits = (
            tolerance.atol
            + tolerance.rtol * np.abs(left[valid])
        )

    passed = difference <= limits

    ratios = np.zeros_like(difference)

    positive = limits > 0

    ratios[positive] = (
        difference[positive] / limits[positive]
    )

    undefined_ratio = (
        (~positive) & (difference > 0)
    )

    failures = np.flatnonzero(~passed)

    summary = {
        "field": field,
        "comparison": "numeric",
        "atol": tolerance.atol,
        "rtol": tolerance.rtol,
        "evaluated": int(valid.sum()),
        "missing": int(missing_left.sum()),
        "failed": int(len(failures)),
        "max_absolute_discrepancy": (
            float(difference.max())
            if len(difference) else None
        ),
        "max_tolerance_ratio": (
            float(ratios.max())
            if len(ratios)
            and not undefined_ratio.any()
            else None
        ),
        "undefined_tolerance_ratios": int(
            undefined_ratio.sum()
        ),
        "passed": bool(passed.all()),
    }

    details = []

    for j in failures:
        i = positions[j]

        details.append({
            "key": repr(reference.index[i]),
            "field": field,
            "reference": float(left[i]),
            "regenerated": float(right[i]),
            "absolute_discrepancy": float(
                difference[j]
            ),
            "tolerance": float(limits[j]),
            "tolerance_ratio": (
                None if undefined_ratio[j]
                else float(ratios[j])
            ),
        })

    return summary, details


def compare_tables(
    reference,
    regenerated,
    keys,
    exact_fields=(),
    numeric_fields=None,
    missing_fields=(),
    probability_fields=(),
    expected_rows=None,
):
    numeric_fields = numeric_fields or {}

    require(
        bool(exact_fields or numeric_fields),
        "No comparison fields specified.",
    )

    require(
        not (
            set(exact_fields)
            & set(numeric_fields)
        ),
        "Overlapping comparison fields.",
    )

    require(
        set(missing_fields)
        <= set(numeric_fields),
        "Unknown missingness field.",
    )

    require(
        set(probability_fields)
        <= set(numeric_fields),
        "Unknown probability field.",
    )

    left, right = align_records(
        reference, regenerated, keys
    )

    if expected_rows is not None:
        require(
            len(left) == expected_rows,
            f"Expected {expected_rows} rows; "
            f"found {len(left)}.",
        )

    summaries = []
    failures = []

    for field in exact_fields:
        summary, details = compare_exact(
            left, right, field
        )

        summaries.append(summary)
        failures.extend(details)

    for field, category in numeric_fields.items():
        require(
            category in TOLERANCES,
            f"Unknown tolerance category: {category}",
        )

        summary, details = compare_numeric(
            left,
            right,
            field,
            TOLERANCES[category],
            allow_missing=field in missing_fields,
            probability=field in probability_fields,
        )

        summaries.append(summary)
        failures.extend(details)

    return {
        "rows": int(len(left)),
        "fields": len(summaries),
        "evaluated": sum(
            row["evaluated"] for row in summaries
        ),
        "missing": sum(
            row["missing"] for row in summaries
        ),
        "failed": len(failures),
        "passed": all(
            row["passed"] for row in summaries
        ),
        "summaries": summaries,
        "failures": failures,
    }
