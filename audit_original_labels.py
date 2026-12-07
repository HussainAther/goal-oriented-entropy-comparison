"""Independent consistency audit of original synthetic warning labels.

This module reads archived numerical evidence without importing
the original benchmark, integrating ODEs or refitting classifiers.
"""

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent

ATOL = 1e-10
RTOL = 1e-7

KEYS = ["split", "case_id"]

SPLITS = {
    "discovery": 192,
    "confirmation": 144,
}

METHODS = {
    "entropy_exact",
    "goal_linear",
    "fisher_norm",
    "fisher_alignment",
    "state_norm",
}

TARGETS = {
    "divergence": ("D_error1", 0.01),
    "trajectory": ("state_error1", 0.001),
}

EXPECTED_COUNTS = {
    ("divergence", "discovery"): (68, 124),
    ("divergence", "confirmation"): (53, 91),
    ("trajectory", "discovery"): (80, 112),
    ("trajectory", "confirmation"): (58, 86),
}

PARAMETERS = [
    "alpha", "beta", "k", "K", "rho",
    "x10", "x20", "epsilon",
]

SHARED_NUMERIC = PARAMETERS + [
    "D_error1",
    "D_error2",
    "entropy_exact",
    "goal_linear",
    "fisher_norm",
    "fisher_alignment",
    "state_norm",
    "max_identity_error",
]

ORIGINAL_COLUMNS = set(
    KEYS + SHARED_NUMERIC + ["label"]
)

STATE_COLUMNS = ORIGINAL_COLUMNS | {
    "state_error1",
    "divergence_label",
}

PREDICTION_COLUMNS = {
    "case_id", "method", "label", "probability"
}

COUNT_COLUMNS = {
    "target",
    "discovery_negative",
    "discovery_positive",
    "confirmation_negative",
    "confirmation_positive",
    "confirmation_prevalence",
}


def read_archive(path, rows, columns):
    """Validate schema, record count and numerical completeness."""

    frame = pd.read_csv(path)

    assert len(frame) == rows, (
        f"{path}: unexpected record count"
    )

    assert set(frame.columns) == columns, (
        f"{path}: unexpected schema"
    )

    assert not frame.isna().any().any(), (
        f"{path}: missing values"
    )

    numeric = frame.select_dtypes(include="number")

    assert np.isfinite(numeric.to_numpy()).all(), (
        f"{path}: nonfinite values"
    )

    return frame


def validate_case_keys(frame):
    """Require the complete original configuration grid."""

    assert not frame.duplicated(KEYS).any(), (
        "Duplicate configuration identifiers"
    )

    expected = {
        (split, case_id)
        for split, count in SPLITS.items()
        for case_id in range(count)
    }

    observed = set(
        frame[KEYS].itertuples(index=False, name=None)
    )

    assert observed == expected, (
        "Incomplete or unexpected configuration identifiers"
    )


def reconstruct_labels(errors, threshold):
    """Apply the original strict warning inequality."""

    errors = np.asarray(errors, dtype=float)

    assert errors.ndim == 1
    assert np.isfinite(errors).all()
    assert (errors >= 0).all()

    return (errors > threshold).astype(int)


def validate_binary(labels):
    labels = np.asarray(labels)

    assert np.isin(labels, [0, 1]).all(), (
        "Nonbinary warning labels"
    )


def compare_case_archives(original, state):
    """Match shared configuration-level numerical evidence."""

    validate_case_keys(original)
    validate_case_keys(state)

    original = original.set_index(KEYS).sort_index()
    state = state.set_index(KEYS).sort_index()

    pd.testing.assert_index_equal(
        original.index, state.index
    )

    discrepancies = {}

    for column in SHARED_NUMERIC:
        a = original[column].to_numpy(dtype=float)
        b = state[column].to_numpy(dtype=float)

        np.testing.assert_allclose(
            a,
            b,
            atol=ATOL,
            rtol=RTOL,
            equal_nan=False,
            err_msg=f"Archive mismatch: {column}",
        )

        discrepancies[column] = float(
            np.max(np.abs(a - b))
        )

    validate_binary(original["label"])
    validate_binary(state["divergence_label"])

    np.testing.assert_array_equal(
        original["label"],
        state["divergence_label"],
    )

    return original, state, discrepancies


def verify_prediction_labels(predictions, expected):
    """Require every confirmation case for every method."""

    assert not predictions.duplicated(
        ["case_id", "method"]
    ).any()

    expected_keys = {
        (case_id, method)
        for case_id in range(SPLITS["confirmation"])
        for method in METHODS
    }

    observed_keys = set(
        predictions[["case_id", "method"]]
        .itertuples(index=False, name=None)
    )

    assert observed_keys == expected_keys

    validate_binary(predictions["label"])

    probabilities = predictions[
        "probability"
    ].to_numpy(dtype=float)

    assert np.isfinite(probabilities).all()
    assert ((probabilities >= 0) &
            (probabilities <= 1)).all()

    for method in sorted(METHODS):
        block = predictions.loc[
            predictions["method"] == method
        ].sort_values("case_id")

        np.testing.assert_array_equal(
            block["label"].to_numpy(),
            expected.reindex(
                block["case_id"]
            ).to_numpy(),
            err_msg=f"Prediction-label mismatch: {method}",
        )


def audit_original_labels(root=ROOT):
    """Run the read-only original synthetic label audit."""

    comp = Path(root) / "code" / "compartment"

    original = read_archive(
        comp / "cases.csv",
        336,
        ORIGINAL_COLUMNS,
    )

    state = read_archive(
        comp / "state_sensitivity_cases.csv",
        336,
        STATE_COLUMNS,
    )

    original, state, discrepancies = (
        compare_case_archives(original, state)
    )

    print("PASS: all 336 configuration identifiers")
    print("PASS: shared parameters, errors and diagnostics")

    maximum = max(discrepancies.values())

    print(
        "Maximum shared numerical discrepancy: "
        f"{maximum:.12e}"
    )

    for column, difference in discrepancies.items():
        print(f"  {column}: {difference:.12e}")

    # Check divergence labels independently in both archives.

    original_divergence = reconstruct_labels(
        original["D_error1"], 0.01
    )

    state_divergence = reconstruct_labels(
        state["D_error1"], 0.01
    )

    np.testing.assert_array_equal(
        original["label"],
        original_divergence,
    )

    np.testing.assert_array_equal(
        state["divergence_label"],
        state_divergence,
    )

    np.testing.assert_array_equal(
        original_divergence,
        state_divergence,
    )

    trajectory = reconstruct_labels(
        state["state_error1"], 0.001
    )

    validate_binary(state["label"])

    np.testing.assert_array_equal(
        state["label"],
        trajectory,
    )

    labels = {
        "divergence": pd.Series(
            original_divergence,
            index=original.index,
        ),
        "trajectory": pd.Series(
            trajectory,
            index=state.index,
        ),
    }

    print("PASS: all 336 divergence labels")
    print("PASS: all 336 trajectory labels")

    counts = {}
    margins = {}

    for target, (column, threshold) in TARGETS.items():

        source = (
            original if target == "divergence"
            else state
        )

        for split in SPLITS:
            y = labels[target].xs(split, level="split")

            negative = int((y == 0).sum())
            positive = int((y == 1).sum())

            counts[target, split] = (
                negative, positive
            )

            assert (
                counts[target, split]
                == EXPECTED_COUNTS[target, split]
            ), f"Unexpected class counts: {target}/{split}"

            errors = source.xs(
                split, level="split"
            )[column]

            distance = (errors - threshold).abs()

            nearest = distance.sort_values().head(5)

            margins[target, split] = float(
                nearest.iloc[0]
            )

            print(
                f"\n{target}/{split}: "
                f"negative={negative}, "
                f"positive={positive}"
            )

            print("Five configurations nearest threshold:")

            for case_id, margin in nearest.items():
                print(
                    f"  case_id={case_id:3d} "
                    f"error={errors.loc[case_id]:.12e} "
                    f"margin={margin:.12e} "
                    f"label={y.loc[case_id]}"
                )

    for target, filename in {
        "divergence": "predictions.csv",
        "trajectory": "state_sensitivity_predictions.csv",
    }.items():

        predictions = read_archive(
            comp / filename,
            720,
            PREDICTION_COLUMNS,
        )

        expected = labels[target].xs(
            "confirmation", level="split"
        )

        verify_prediction_labels(
            predictions, expected
        )

        print(
            f"PASS: all 720 {target} "
            "confirmation prediction labels"
        )

    prospective_counts = read_archive(
        comp / "target_confirmation_counts.csv",
        2,
        COUNT_COLUMNS,
    )

    assert prospective_counts["target"].is_unique
    assert set(prospective_counts["target"]) == set(TARGETS)

    prospective_counts = prospective_counts.set_index(
        "target"
    )

    for target in TARGETS:
        negative, positive = counts[
            target, "discovery"
        ]

        row = prospective_counts.loc[target]

        assert row["discovery_negative"] == negative
        assert row["discovery_positive"] == positive

    print("PASS: prospective discovery class counts")

    print(
        "LIMITATION: archived errors were not independently "
        "reconstructed from ODE solutions."
    )

    print(
        "LIMITATION: historical prospective training labels "
        "were not separately archived at case level."
    )

    print("ALL ORIGINAL LABEL AUDIT CHECKS PASSED")

    return {
        "configurations": 336,
        "reconstructed_labels": 672,
        "prediction_records": 1440,
        "maximum_shared_discrepancy": maximum,
        "counts": counts,
        "threshold_margins": margins,
    }


if __name__ == "__main__":
    audit_original_labels()
