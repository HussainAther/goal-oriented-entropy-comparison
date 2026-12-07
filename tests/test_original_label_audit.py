"""Regression tests for independent original label verification."""

from pathlib import Path
import shutil

import numpy as np
import pandas as pd
import pytest

from audit_original_labels import (
    audit_original_labels,
    reconstruct_labels,
)


ROOT = Path(__file__).resolve().parents[1]

FILES = [
    "cases.csv",
    "state_sensitivity_cases.csv",
    "predictions.csv",
    "state_sensitivity_predictions.csv",
    "target_confirmation_counts.csv",
]


@pytest.fixture
def archive_copy(tmp_path):
    destination = tmp_path / "code" / "compartment"
    destination.mkdir(parents=True)

    source = ROOT / "code" / "compartment"

    for filename in FILES:
        shutil.copy2(
            source / filename,
            destination / filename,
        )

    return tmp_path, destination


def test_complete_original_label_audit():
    result = audit_original_labels(ROOT)

    assert result["configurations"] == 336
    assert result["reconstructed_labels"] == 672
    assert result["prediction_records"] == 1440

    assert result["counts"][
        "divergence", "discovery"
    ] == (68, 124)

    assert result["counts"][
        "divergence", "confirmation"
    ] == (53, 91)

    assert result["counts"][
        "trajectory", "discovery"
    ] == (80, 112)

    assert result["counts"][
        "trajectory", "confirmation"
    ] == (58, 86)


@pytest.mark.parametrize("threshold", [0.001, 0.01])
def test_strict_threshold(threshold):
    values = [
        np.nextafter(threshold, -np.inf),
        threshold,
        np.nextafter(threshold, np.inf),
    ]

    np.testing.assert_array_equal(
        reconstruct_labels(values, threshold),
        [0, 0, 1],
    )


@pytest.mark.parametrize(
    "invalid",
    [-0.001, np.nan, np.inf, -np.inf],
)
def test_invalid_errors(invalid):
    with pytest.raises(AssertionError):
        reconstruct_labels(
            [0.001, invalid], 0.001
        )


@pytest.mark.parametrize(
    "filename,column,operation",
    [
        ("cases.csv", "label", "flip"),
        ("state_sensitivity_cases.csv",
         "label", "flip"),
        ("state_sensitivity_cases.csv",
         "divergence_label", "flip"),
        ("state_sensitivity_cases.csv",
         "alpha", "shift"),
        ("state_sensitivity_cases.csv",
         "entropy_exact", "shift"),
        ("state_sensitivity_cases.csv",
         "state_error1", "negative"),
        ("state_sensitivity_cases.csv",
         "state_error1", "infinite"),
        ("predictions.csv",
         "label", "flip"),
        ("state_sensitivity_predictions.csv",
         "label", "flip"),
        ("predictions.csv",
         "probability", "invalid_probability"),
        ("target_confirmation_counts.csv",
         "discovery_positive", "shift"),
    ],
)
def test_corrupted_record(
    archive_copy, filename, column, operation
):
    root, directory = archive_copy

    path = directory / filename
    frame = pd.read_csv(path)

    if operation == "flip":
        frame.loc[0, column] = (
            1 - frame.loc[0, column]
        )
    elif operation == "shift":
        frame.loc[0, column] += 1
    elif operation == "negative":
        frame.loc[0, column] = -0.01
    elif operation == "infinite":
        frame.loc[0, column] = np.inf
    elif operation == "invalid_probability":
        frame.loc[0, column] = 1.5

    frame.to_csv(path, index=False)

    with pytest.raises(AssertionError):
        audit_original_labels(root)


@pytest.mark.parametrize(
    "filename",
    [
        "cases.csv",
        "state_sensitivity_cases.csv",
        "predictions.csv",
        "state_sensitivity_predictions.csv",
    ],
)
def test_duplicate_identifiers(
    archive_copy, filename
):
    root, directory = archive_copy

    path = directory / filename
    frame = pd.read_csv(path)

    frame.iloc[1] = frame.iloc[0].copy()

    frame.to_csv(path, index=False)

    with pytest.raises(AssertionError):
        audit_original_labels(root)


def test_missing_configuration(archive_copy):
    root, directory = archive_copy

    path = directory / "cases.csv"
    frame = pd.read_csv(path)

    frame.iloc[:-1].to_csv(path, index=False)

    with pytest.raises(AssertionError):
        audit_original_labels(root)


def test_missing_schema_column(archive_copy):
    root, directory = archive_copy

    path = directory / "state_sensitivity_cases.csv"
    frame = pd.read_csv(path)

    frame.drop(columns=["state_error1"]).to_csv(
        path, index=False
    )

    with pytest.raises(AssertionError):
        audit_original_labels(root)
