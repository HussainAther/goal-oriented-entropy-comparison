"""Regression tests for independent post-export verification."""

import numpy as np
import pandas as pd
import pytest

import audit_independent_numerical_results as audit


def test_expected_configuration_inventory():
    assert len(audit.expected_keys()) == 1336


def test_exact_self_divergence():
    x = np.array([[1.0, 2.0], [3.0, 4.0]])

    result = audit.decimal_divergence(
        x, x, np.ones(2)
    )

    np.testing.assert_array_equal(result, [0.0, 0.0])


def test_analytical_divergence():
    result = audit.decimal_divergence(
        [[2.0, 1.0]],
        [[1.0, 1.0]],
        [1.0, 1.0],
    )

    np.testing.assert_allclose(
        result,
        [2 * np.log(2) - 1],
        atol=1e-15,
        rtol=0,
    )


@pytest.mark.parametrize(
    "shift", [1e-4, 1e-8, 1e-10, -1e-8]
)
def test_near_zero_divergence(shift):
    result = audit.decimal_divergence(
        [[1.0 + shift, 1.0]],
        [[1.0, 1.0]],
        [1.0, 1.0],
    )

    assert result[0] > 0


@pytest.mark.parametrize(
    "invalid", [0.0, -1.0, np.nan, np.inf]
)
def test_invalid_divergence_input(invalid):
    with pytest.raises(ValueError):
        audit.decimal_divergence(
            [[invalid, 1.0]],
            [[1.0, 1.0]],
            [1.0, 1.0],
        )


def test_invalid_weight():
    with pytest.raises(ValueError):
        audit.decimal_divergence(
            [[1.0, 1.0]],
            [[1.0, 1.0]],
            [0.0, 1.0],
        )


def test_shape_mismatch():
    with pytest.raises(ValueError):
        audit.decimal_divergence(
            [[1.0, 1.0]],
            [[1.0]],
            [1.0, 1.0],
        )


@pytest.mark.parametrize(
    "identifiers",
    [[1, 1], [1, np.nan], [1, 3]],
)
def test_invalid_identifier_inventory(identifiers):
    frame = pd.DataFrame({"id": identifiers})

    with pytest.raises(ValueError):
        audit.check_keys(
            frame, ["id"], {(1,), (2,)}
        )


def test_valid_identifier_inventory():
    frame = pd.DataFrame({"id": [2, 1]})

    audit.check_keys(
        frame, ["id"], {(1,), (2,)}
    )


def test_nonfinite_rejected():
    with pytest.raises(ValueError):
        audit.finite([1.0, np.nan], "test")


def test_numeric_disagreement_rejected():
    with pytest.raises(AssertionError):
        audit.close(1.0, 2.0, "test")


@pytest.fixture(scope="module")
def archived_configuration():
    original = audit.load_original_cases()

    trajectories = audit.read_evidence(
        "trajectories.csv"
    )

    frame = trajectories[
        (trajectories["split"] == "discovery")
        & (trajectories["case_id"] == 0)
    ].copy()

    row = original.loc[("discovery", 0)]

    return (
        frame,
        [row["x10"], row["x20"]],
        row["epsilon"],
    )


def test_archived_configuration_reconstruction(
    archived_configuration
):
    frame, initial, epsilon = archived_configuration

    result = audit.reconstruct_quantities(
        frame, initial, epsilon
    )

    assert result["divergence_label"] == 1
    assert result["trajectory_label"] == 1
    assert result["valid_divergence_times"] == 40
    assert result["max_identity_error"] <= 1e-9

    cases = audit.read_evidence("cases.csv")

    row = cases[
        (cases["split"] == "discovery")
        & (cases["case_id"] == 0)
    ].iloc[0]

    for quantity in audit.QUANTITIES:
        audit.close(
            result[quantity],
            row[f"archive_{quantity}_value"],
            quantity,
            atol=1e-10,
            rtol=1e-8,
        )


def test_incomplete_trajectory_rejected(
    archived_configuration
):
    frame, initial, epsilon = archived_configuration

    with pytest.raises(ValueError):
        audit.reconstruct_quantities(
            frame.iloc[:-1], initial, epsilon
        )


@pytest.mark.parametrize(
    "column,value,error",
    [
        ("actual_1", -1.0, ValueError),
        ("reference_1", np.nan, ValueError),
        ("h_1", 0.5, AssertionError),
        ("p1_1", 100.0, AssertionError),
        ("time", 99.0, AssertionError),
    ],
)
def test_corrupted_trajectory_rejected(
    archived_configuration, column, value, error
):
    frame, initial, epsilon = archived_configuration

    modified = frame.copy()

    modified.loc[
        modified.index[1], column
    ] = value

    with pytest.raises(error):
        audit.reconstruct_quantities(
            modified, initial, epsilon
        )


def test_incorrect_initial_sensitivity_rejected(
    archived_configuration
):
    frame, initial, epsilon = archived_configuration

    modified = frame.copy()

    modified.loc[
        modified.index[0], "u_1"
    ] = 0.0

    with pytest.raises(ValueError):
        audit.reconstruct_quantities(
            modified, initial, epsilon
        )


def corrupt_evidence(
    monkeypatch, suffix, mutation
):
    """Modify an in-memory copy, never the archived file."""

    original_reader = audit.read_evidence

    def reader(name, directory=audit.DATA):
        frame = original_reader(
            name, directory
        )

        if name == suffix:
            frame = frame.copy(deep=True)
            mutation(frame)

        return frame

    monkeypatch.setattr(
        audit, "read_evidence", reader
    )


@pytest.mark.parametrize(
    "column,value,error",
    [
        (
            "archive_D_error1_value",
            999.0,
            AssertionError,
        ),
        (
            "archive_D_error1_tolerance",
            999.0,
            AssertionError,
        ),
        (
            "archive_D_error1_tolerance_ratio",
            999.0,
            AssertionError,
        ),
        (
            "archive_D_error1_passed",
            False,
            ValueError,
        ),
        (
            "convergence_D_error1_reference",
            999.0,
            AssertionError,
        ),
        (
            "divergence_label_passed",
            False,
            ValueError,
        ),
    ],
)
def test_corrupted_acceptance_rejected(
    monkeypatch, column, value, error
):
    def mutation(frame):
        frame.loc[frame.index[0], column] = value

    corrupt_evidence(
        monkeypatch, "cases.csv", mutation
    )

    with pytest.raises(error):
        audit.audit_acceptance()


@pytest.fixture(scope="module")
def acceptance_records():
    return audit.audit_acceptance()


def test_complete_acceptance_inventory(
    acceptance_records
):
    assert len(acceptance_records) == 24048
    assert acceptance_records["passed"].all()


def test_acceptance_summary(acceptance_records):
    audit.audit_acceptance_summary(
        acceptance_records
    )


@pytest.mark.parametrize(
    "column,value,error",
    [
        ("expected_count", -1, ValueError),
        ("passed_count", -1, ValueError),
        ("max_tolerance_ratio", 999.0, AssertionError),
    ],
)
def test_corrupted_acceptance_summary_rejected(
    monkeypatch,
    acceptance_records,
    column,
    value,
    error,
):
    def mutation(frame):
        frame.loc[frame.index[0], column] = value

    corrupt_evidence(
        monkeypatch, "summary.csv", mutation
    )

    with pytest.raises(error):
        audit.audit_acceptance_summary(
            acceptance_records
        )


def test_convergence_summary():
    audit.audit_convergence_summary()


def test_corrupted_convergence_summary_rejected(
    monkeypatch
):
    def mutation(frame):
        frame.loc[
            frame.index[0], "max_change"
        ] = 999.0

    corrupt_evidence(
        monkeypatch,
        "convergence_summary.csv",
        mutation,
    )

    with pytest.raises(AssertionError):
        audit.audit_convergence_summary()


def test_corrupted_level_change_rejected(
    monkeypatch
):
    def mutation(frame):
        index = frame[
            frame["level"] == 2
        ].index[0]

        frame.loc[
            index, "change_D_error1"
        ] = 999.0

    corrupt_evidence(
        monkeypatch, "levels.csv", mutation
    )

    with pytest.raises(AssertionError):
        audit.audit_convergence_summary()


def test_initial_residual_inventory():
    audit.audit_residuals()


def test_corrupted_displacement_rejected(
    monkeypatch
):
    def mutation(frame):
        frame.loc[
            frame.index[0], "delta"
        ] = 999.0

    corrupt_evidence(
        monkeypatch,
        "initial_residuals.csv",
        mutation,
    )

    with pytest.raises(AssertionError):
        audit.audit_residuals()


def test_execution_metadata():
    audit.audit_metadata()


def test_nonempty_failure_inventory_rejected(
    monkeypatch
):
    def mutation(frame):
        frame.loc[0] = [
            "discovery",
            0,
            "integration",
            "reference",
            "synthetic corruption test",
        ]

    corrupt_evidence(
        monkeypatch, "failures.csv", mutation
    )

    with pytest.raises(ValueError):
        audit.audit_metadata()
