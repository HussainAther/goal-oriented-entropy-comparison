"""Structural and aggregation tests for elementary verification."""

import ast
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]

sys.path.insert(
    0,
    str(ROOT / "code" / "compartment"),
)

import run_elementary_verification as ev


D = Decimal

COUNTS = {
    "discovery": 1,
    "confirmation": 1,
    "prospective_confirmation": 1,
}

TIMES = np.array([0.0, 0.125, 0.25])


@pytest.fixture
def evidence():
    configurations = []
    trajectories = []

    for split in COUNTS:
        configurations.append({
            "split": split,
            "case_id": 0,
            "x10": 1.0,
            "x20": 2.0,
        })

        for t in TIMES:
            reference = np.array([
                1.0 + t,
                2.0 - t,
            ])

            first = reference + np.array([
                0.1, -0.05,
            ])

            h = np.array([
                0.01 * t,
                -0.02 * t,
            ])

            second = first + h

            trajectories.append({
                "split": split,
                "case_id": 0,
                "time": t,
                "reference_1": reference[0],
                "reference_2": reference[1],
                "p1_1": first[0],
                "p1_2": first[1],
                "p2_1": second[0],
                "p2_2": second[1],
                "h_1": h[0],
                "h_2": h[1],
            })

    return (
        pd.DataFrame(configurations),
        pd.DataFrame(trajectories),
    )


def validate(configurations, trajectories):
    return ev.validate_trajectories(
        trajectories,
        configurations,
        counts=COUNTS,
        times=TIMES,
    )


def test_valid_inventory(evidence):
    configurations, trajectories = evidence

    ordered, metadata = validate(
        configurations, trajectories,
    )

    assert len(ordered) == 9
    assert metadata["configuration_count"] == 3
    assert metadata["trajectory_count"] == 9
    assert metadata["positive_time_count"] == 6
    assert metadata["max_initial_discrepancy"] == 0
    assert metadata["max_correction_discrepancy"] == 0


def test_shuffled_inventory(evidence):
    configurations, trajectories = evidence

    shuffled = trajectories.sample(
        frac=1, random_state=42,
    )

    ordered, metadata = validate(
        configurations, shuffled,
    )

    assert len(ordered) == 9
    assert metadata["positive_time_count"] == 6


def test_duplicate_configuration(evidence):
    configurations, trajectories = evidence

    configurations = pd.concat([
        configurations,
        configurations.iloc[[0]],
    ], ignore_index=True)

    with pytest.raises(ValueError, match="Duplicate"):
        validate(configurations, trajectories)


def test_missing_configuration(evidence):
    configurations, trajectories = evidence

    with pytest.raises(ValueError, match="inventory"):
        validate(configurations.iloc[1:], trajectories)


def test_unexpected_configuration(evidence):
    configurations, trajectories = evidence

    configurations.loc[0, "case_id"] = 99

    with pytest.raises(ValueError, match="inventory"):
        validate(configurations, trajectories)


@pytest.mark.parametrize(
    "invalid",
    [0.0, -1.0, np.inf, -np.inf, np.nan],
)
def test_invalid_weights(evidence, invalid):
    configurations, trajectories = evidence

    configurations.loc[0, "x10"] = invalid

    with pytest.raises(ValueError):
        validate(configurations, trajectories)


def test_duplicate_trajectory(evidence):
    configurations, trajectories = evidence

    trajectories.iloc[1] = trajectories.iloc[0]

    with pytest.raises(ValueError, match="Duplicate"):
        validate(configurations, trajectories)


def test_missing_trajectory(evidence):
    configurations, trajectories = evidence

    with pytest.raises(ValueError, match="record count"):
        validate(configurations, trajectories.iloc[1:])


def test_unexpected_trajectory_case(evidence):
    configurations, trajectories = evidence

    trajectories.loc[0, "case_id"] = 99

    with pytest.raises(ValueError, match="inventory"):
        validate(configurations, trajectories)


def test_incorrect_time_grid(evidence):
    configurations, trajectories = evidence

    trajectories.loc[1, "time"] = 0.15

    with pytest.raises(ValueError, match="time grid"):
        validate(configurations, trajectories)


@pytest.mark.parametrize(
    "column",
    [
        "reference_1", "reference_2",
        "p1_1", "p1_2",
        "p2_1", "p2_2",
    ],
)
@pytest.mark.parametrize("invalid", [0.0, -1.0])
def test_nonpositive_states(evidence, column, invalid):
    configurations, trajectories = evidence

    trajectories.loc[1, column] = invalid

    with pytest.raises(ValueError, match="Nonpositive"):
        validate(configurations, trajectories)


@pytest.mark.parametrize(
    "column",
    ["reference_1", "p1_1", "p2_1", "h_1", "time"],
)
@pytest.mark.parametrize("invalid", [np.inf, np.nan])
def test_nonfinite_inputs(evidence, column, invalid):
    configurations, trajectories = evidence

    trajectories.loc[1, column] = invalid

    with pytest.raises(ValueError):
        validate(configurations, trajectories)


def test_missing_trajectory_column(evidence):
    configurations, trajectories = evidence

    trajectories = trajectories.drop(columns=["p2_2"])

    with pytest.raises(ValueError, match="Missing"):
        validate(configurations, trajectories)


def test_initial_reference_mismatch(evidence):
    configurations, trajectories = evidence

    configurations.loc[0, "x10"] = 1.5

    with pytest.raises(ValueError, match="Initial reference"):
        validate(configurations, trajectories)


def test_archived_correction_mismatch(evidence):
    configurations, trajectories = evidence

    trajectories.loc[1, "h_1"] += 0.1

    with pytest.raises(ValueError, match="correction mismatch"):
        validate(configurations, trajectories)


def test_evaluate_positive_times_only(evidence):
    configurations, trajectories = evidence

    ordered, _ = validate(
        configurations, trajectories,
    )

    records = list(ev.evaluate_records(
        configurations, ordered,
    ))

    assert len(records) == 6
    assert all(row["time"] > 0 for row in records)

    for row in records:
        for name in ev.BOUND_NAMES:
            assert row[f"{name}_applicable"]
            assert row[f"{name}_adjusted_pass"]
            assert isinstance(
                row[f"{name}_bound"], Decimal,
            )


def test_contextual_arithmetic_failure(
    evidence, monkeypatch,
):
    configurations, trajectories = evidence

    ordered, _ = validate(
        configurations, trajectories,
    )

    def fail(*args, **kwargs):
        raise ArithmeticError("injected failure")

    monkeypatch.setattr(
        ev, "evaluate_with_sensitivity", fail,
    )

    with pytest.raises(ValueError) as error:
        list(ev.evaluate_records(
            configurations, ordered,
        ))

    message = str(error.value)

    assert "split=" in message
    assert "case_id=0" in message
    assert "time=0.125" in message
    assert "injected failure" in message


@pytest.mark.parametrize(
    "values,probability,expected",
    [
        ([], "0.5", None),
        ([D("2")], "0.5", D("2")),
        ([D("1"), D("3")], "0.5", D("2")),
        ([D("1"), D("3")], "0.95", D("2.90")),
        ([D("3"), D("1")], "0", D("1")),
        ([D("3"), D("1")], "1", D("3")),
    ],
)
def test_decimal_percentile(values, probability, expected):
    assert ev.decimal_percentile(
        values, probability,
    ) == expected


def make_records(evidence):
    configurations, trajectories = evidence

    ordered, _ = validate(
        configurations, trajectories,
    )

    return list(ev.evaluate_records(
        configurations, ordered,
    ))


def test_summary_inventory(evidence):
    records = make_records(evidence)

    cases, pooled = ev.summarize_records(records)

    ev.validate_output_inventory(
        records, cases, pooled,
        counts=COUNTS,
        times=TIMES,
    )

    assert len(cases) == 9
    assert len(pooled) == 12

    for row in pooled:
        expected = 6 if row["scope"] == "all" else 2

        assert row["potential"] == expected
        assert row["applicable"] == expected
        assert row["nonapplicable"] == 0
        assert row["strict_violations"] == 0
        assert row["adjusted_violations"] == 0
        assert row["max_ratio"] <= 1


def test_nonapplicable_summary():
    result = ev.evaluate_with_sensitivity(
        [2, 1],
        [1, 1],
        [1.01, 1],
        [1, 1],
    )

    record = {
        "split": "discovery",
        "case_id": 0,
        "time": 0.125,
        **result,
    }

    summary = ev.summarize_bound([record], "S")

    assert summary["potential"] == 1
    assert summary["applicable"] == 0
    assert summary["nonapplicable"] == 1
    assert summary["strict_violations"] == 0
    assert summary["defined_ratios"] == 0
    assert summary["max_ratio"] is None


def test_zero_bound_summary():
    result = ev.evaluate_with_sensitivity(
        [1, 2], [1, 2], [1, 2], [1, 2],
    )

    record = {
        "split": "discovery",
        "case_id": 0,
        "time": 0.125,
        **result,
    }

    for name in ev.BOUND_NAMES:
        summary = ev.summarize_bound(
            [record], name,
        )

        assert summary["applicable"] == 1
        assert summary["zero_bounds"] == 1
        assert summary["defined_ratios"] == 0
        assert summary["max_ratio"] is None
        assert summary["max_signed_excess"] == 0


def test_summary_rejects_missing_point(evidence):
    records = make_records(evidence)
    cases, pooled = ev.summarize_records(records)

    with pytest.raises(ValueError, match="pointwise"):
        ev.validate_output_inventory(
            records[:-1], cases, pooled,
            counts=COUNTS,
            times=TIMES,
        )


def test_summary_rejects_duplicate_point(evidence):
    records = make_records(evidence)
    cases, pooled = ev.summarize_records(records)

    corrupted = records[:-1] + [records[0]]

    with pytest.raises(ValueError, match="identifiers"):
        ev.validate_output_inventory(
            corrupted, cases, pooled,
            counts=COUNTS,
            times=TIMES,
        )


def test_summary_rejects_bad_aggregation(evidence):
    records = make_records(evidence)
    cases, pooled = ev.summarize_records(records)

    pooled[0]["potential"] += 1
    pooled[0]["applicable"] += 1

    with pytest.raises(ValueError, match="aggregation"):
        ev.validate_output_inventory(
            records, cases, pooled,
            counts=COUNTS,
            times=TIMES,
        )


def test_summary_rejects_bad_violation_counts(evidence):
    records = make_records(evidence)
    cases, pooled = ev.summarize_records(records)

    pooled[0]["adjusted_violations"] = 1

    with pytest.raises(ValueError, match="violation"):
        ev.validate_output_inventory(
            records, cases, pooled,
            counts=COUNTS,
            times=TIMES,
        )


def test_csv_preserves_decimal(tmp_path):
    path = tmp_path / "test.csv"

    value = D("0.123456789012345678901234567890123456789")

    ev.write_records(
        path,
        [{"value": value, "passed": True}],
    )

    assert str(value) in path.read_text()


def test_csv_refuses_overwrite(tmp_path):
    path = tmp_path / "test.csv"

    path.write_text("protected")

    with pytest.raises(FileExistsError):
        ev.write_records(path, [{"value": 1}])

    assert path.read_text() == "protected"


def test_empty_failure_csv(tmp_path):
    path = tmp_path / "failures.csv"

    ev.write_records(
        path, [],
        fieldnames=["category", "message"],
    )

    frame = pd.read_csv(path)

    assert frame.empty
    assert list(frame.columns) == ["category", "message"]


def test_main_preserves_structural_failure(
    tmp_path, monkeypatch,
):
    monkeypatch.setattr(ev, "DATA", tmp_path)

    def fail():
        raise ValueError("injected structural failure")

    monkeypatch.setattr(ev, "load_evidence", fail)

    assert ev.main() == 1

    failures = pd.read_csv(
        tmp_path / "elementary_verification_failures.csv"
    )

    assert len(failures) == 1
    assert failures.iloc[0]["category"] == "structural_validation"
    assert "injected structural failure" in failures.iloc[0]["message"]


def test_runner_has_no_duplicate_functions():
    source = Path(ev.__file__).read_text()
    tree = ast.parse(source)

    names = [
        node.name
        for node in tree.body
        if isinstance(node, ast.FunctionDef)
    ]

    assert all(
        count == 1
        for count in Counter(names).values()
    )

    guards = [
        node
        for node in tree.body
        if isinstance(node, ast.If)
        and ast.unparse(node.test)
        == "__name__ == '__main__'"
    ]

    assert len(guards) == 1


def test_main_preserves_arithmetic_failure_identity(
    tmp_path, monkeypatch, evidence,
):
    configurations, trajectories = evidence

    ordered, metadata = validate(
        configurations, trajectories,
    )

    monkeypatch.setattr(ev, "DATA", tmp_path)

    monkeypatch.setattr(
        ev,
        "load_evidence",
        lambda: (
            configurations,
            ordered,
            metadata,
        ),
    )

    def fail(*args, **kwargs):
        raise ArithmeticError("injected arithmetic failure")

    monkeypatch.setattr(
        ev, "evaluate_with_sensitivity", fail,
    )

    assert ev.main() == 1

    failures = pd.read_csv(
        tmp_path / "elementary_verification_failures.csv"
    )

    assert len(failures) == 1

    row = failures.iloc[0]

    assert row["category"] == "pointwise_evaluation"
    assert row["split"] == "confirmation"
    assert row["case_id"] == 0
    assert row["time"] == 0.125
    assert "injected arithmetic failure" in row["message"]
