"""Regression tests for cross-platform reproduction infrastructure."""

import subprocess
import sys

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cross_platform import isolation
from cross_platform import comparison
from cross_platform import stages
from cross_platform.acceptance import ACCEPTANCE

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def repository(tmp_path):
    root = tmp_path / "reference"
    root.mkdir()

    subprocess.run(
        ["git", "init", "-q", str(root)],
        check=True,
    )

    (root / "tracked.txt").write_text(
        "protected scientific evidence\n"
    )

    subprocess.run(
        ["git", "-C", str(root), "add", "tracked.txt"],
        check=True,
    )

    subprocess.run(
        [
            "git", "-C", str(root),
            "-c", "user.name=Fixture",
            "-c", "user.email=fixture@example.invalid",
            "commit", "-qm", "Fixture",
        ],
        check=True,
    )

    (root / "untracked.txt").write_text(
        "not part of the committed reference\n"
    )

    return root


def test_tracked_only_snapshot(repository, tmp_path):
    destination = tmp_path / "snapshot"

    isolation.snapshot_repository(
        repository, destination
    )

    assert (destination / "tracked.txt").is_file()
    assert not (destination / "untracked.txt").exists()

    assert isolation.sha256(
        repository / "tracked.txt"
    ) == isolation.sha256(
        destination / "tracked.txt"
    )


def test_dirty_reference_rejected(repository, tmp_path):
    (repository / "tracked.txt").write_text("modified")

    with pytest.raises(Exception):
        isolation.snapshot_repository(
            repository, tmp_path / "snapshot"
        )


def test_snapshot_overwrite_rejected(repository, tmp_path):
    destination = tmp_path / "snapshot"
    destination.mkdir()

    with pytest.raises(Exception):
        isolation.snapshot_repository(
            repository, destination
        )


def test_nested_snapshot_rejected(repository):
    with pytest.raises(Exception):
        isolation.snapshot_repository(
            repository, repository / "snapshot"
        )


def test_path_traversal_rejected(tmp_path):
    with pytest.raises(ValueError):
        isolation.safe_child(
            tmp_path, Path("../outside.txt")
        )


def test_isolated_removal(repository, tmp_path):
    execution = tmp_path / "execution"

    isolation.snapshot_repository(
        repository, execution
    )

    isolation.remove_generated_outputs(
        repository,
        execution,
        [Path("tracked.txt")],
    )

    assert not (execution / "tracked.txt").exists()
    assert (repository / "tracked.txt").is_file()


def test_evidence_collection(repository, tmp_path):
    execution = tmp_path / "execution"
    destination = tmp_path / "evidence"

    isolation.snapshot_repository(
        repository, execution
    )

    records = isolation.collect_outputs(
        execution,
        destination,
        [Path("tracked.txt")],
    )

    assert len(records) == 1

    assert isolation.sha256(
        execution / "tracked.txt"
    ) == isolation.sha256(
        destination / "tracked.txt"
    )


@pytest.mark.parametrize("exit_code", [0, 7])
def test_logged_execution(tmp_path, exit_code):
    execution = tmp_path / "execution"
    execution.mkdir()

    logs = tmp_path / "logs"

    result = isolation.run_logged(
        "fixture",
        [
            sys.executable,
            "-c",
            f"print('fixture evidence'); "
            f"raise SystemExit({exit_code})",
        ],
        execution,
        logs,
    )

    assert result["passed"] == (exit_code == 0)

    assert "fixture evidence" in (
        logs / "fixture.log"
    ).read_text()

    assert (logs / "fixture.json").is_file()


def compare(reference, regenerated, **kwargs):
    return comparison.compare_tables(
        reference,
        regenerated,
        keys=["case_id"],
        **kwargs,
    )


def test_key_order_independence():
    reference = pd.DataFrame({
        "case_id": [1, 2],
        "label": [0, 1],
        "probability": [.2, .8],
    })

    result = compare(
        reference,
        reference.iloc[::-1],
        exact_fields=["label"],
        numeric_fields={
            "probability": "probability"
        },
        probability_fields=["probability"],
    )

    assert result["passed"]


def test_duplicate_keys_rejected():
    reference = pd.DataFrame({
        "case_id": [1, 2],
        "label": [0, 1],
    })

    regenerated = reference.copy()
    regenerated["case_id"] = [1, 1]

    with pytest.raises(ValueError):
        compare(
            reference,
            regenerated,
            exact_fields=["label"],
        )


def test_missing_keys_rejected():
    reference = pd.DataFrame({
        "case_id": [1, 2],
        "label": [0, 1],
    })

    with pytest.raises(ValueError):
        compare(
            reference,
            reference.iloc[:1],
            exact_fields=["label"],
        )


def test_label_mismatch_detected():
    reference = pd.DataFrame({
        "case_id": [1],
        "label": [0],
    })

    regenerated = reference.copy()
    regenerated["label"] = 1

    result = compare(
        reference,
        regenerated,
        exact_fields=["label"],
    )

    assert not result["passed"]


@pytest.mark.parametrize(
    "discrepancy,expected",
    [
        (1e-8, True),
        (1e-3, False),
    ],
)
def test_probability_tolerance(discrepancy, expected):
    reference = pd.DataFrame({
        "case_id": [1],
        "probability": [.5],
    })

    regenerated = reference.copy()
    regenerated["probability"] += discrepancy

    result = compare(
        reference,
        regenerated,
        numeric_fields={
            "probability": "probability"
        },
        probability_fields=["probability"],
    )

    assert result["passed"] == expected


@pytest.mark.parametrize(
    "value",
    [np.nan, np.inf, -np.inf, -.1, 1.1],
)
def test_invalid_probability_rejected(value):
    reference = pd.DataFrame({
        "case_id": [1],
        "probability": [.5],
    })

    regenerated = reference.copy()
    regenerated["probability"] = value

    try:
        result = compare(
            reference,
            regenerated,
            numeric_fields={
                "probability": "probability"
            },
            probability_fields=["probability"],
        )
    except ValueError:
        return

    assert not result["passed"]


def test_prespecified_tolerances():
    expected = {
        "parameters": (1e-12, 1e-10),
        "divergence_error": (1e-7, 1e-5),
        "trajectory_error": (1e-8, 1e-5),
        "diagnostic_feature": (1e-7, 1e-5),
        "probability": (1e-7, 1e-6),
        "auc": (1e-6, 0),
        "brier": (1e-7, 1e-6),
        "bootstrap_auc": (1e-6, 0),
        "bootstrap_brier": (1e-7, 1e-6),
    }

    actual = {
        name: (value.atol, value.rtol)
        for name, value
        in comparison.TOLERANCES.items()
    }

    assert actual == expected


@pytest.mark.parametrize(
    "stage",
    isolation.STAGE_NAMES,
)
def test_stage_inventory(stage):
    outputs = stages.stage_outputs(stage)

    assert outputs
    assert len(outputs) == len(set(outputs))

    for path in outputs:
        assert (ROOT / path).is_file()


def test_total_stage_inventory():
    assert len(isolation.STAGE_NAMES) == 8

    assert sum(
        len(stages.stage_outputs(stage))
        for stage in isolation.STAGE_NAMES
    ) == 35


def test_specialized_acceptance_inventory():
    assert set(ACCEPTANCE) == {
        "geometry",
        "independent_numerical",
        "elementary",
    }


def test_archived_prospective_finding():
    result = stages.check_scientific_findings(
        "synthetic_prospective", ROOT
    )

    assert result[
        "prespecified_reversal_supported"
    ]


def test_archived_ecological_finding():
    result = stages.check_scientific_findings(
        "ecological_bootstrap", ROOT
    )

    assert result[
        "primary_intervals_include_zero"
    ]

    assert result["primary_intervals"] == 8
