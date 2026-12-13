"""Regression tests for reproduction orchestration."""

import json

from pathlib import Path

import pytest

from cross_platform import controller


@pytest.fixture
def harness(tmp_path, monkeypatch):
    reference = tmp_path / "reference"
    reference.mkdir()

    workspace = tmp_path / "workspace"

    calls = []

    for name, value in controller.THREAD_SETTINGS.items():
        monkeypatch.setenv(name, value)

    monkeypatch.setattr(
        controller,
        "require_clean_tracked_tree",
        lambda root: None,
    )

    monkeypatch.setattr(
        controller,
        "source_commit",
        lambda root: "fixture-commit",
    )

    monkeypatch.setattr(
        controller,
        "environment_metadata",
        lambda root: {"fixture": True},
    )

    def logged(name, command, execution, logs):
        calls.append(name)

        return {
            "name": name,
            "passed": True,
        }

    def stage(name, reference, workspace):
        calls.append(name)

        return {
            "stage": name,
            "passed": True,
        }

    monkeypatch.setattr(
        controller, "run_logged", logged
    )

    monkeypatch.setattr(
        controller, "execute_stage", stage
    )

    return reference, workspace, calls


def read_summary(workspace):
    return json.loads(
        (workspace / "summary.json").read_text()
    )


def test_successful_controller(harness):
    reference, workspace, calls = harness

    assert controller.run_controller(
        reference, workspace
    ) == 0

    summary = read_summary(workspace)

    assert summary["passed"]
    assert summary["archive_before"]
    assert summary["archive_after"]
    assert summary["tracked_tree_unchanged"]
    assert not summary["unexecuted_stages"]
    assert len(summary["stages"]) == 8

    assert calls == [
        "archive_before",
        "numerical_audit",
        "regression_tests",
        *controller.STAGE_NAMES,
        "archive_after",
    ]


def test_stage_failure_preserved(
    harness, monkeypatch
):
    reference, workspace, calls = harness

    def failed_stage(name, reference, workspace):
        return {
            "stage": name,
            "passed": False,
            "error": "Intentional fixture failure",
        }

    monkeypatch.setattr(
        controller,
        "execute_stage",
        failed_stage,
    )

    assert controller.run_controller(
        reference, workspace
    ) == 1

    summary = read_summary(workspace)

    assert not summary["passed"]
    assert summary["archive_after"]
    assert len(summary["stages"]) == 1
    assert len(summary["unexecuted_stages"]) == 7
    assert calls[-1] == "archive_after"


def test_exception_preserved(
    harness, monkeypatch
):
    reference, workspace, calls = harness

    def broken_stage(*args):
        raise RuntimeError("Fixture exception")

    monkeypatch.setattr(
        controller,
        "execute_stage",
        broken_stage,
    )

    assert controller.run_controller(
        reference, workspace
    ) == 1

    summary = read_summary(workspace)

    assert not summary["passed"]
    assert summary["archive_after"]
    assert "Fixture exception" in (
        summary["stages"][0]["error"]
    )


def test_archive_failure(
    harness, monkeypatch
):
    reference, workspace, calls = harness

    def logged(name, command, execution, logs):
        calls.append(name)

        return {
            "name": name,
            "passed": name != "archive_after",
        }

    monkeypatch.setattr(
        controller, "run_logged", logged
    )

    assert controller.run_controller(
        reference, workspace
    ) == 1

    summary = read_summary(workspace)

    assert not summary["passed"]
    assert not summary["archive_after"]
    assert len(summary["stages"]) == 8


def test_existing_workspace_rejected(harness):
    reference, workspace, calls = harness

    workspace.mkdir()

    with pytest.raises(FileExistsError):
        controller.run_controller(
            reference, workspace
        )

    assert not calls


def test_nested_workspace_rejected(harness):
    reference, workspace, calls = harness

    with pytest.raises(ValueError):
        controller.run_controller(
            reference,
            reference / "nested",
        )

    assert not calls


def test_missing_thread_setting(
    harness, monkeypatch
):
    reference, workspace, calls = harness

    monkeypatch.delenv(
        "OPENBLAS_NUM_THREADS",
        raising=False,
    )

    with pytest.raises(RuntimeError):
        controller.run_controller(
            reference, workspace
        )

    assert not workspace.exists()
    assert not calls


def test_evidence_manifest(tmp_path):
    directory = tmp_path / "evidence"
    directory.mkdir()

    path = directory / "fixture.txt"
    path.write_text("scientific evidence\n")

    records = controller.evidence_manifest(
        tmp_path
    )

    assert len(records) == 1

    assert records[0]["path"] == (
        "evidence/fixture.txt"
    )

    assert records[0]["bytes"] == (
        path.stat().st_size
    )

    assert records[0]["sha256"] == (
        controller.sha256(path)
    )
