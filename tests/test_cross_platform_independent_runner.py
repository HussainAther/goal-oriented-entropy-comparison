"""Regression tests for independent solver instrumentation."""

import importlib
import json
import sys

from types import SimpleNamespace

import pytest

from cross_platform.independent_runner import run_independent


@pytest.fixture
def harness(tmp_path, monkeypatch):
    reference = tmp_path / "reference"
    module_directory = reference / "code" / "compartment"
    module_directory.mkdir(parents=True)

    destination = tmp_path / "generated"

    calls = []

    def solver(*args, **kwargs):
        return SimpleNamespace(
            success=kwargs.get("success", True)
        )

    def verify():
        calls.append("verify")

    def load(directory):
        assert directory == module_directory.resolve()
        return list(range(1336))

    def reconstruct(cases):
        for _ in cases:
            for _ in range(12):
                runner.solve_ivp()

        return {
            "cases": cases,
            "failures": [],
        }

    def export(evidence, directory):
        (directory / "fixture.txt").write_text(
            "simulated scientific evidence\n"
        )

    runner = SimpleNamespace(
        __file__=str(
            module_directory
            / "run_independent_verification.py"
        ),
        RTOL=1e-12,
        ATOL=1e-14,
        SHIFT_FRACTIONS=[
            .04, .02, .01, .005, .0025
        ],
        solve_ivp=solver,
        verify_protected_archives=verify,
        load_archived_cases=load,
        run_verification=reconstruct,
        export_evidence=export,
        acceptance_passed=lambda evidence: True,
    )

    original_import = importlib.import_module

    def targeted_import(name, package=None):
        if name == "run_independent_verification":
            return runner

        return original_import(name, package)

    monkeypatch.setattr(
        importlib,
        "import_module",
        targeted_import,
    )

    original_path = sys.path[:]

    yield reference, destination, runner, solver, calls

    sys.path[:] = original_path


def metadata(destination):
    return json.loads(
        (
            destination
            / "independent_verification_environment.json"
        ).read_text()
    )


def test_complete_solver_inventory(harness):
    reference, destination, runner, solver, calls = harness

    assert run_independent(
        reference, destination
    ) == 0

    result = metadata(destination)

    assert result["solver_calls_attempted"] == 16032
    assert result["solver_calls_successful"] == 16032
    assert result["numerical_acceptance_passed"]

    assert runner.solve_ivp is solver
    assert calls == ["verify", "verify"]


def test_failed_solver_count(harness):
    reference, destination, runner, solver, calls = harness

    def reconstruct(cases):
        runner.solve_ivp(success=True)
        runner.solve_ivp(success=False)

        return {
            "cases": [],
            "failures": ["fixture failure"],
        }

    runner.run_verification = reconstruct
    runner.acceptance_passed = lambda evidence: False

    assert run_independent(
        reference, destination
    ) == 1

    result = metadata(destination)

    assert result["solver_calls_attempted"] == 2
    assert result["solver_calls_successful"] == 1
    assert not result["numerical_acceptance_passed"]

    assert runner.solve_ivp is solver
    assert calls == ["verify", "verify"]


def test_solver_restored_after_exception(harness):
    reference, destination, runner, solver, calls = harness

    def reconstruct(cases):
        runner.solve_ivp()
        raise RuntimeError("Intentional fixture failure")

    runner.run_verification = reconstruct

    with pytest.raises(
        RuntimeError,
        match="Intentional fixture failure",
    ):
        run_independent(reference, destination)

    assert runner.solve_ivp is solver
    assert calls == ["verify", "verify"]


def test_existing_destination_rejected(harness):
    reference, destination, runner, solver, calls = harness

    destination.mkdir()

    with pytest.raises(FileExistsError):
        run_independent(reference, destination)

    assert not calls


def test_nested_destination_rejected(harness):
    reference, destination, runner, solver, calls = harness

    with pytest.raises(ValueError):
        run_independent(
            reference,
            reference / "generated",
        )

    assert not calls
