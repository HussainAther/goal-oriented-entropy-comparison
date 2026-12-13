"""Run independent reconstruction with separate evidence output."""

import argparse
import importlib
import json
from pathlib import Path
import platform
import sys
import time


def run_independent(reference, destination):
    reference = Path(reference).resolve()
    destination = Path(destination).resolve()

    if (
        destination == reference
        or reference in destination.parents
        or destination in reference.parents
    ):
        raise ValueError(
            "Output must be separate from the reference."
        )

    if destination.exists():
        raise FileExistsError(destination)

    module_directory = (
        reference / "code" / "compartment"
    )

    sys.path.insert(0, str(module_directory))

    runner = importlib.import_module(
        "run_independent_verification"
    )

    if Path(runner.__file__).resolve() != (
        module_directory
        / "run_independent_verification.py"
    ):
        raise RuntimeError(
            "Unexpected scientific module provenance."
        )

    import numpy as np
    import pandas as pd
    import scipy

    runner.verify_protected_archives()

    destination.mkdir(parents=True)

    started = time.perf_counter()

    try:
        cases = runner.load_archived_cases(
            directory=module_directory
        )

        if len(cases) != 1336:
            raise ValueError(
                "Unexpected configuration count."
            )

        print(
            f"Reconstructing {len(cases)} configurations",
            flush=True,
        )

        original_solver = runner.solve_ivp

        solver_calls = {
            "attempted": 0,
            "successful": 0,
        }

        def counted_solver(*args, **kwargs):
            solver_calls["attempted"] += 1

            solution = original_solver(*args, **kwargs)

            if solution.success:
                solver_calls["successful"] += 1

            return solution

        runner.solve_ivp = counted_solver

        try:
            evidence = runner.run_verification(cases)
        finally:
            runner.solve_ivp = original_solver

        runner.export_evidence(
            evidence,
            destination,
        )

        passed = bool(
            runner.acceptance_passed(evidence)
        )

        metadata = {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "operating_system": platform.platform(),
            "architecture": platform.machine(),
            "solver": "Radau",
            "solver_rtol": runner.RTOL,
            "solver_atol": runner.ATOL,
            "shift_fractions": list(
                runner.SHIFT_FRACTIONS
            ),
            "expected_configurations": len(cases),
            "completed_configurations": len(
                evidence["cases"]
            ),
            "failure_records": len(
                evidence["failures"]
            ),
            "elapsed_seconds": (
                time.perf_counter() - started
            ),
            "solver_calls_attempted":
                solver_calls["attempted"],
            "solver_calls_successful":
                solver_calls["successful"],
            "numerical_acceptance_passed": passed,
        }

        metadata_path = (
            destination
            / "independent_verification_environment.json"
        )

        with metadata_path.open(
            "x", encoding="utf-8"
        ) as stream:
            json.dump(
                metadata,
                stream,
                indent=2,
                allow_nan=False,
            )
            stream.write("\n")

        print(
            json.dumps(metadata, indent=2),
            flush=True,
        )

        return 0 if passed else 1

    finally:
        runner.verify_protected_archives()


def main():
    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "--reference",
        required=True,
        type=Path,
    )

    parser.add_argument(
        "--destination",
        required=True,
        type=Path,
    )

    args = parser.parse_args()

    return run_independent(
        args.reference,
        args.destination,
    )


if __name__ == "__main__":
    raise SystemExit(main())
