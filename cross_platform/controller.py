"""Cross-platform scientific reproduction controller."""

import argparse
import contextlib
import io
import json
import os
import platform
import subprocess
import sys
import time
import traceback

from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

from cross_platform.isolation import (
    STAGE_NAMES,
    THREAD_SETTINGS,
    outside_reference,
    require_clean_tracked_tree,
    source_commit,
    run_logged,
    write_json_exclusive,
    sha256,
)

from cross_platform.stages import execute_stage


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def environment_metadata(reference):
    import numpy as np
    import scipy

    buffer = io.StringIO()

    with contextlib.redirect_stdout(buffer):
        print("=== NUMPY CONFIGURATION ===")
        np.show_config()

        print("=== SCIPY CONFIGURATION ===")
        scipy.show_config()

    packages = {
        name: version(name)
        for name in (
            "numpy",
            "scipy",
            "pandas",
            "scikit-learn",
            "matplotlib",
            "pytest",
        )
    }

    conda = subprocess.run(
        ["conda", "list", "--json"],
        capture_output=True,
        text=True,
        check=True,
    )

    return {
        "timestamp_utc": utc_now(),
        "source_commit": source_commit(reference),
        "python": sys.version,
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "architecture": platform.machine(),
        "packages": packages,
        "conda_packages": json.loads(conda.stdout),
        "numerical_configuration": buffer.getvalue(),
        "thread_settings": {
            name: os.environ.get(name)
            for name in THREAD_SETTINGS
        },
        "github": {
            name: os.environ.get(name)
            for name in (
                "GITHUB_RUN_ID",
                "GITHUB_RUN_ATTEMPT",
                "GITHUB_SHA",
                "GITHUB_WORKFLOW",
                "RUNNER_OS",
                "RUNNER_ARCH",
                "ImageOS",
                "ImageVersion",
            )
        },
    }


def evidence_manifest(workspace):
    records = []

    for directory in (
        "evidence",
        "intermediate",
        "logs",
        "results",
    ):
        root = workspace / directory

        if not root.exists():
            continue

        for path in sorted(root.rglob("*")):
            if path.is_file():
                records.append({
                    "path": path.relative_to(
                        workspace
                    ).as_posix(),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                })

    return records


def run_controller(reference, workspace):
    reference = Path(reference).resolve()
    workspace = Path(workspace).resolve()

    outside_reference(reference, workspace)

    if workspace.exists():
        raise FileExistsError(workspace)

    require_clean_tracked_tree(reference)

    for name, value in THREAD_SETTINGS.items():
        if os.environ.get(name) != value:
            raise RuntimeError(
                f"Required environment setting: "
                f"{name}={value}"
            )

    workspace.mkdir(parents=True)

    started = time.perf_counter()

    summary = {
        "source_commit": source_commit(reference),
        "started_utc": utc_now(),
        "expected_stages": list(STAGE_NAMES),
        "stages": [],
        "track_a": [],
        "archive_before": False,
        "archive_after": False,
        "tracked_tree_unchanged": False,
        "passed": False,
    }

    logs = workspace / "logs"

    try:
        before = run_logged(
            "archive_before",
            [sys.executable, "verify_archive.py"],
            reference,
            logs,
        )

        summary["archive_before"] = before["passed"]

        if not before["passed"]:
            raise RuntimeError(
                "Initial archive verification failed."
            )

        write_json_exclusive(
            workspace / "environment.json",
            environment_metadata(reference),
        )

        for name, command in (
            (
                "numerical_audit",
                [
                    sys.executable,
                    "audit_numerical_results.py",
                ],
            ),
            (
                "regression_tests",
                [
                    sys.executable,
                    "-m",
                    "pytest",
                    "-q",
                ],
            ),
        ):
            status = run_logged(
                name,
                command,
                reference,
                logs,
            )

            summary["track_a"].append(status)

            if not status["passed"]:
                raise RuntimeError(
                    f"Track A failed: {name}"
                )

        require_clean_tracked_tree(reference)

        for stage in STAGE_NAMES:
            print(
                f"\n=== {stage.upper()} ===",
                flush=True,
            )

            try:
                result = execute_stage(
                    stage,
                    reference,
                    workspace,
                )

            except Exception as error:
                result = {
                    "stage": stage,
                    "passed": False,
                    "error": repr(error),
                    "traceback": traceback.format_exc(),
                }

            summary["stages"].append({
                "stage": stage,
                "passed": result["passed"],
                "error": result.get("error"),
            })

            if not result["passed"]:
                raise RuntimeError(
                    f"Scientific stage failed: {stage}"
                )

    except Exception as error:
        summary["error"] = repr(error)
        summary["traceback"] = traceback.format_exc()

    finally:
        try:
            after = run_logged(
                "archive_after",
                [
                    sys.executable,
                    "verify_archive.py",
                ],
                reference,
                logs,
            )

            summary["archive_after"] = after["passed"]

        except Exception as error:
            summary["archive_after_error"] = repr(error)

        try:
            require_clean_tracked_tree(reference)

            summary["tracked_tree_unchanged"] = (
                source_commit(reference)
                == summary["source_commit"]
            )

        except Exception as error:
            summary["tree_error"] = repr(error)

        completed = {
            record["stage"]
            for record in summary["stages"]
        }

        summary["unexecuted_stages"] = [
            stage for stage in STAGE_NAMES
            if stage not in completed
        ]

        summary["passed"] = bool(
            "error" not in summary
            and summary["archive_before"]
            and summary["archive_after"]
            and summary["tracked_tree_unchanged"]
            and len(summary["track_a"]) == 2
            and all(
                item["passed"]
                for item in summary["track_a"]
            )
            and len(summary["stages"]) == len(STAGE_NAMES)
            and all(
                item["passed"]
                for item in summary["stages"]
            )
        )

        summary["finished_utc"] = utc_now()

        summary["elapsed_seconds"] = (
            time.perf_counter() - started
        )

        write_json_exclusive(
            workspace / "summary.json",
            summary,
        )

        write_json_exclusive(
            workspace / "evidence_manifest.json",
            evidence_manifest(workspace),
        )

        print(
            json.dumps(
                summary,
                indent=2,
                allow_nan=False,
            ),
            flush=True,
        )

    return 0 if summary["passed"] else 1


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
        "--workspace",
        required=True,
        type=Path,
    )

    args = parser.parse_args()

    return run_controller(
        args.reference,
        args.workspace,
    )


if __name__ == "__main__":
    raise SystemExit(main())
