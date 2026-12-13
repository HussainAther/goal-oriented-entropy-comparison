"""Isolated execution without modifying reference evidence."""

from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time


STAGE_NAMES = (
    "ecology",
    "synthetic_original",
    "synthetic_trajectory",
    "synthetic_prospective",
    "ecological_bootstrap",
    "geometry",
    "independent_numerical",
    "elementary",
)

THREAD_SETTINGS = {
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "BLIS_NUM_THREADS": "1",
    "PYTHONHASHSEED": "0",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(
            stream, "sha256"
        ).hexdigest()


def git_output(root, *arguments):
    return subprocess.check_output(
        ["git", "-C", str(root), *arguments]
    )


def source_commit(root):
    return git_output(
        root, "rev-parse", "HEAD"
    ).decode().strip()


def require_clean_tracked_tree(root):
    for arguments in (
        ("diff", "--exit-code"),
        ("diff", "--cached", "--exit-code"),
    ):
        subprocess.run(
            ["git", "-C", str(root), *arguments],
            check=True,
        )


def tracked_paths(root):
    raw = git_output(root, "ls-files", "-z")

    paths = [
        Path(os.fsdecode(value))
        for value in raw.split(b"\0")
        if value
    ]

    require(
        len(paths) == len(set(paths)),
        "Duplicate tracked paths.",
    )

    return paths


def outside_reference(reference, destination):
    reference = Path(reference).resolve()
    destination = Path(destination).resolve()

    require(
        destination != reference
        and reference not in destination.parents
        and destination not in reference.parents,
        "Execution directory must be separate "
        "from the reference repository.",
    )

    return destination


def safe_child(root, relative):
    root = Path(root).resolve()
    relative = Path(relative)

    require(
        not relative.is_absolute(),
        f"Absolute path prohibited: {relative}",
    )

    require(
        ".." not in relative.parts,
        f"Path traversal prohibited: {relative}",
    )

    candidate = root / relative
    resolved = candidate.resolve()

    require(
        root in resolved.parents,
        f"Path escapes execution directory: {relative}",
    )

    require(
        resolved == candidate,
        f"Symbolic path prohibited: {relative}",
    )

    return candidate


def snapshot_repository(reference, destination):
    reference = Path(reference).resolve()

    destination = outside_reference(
        reference, destination
    )

    require_clean_tracked_tree(reference)

    require(
        not destination.exists(),
        f"Snapshot already exists: {destination}",
    )

    paths = tracked_paths(reference)

    destination.mkdir(parents=True)

    copied = []

    for relative in paths:
        source = safe_child(reference, relative)
        target = safe_child(destination, relative)

        require(
            source.is_file()
            and not source.is_symlink(),
            f"Unsupported tracked path: {relative}",
        )

        target.parent.mkdir(
            parents=True, exist_ok=True
        )

        shutil.copy2(source, target)

        require(
            sha256(source) == sha256(target),
            f"Snapshot checksum mismatch: {relative}",
        )

        copied.append(str(relative))

    return {
        "source_commit": source_commit(reference),
        "tracked_files_copied": len(copied),
        "destination": str(destination),
    }


def remove_generated_outputs(
    reference, execution, relative_paths
):
    execution = outside_reference(
        reference, execution
    )

    require(
        execution.is_dir(),
        "Execution directory does not exist.",
    )

    removed = []

    for relative in relative_paths:
        path = safe_child(execution, relative)

        if not path.exists():
            continue

        require(
            path.is_file()
            and not path.is_symlink(),
            f"Refusing to remove: {path}",
        )

        path.unlink()
        removed.append(str(relative))

    return removed


def execution_environment():
    environment = os.environ.copy()
    environment.update(THREAD_SETTINGS)

    environment["PYTHONUNBUFFERED"] = "1"

    return environment


def write_json_exclusive(path, content):
    path = Path(path)

    path.parent.mkdir(
        parents=True, exist_ok=True
    )

    with path.open("x", encoding="utf-8") as stream:
        json.dump(
            content,
            stream,
            indent=2,
            allow_nan=False,
        )

        stream.write("\n")


def run_logged(
    name,
    command,
    execution,
    log_directory,
    timeout=7200,
):
    require(
        re.fullmatch(r"[a-zA-Z0-9_-]+", name)
        is not None,
        "Invalid stage name.",
    )

    execution = Path(execution).resolve()
    log_directory = Path(log_directory).resolve()

    log_directory.mkdir(
        parents=True, exist_ok=True
    )

    log_path = log_directory / f"{name}.log"
    status_path = log_directory / f"{name}.json"

    require(
        not log_path.exists()
        and not status_path.exists(),
        f"Stage evidence already exists: {name}",
    )

    started = time.perf_counter()

    status = {
        "stage": name,
        "command": list(map(str, command)),
        "working_directory": str(execution),
        "returncode": None,
        "timed_out": False,
        "exception": None,
    }

    with log_path.open(
        "x", encoding="utf-8"
    ) as stream:

        try:
            completed = subprocess.run(
                command,
                cwd=execution,
                env=execution_environment(),
                stdout=stream,
                stderr=subprocess.STDOUT,
                timeout=timeout,
                check=False,
            )

            status["returncode"] = (
                completed.returncode
            )

        except subprocess.TimeoutExpired as exc:
            status["timed_out"] = True
            status["exception"] = repr(exc)

        except Exception as exc:
            status["exception"] = repr(exc)

    status["elapsed_seconds"] = (
        time.perf_counter() - started
    )

    status["passed"] = (
        status["returncode"] == 0
        and not status["timed_out"]
        and status["exception"] is None
    )

    write_json_exclusive(status_path, status)

    print(
        f"{name}: "
        f"{'PASS' if status['passed'] else 'FAIL'} "
        f"({status['elapsed_seconds']:.3f}s)",
        flush=True,
    )

    return status


def run_python(
    name,
    script,
    execution,
    log_directory,
    timeout=7200,
):
    script = safe_child(execution, script)

    require(
        script.is_file(),
        f"Missing Python entry point: {script}",
    )

    return run_logged(
        name,
        [sys.executable, "-u", str(script)],
        execution,
        log_directory,
        timeout=timeout,
    )


def collect_outputs(
    execution, destination, relative_paths
):
    execution = Path(execution).resolve()
    destination = Path(destination).resolve()

    require(
        execution != destination
        and execution not in destination.parents
        and destination not in execution.parents,
        "Output destination must be separate "
        "from the execution directory.",
    )

    inventory = []

    for relative in relative_paths:
        source = safe_child(execution, relative)
        target = safe_child(destination, relative)

        require(
            source.is_file(),
            f"Missing generated evidence: {relative}",
        )

        require(
            not target.exists(),
            f"Evidence destination exists: {target}",
        )

        target.parent.mkdir(
            parents=True, exist_ok=True
        )

        shutil.copy2(source, target)

        digest = sha256(source)

        require(
            digest == sha256(target),
            f"Evidence copy mismatch: {relative}",
        )

        inventory.append({
            "path": str(relative),
            "bytes": target.stat().st_size,
            "sha256": digest,
        })

    return inventory
