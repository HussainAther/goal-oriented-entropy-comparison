"""Independent post-export audit of numerical reconstruction."""

from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "code" / "compartment"

COUNTS = {
    "discovery": 192,
    "confirmation": 144,
    "prospective_confirmation": 1000,
}

QUANTITIES = (
    "D_error1",
    "D_error2",
    "state_error1",
    "entropy_exact",
    "goal_linear",
    "fisher_norm",
    "fisher_alignment",
    "state_norm",
)

TIMES = np.linspace(0.0, 5.0, 41)

KEYS = ["split", "case_id"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_evidence(suffix, directory=DATA):
    return pd.read_csv(
        directory / f"independent_verification_{suffix}",
        float_precision="round_trip",
    )


def expected_keys():
    return {
        (split, case_id)
        for split, count in COUNTS.items()
        for case_id in range(count)
    }


def check_keys(frame, columns, expected):
    require(
        not frame[columns].isna().any().any(),
        f"Missing identifiers: {columns}",
    )

    require(
        not frame.duplicated(columns).any(),
        f"Duplicate identifiers: {columns}",
    )

    actual = set(
        frame[columns].itertuples(
            index=False, name=None
        )
    )

    require(
        actual == expected,
        f"Incorrect identifier inventory: {columns}",
    )


def finite(values, name):
    require(
        np.isfinite(
            np.asarray(values, dtype=float)
        ).all(),
        f"Nonfinite values: {name}",
    )


def close(actual, expected, name,
          atol=1e-12, rtol=1e-10):

    finite(actual, name)
    finite(expected, name)

    np.testing.assert_allclose(
        actual,
        expected,
        atol=atol,
        rtol=rtol,
        equal_nan=False,
        err_msg=name,
    )


def decimal_divergence(y, reference, weights):
    """Evaluate weighted I-divergence at 50-digit precision."""

    y = np.asarray(y, dtype=float)
    reference = np.asarray(reference, dtype=float)
    weights = np.asarray(weights, dtype=float)

    require(y.shape == reference.shape, "Shape mismatch")
    require(y.ndim == 2, "Expected trajectory matrix")
    require(weights.shape == (y.shape[1],), "Weight shape")

    for values in (y, reference, weights):
        finite(values, "divergence inputs")
        require(
            (values > 0).all(),
            "Nonpositive divergence input",
        )

    output = []

    with localcontext() as context:
        context.prec = 50

        dw = [
            Decimal.from_float(float(v))
            for v in weights
        ]

        for left, right in zip(y, reference):
            total = Decimal(0)

            for a, b, weight in zip(left, right, dw):
                da = Decimal.from_float(float(a))
                db = Decimal.from_float(float(b))

                total += (
                    da * (da / db).ln()
                    - da
                    + db
                ) / weight

            output.append(float(total))

    return np.asarray(output)


def matrix(frame, prefix):
    values = frame[
        [f"{prefix}_1", f"{prefix}_2"]
    ].to_numpy(dtype=float)

    finite(values, prefix)

    return values


def reconstruct_quantities(frame, initial, epsilon):
    frame = frame.sort_values("time")

    require(len(frame) == 41, "Incorrect trajectory size")

    close(
        frame["time"].to_numpy(),
        TIMES,
        "Time grid",
        atol=1e-14,
        rtol=0,
    )

    X = matrix(frame, "reference")
    actual = matrix(frame, "actual")
    p1 = matrix(frame, "p1")
    p2 = matrix(frame, "p2")
    u = matrix(frame, "u")
    w = matrix(frame, "w")
    h = matrix(frame, "h")

    initial = np.asarray(initial, dtype=float)

    for name, values in (
        ("reference", X),
        ("actual", actual),
        ("p1", p1),
        ("p2", p2),
    ):
        require(
            (values > 0).all(),
            f"Nonpositive trajectory: {name}",
        )

    close(X[0], initial, "Reference initial state")

    perturbed = initial + np.array([epsilon, 0.0])

    close(actual[0], perturbed, "Actual initial state")
    close(p1[0], perturbed, "p1 initial state")
    close(p2[0], perturbed, "p2 initial state")

    require(
        np.array_equal(u[0], [1.0, 0.0]),
        "Incorrect initial first variation",
    )

    require(
        np.array_equal(w[0], [0.0, 0.0]),
        "Incorrect initial second coefficient",
    )

    close(h, epsilon**2 * w, "Second-order correction")
    close(p1, X + epsilon * u, "First approximation")
    close(p2, p1 + h, "Second approximation")

    dtrue = decimal_divergence(actual, X, initial)
    d1 = decimal_divergence(p1, X, initial)
    d2 = decimal_divergence(p2, X, initial)

    positive_time = TIMES > 0

    valid = positive_time & (dtrue > 1e-10)

    require(valid.any(), "No valid divergence times")

    error1 = np.mean(
        np.abs(d1[valid] - dtrue[valid])
        / dtrue[valid]
    )

    error2 = np.mean(
        np.abs(d2[valid] - dtrue[valid])
        / dtrue[valid]
    )

    state_error = (
        np.linalg.norm(actual - p1)
        / max(np.linalg.norm(actual), 1e-12)
    )

    # Independent evaluation of the entropy correction:
    # D(p2|X) - D(p1|X), rather than S + C.
    entropy_change = d2 - d1

    S = np.sum(
        h * np.log(p1 / X) / initial,
        axis=1,
    )

    C = decimal_divergence(p2, p1, initial)

    identity_error = np.max(
        np.abs(entropy_change - S - C)
    )

    require(
        identity_error <= 1e-9,
        "Bregman identity discrepancy",
    )

    q = p1 - X
    G = 1.0 / (p1 * initial)

    Q = np.sum(G * q**2, axis=1)
    H = np.sum(G * h**2, axis=1)
    L = np.sum(G * q * h, axis=1)

    pos = positive_time

    denominator = np.maximum(d1[pos], 1e-12)

    state_numerator = np.linalg.norm(
        h[pos] / initial, axis=1
    )

    state_denominator = np.maximum(
        np.linalg.norm(
            epsilon * u[pos] / initial,
            axis=1,
        ),
        1e-14,
    )

    values = {
        "D_error1": float(error1),
        "D_error2": float(error2),
        "state_error1": float(state_error),
        "entropy_exact": float(
            np.mean(
                np.abs(entropy_change[pos])
                / denominator
            )
        ),
        "goal_linear": float(
            np.mean(np.abs(S[pos]) / denominator)
        ),
        "fisher_norm": float(
            np.mean(
                np.sqrt(H[pos])
                / np.maximum(np.sqrt(Q[pos]), 1e-12)
            )
        ),
        "fisher_alignment": float(
            np.mean(
                np.abs(L[pos])
                / np.maximum(Q[pos], 1e-12)
            )
        ),
        "state_norm": float(
            np.mean(
                state_numerator / state_denominator
            )
        ),
        "divergence_label": int(error1 > 0.01),
        "trajectory_label": int(state_error > 0.001),
        "valid_divergence_times": int(valid.sum()),
        "max_identity_error": float(identity_error),
    }

    finite(list(values.values()), "Reconstructed quantities")

    return values


def load_original_cases(directory=DATA):
    original = pd.read_csv(
        directory / "state_sensitivity_cases.csv",
        float_precision="round_trip",
    )

    prospective = pd.read_csv(
        directory / "target_confirmation_cases.csv",
        float_precision="round_trip",
    )

    original["trajectory_label"] = original["label"]

    prospective["divergence_label"] = (
        prospective["D_error1"] > 0.01
    ).astype(int)

    prospective["trajectory_label"] = (
        prospective["state_error1"] > 0.001
    ).astype(int)

    columns = [
        *KEYS,
        "x10", "x20", "epsilon",
        *QUANTITIES,
        "divergence_label",
        "trajectory_label",
    ]

    cases = pd.concat(
        [
            original[columns],
            prospective[columns],
        ],
        ignore_index=True,
    )

    check_keys(cases, KEYS, expected_keys())

    finite(
        cases[columns[2:]].to_numpy(),
        "Archived configurations",
    )

    require(
        (cases[["x10", "x20", "epsilon"]] > 0)
        .all().all(),
        "Nonpositive initial states or perturbations",
    )

    require(
        (cases[list(QUANTITIES)] >= 0).all().all(),
        "Negative archived diagnostic",
    )

    for name, error, threshold in (
        ("divergence_label", "D_error1", 0.01),
        ("trajectory_label", "state_error1", 0.001),
    ):
        require(
            np.array_equal(
                cases[name].to_numpy(),
                (cases[error] > threshold)
                .astype(int).to_numpy(),
            ),
            f"Incorrect archived {name}",
        )

    return cases.set_index(KEYS)


def audit_trajectories(directory=DATA):
    original = load_original_cases(directory)

    cases = read_evidence("cases.csv", directory)
    levels = read_evidence("levels.csv", directory)
    trajectories = read_evidence("trajectories.csv", directory)

    keys = expected_keys()

    check_keys(cases, KEYS, keys)

    check_keys(
        levels,
        [*KEYS, "level"],
        {
            (*key, level)
            for key in keys
            for level in range(1, 5)
        },
    )

    require(
        len(trajectories) == 1336 * 41,
        "Incorrect trajectory inventory",
    )

    require(
        not trajectories.duplicated(
            [*KEYS, "time"]
        ).any(),
        "Duplicate trajectory time",
    )

    require(
        set(
            trajectories[KEYS]
            .itertuples(index=False, name=None)
        ) == keys,
        "Incorrect trajectory configuration keys",
    )

    cases = cases.set_index(KEYS)

    finest = (
        levels[levels["level"] == 4]
        .set_index(KEYS)
    )

    discrepancies = {
        quantity: [] for quantity in QUANTITIES
    }

    threshold_margins = {
        "divergence_label": [],
        "trajectory_label": [],
    }

    completed = 0

    for key, frame in trajectories.groupby(
        KEYS, sort=True
    ):
        archived = original.loc[key]
        evidence = cases.loc[key]
        level = finest.loc[key]

        result = reconstruct_quantities(
            frame,
            [archived["x10"], archived["x20"]],
            archived["epsilon"],
        )

        for quantity in QUANTITIES:
            computed = result[quantity]

            recorded = evidence[
                f"archive_{quantity}_value"
            ]

            close(
                computed,
                recorded,
                f"{key}: {quantity}",
                atol=1e-10,
                rtol=1e-8,
            )

            close(
                recorded,
                level[quantity],
                f"{key}: finest {quantity}",
            )

            discrepancies[quantity].append(
                abs(computed - recorded)
            )

        for label, error, threshold in (
            ("divergence_label", "D_error1", 0.01),
            ("trajectory_label", "state_error1", 0.001),
        ):
            require(
                result[label]
                == archived[label]
                == evidence[f"archived_{label}"]
                == evidence[f"reconstructed_{label}"]
                == level[label],
                f"{key}: inconsistent {label}",
            )

            threshold_margins[label].append(
                (
                    abs(result[error] - threshold),
                    key,
                )
            )

        require(
            result["valid_divergence_times"]
            == evidence["valid_divergence_times"]
            == level["valid_divergence_times"],
            f"{key}: divergence time count",
        )

        completed += 1

        if completed % 200 == 0:
            print(
                f"Audited {completed}/1336 configurations"
            )

    require(completed == 1336, "Incomplete audit")

    print("\nIndependent trajectory reconstruction:")

    for quantity, values in discrepancies.items():
        print(
            f"{quantity:18s} "
            f"max discrepancy={max(values):.12e}"
        )

    print("\nNearest reconstructed warning thresholds:")

    for label, margins in threshold_margins.items():
        margin, key = min(margins)

        print(
            f"{label}: {key}, margin={margin:.12e}"
        )

    print("\nPASS: all 54,776 trajectory records")
    print("PASS: all 10,688 reconstructed quantities")
    print("PASS: all 2,672 warning labels")

    return discrepancies



def audit_acceptance(directory=DATA):
    """Reconstruct all archived acceptance decisions."""

    original = load_original_cases(directory)

    cases = read_evidence(
        "cases.csv", directory
    )

    levels = read_evidence(
        "levels.csv", directory
    )

    keys = expected_keys()

    check_keys(cases, KEYS, keys)

    check_keys(
        levels,
        [*KEYS, "level"],
        {
            (*key, level)
            for key in keys
            for level in range(1, 5)
        },
    )

    cases = cases.set_index(KEYS).sort_index()
    original = original.sort_index()

    finest = (
        levels[levels["level"] == 4]
        .set_index(KEYS)
        .sort_index()
    )

    previous = (
        levels[levels["level"] == 3]
        .set_index(KEYS)
        .sort_index()
    )

    records = []

    for comparison in ("archive", "convergence"):
        for quantity in QUANTITIES:

            if comparison == "archive":
                value = finest[quantity].to_numpy()
                reference = original[quantity].to_numpy()
            else:
                value = previous[quantity].to_numpy()
                reference = finest[quantity].to_numpy()

            finite(value, quantity)
            finite(reference, quantity)

            require(
                (value >= 0).all()
                and (reference >= 0).all(),
                f"Negative diagnostic: {quantity}",
            )

            absolute = np.abs(value - reference)

            atol = (
                1e-8
                if quantity == "state_error1"
                else 1e-7
            )

            tolerance = (
                atol + 1e-5 * np.abs(reference)
            )

            ratio = absolute / tolerance
            passed = absolute <= tolerance

            prefix = f"{comparison}_{quantity}"

            for field, computed in (
                ("value", value),
                ("reference", reference),
                ("absolute_discrepancy", absolute),
                ("tolerance", tolerance),
                ("tolerance_ratio", ratio),
            ):
                close(
                    cases[f"{prefix}_{field}"],
                    computed,
                    f"{prefix}_{field}",
                    atol=1e-15,
                    rtol=1e-10,
                )

            require(
                np.array_equal(
                    cases[f"{prefix}_passed"].to_numpy(),
                    passed,
                ),
                f"Incorrect acceptance flag: {prefix}",
            )

            require(
                passed.all(),
                f"Acceptance failure: {prefix}",
            )

            for key, difference, fraction, flag in zip(
                cases.index,
                absolute,
                ratio,
                passed,
            ):
                records.append({
                    "split": key[0],
                    "case_id": key[1],
                    "comparison": comparison,
                    "quantity": quantity,
                    "absolute_discrepancy": difference,
                    "tolerance_ratio": fraction,
                    "passed": bool(flag),
                })

    for label, error, threshold in (
        ("divergence_label", "D_error1", 0.01),
        ("trajectory_label", "state_error1", 0.001),
    ):
        archived = original[label].to_numpy()

        reconstructed = (
            finest[error].to_numpy() > threshold
        ).astype(int)

        passed = archived == reconstructed

        require(
            np.array_equal(
                cases[f"archived_{label}"],
                archived,
            ),
            f"Incorrect archived {label}",
        )

        require(
            np.array_equal(
                cases[f"reconstructed_{label}"],
                reconstructed,
            ),
            f"Incorrect reconstructed {label}",
        )

        require(
            np.array_equal(
                cases[f"{label}_passed"],
                passed,
            ),
            f"Incorrect label acceptance: {label}",
        )

        require(
            passed.all(),
            f"Label acceptance failure: {label}",
        )

        for key, flag in zip(cases.index, passed):
            records.append({
                "split": key[0],
                "case_id": key[1],
                "comparison": "label",
                "quantity": label,
                "absolute_discrepancy": np.nan,
                "tolerance_ratio": np.nan,
                "passed": bool(flag),
            })

    result = pd.DataFrame(records)

    require(
        len(result) == 24048,
        "Incorrect acceptance comparison count",
    )

    require(
        result["passed"].all(),
        "Acceptance comparison failure",
    )

    print("PASS: 10,688 archive comparisons")
    print("PASS: 10,688 convergence comparisons")
    print("PASS: 2,672 warning-label decisions")
    print("PASS: all 24,048 acceptance comparisons")

    return result


def audit_acceptance_summary(records, directory=DATA):
    """Recalculate the 72 acceptance summary records."""

    summary = read_evidence(
        "summary.csv", directory
    )

    columns = [
        "scope", "comparison", "quantity"
    ]

    expected = {
        (scope, comparison, quantity)
        for scope in (*COUNTS, "all")
        for comparison in ("archive", "convergence")
        for quantity in QUANTITIES
    }

    expected.update({
        (scope, "label", label)
        for scope in (*COUNTS, "all")
        for label in (
            "divergence_label",
            "trajectory_label",
        )
    })

    check_keys(summary, columns, expected)

    for row in summary.itertuples(index=False):
        block = records[
            (records["comparison"] == row.comparison)
            & (records["quantity"] == row.quantity)
        ]

        if row.scope != "all":
            block = block[
                block["split"] == row.scope
            ]

        expected_count = (
            sum(COUNTS.values())
            if row.scope == "all"
            else COUNTS[row.scope]
        )

        evaluated = len(block)
        passed = int(block["passed"].sum())

        require(
            row.expected_count == expected_count,
            "Incorrect expected count",
        )

        require(
            row.evaluated_count == evaluated,
            "Incorrect evaluated count",
        )

        require(
            row.missing_count
            == expected_count - evaluated,
            "Incorrect missing count",
        )

        require(
            row.passed_count == passed,
            "Incorrect passed count",
        )

        require(
            row.failed_count == evaluated - passed,
            "Incorrect failed count",
        )

        statistics = (
            "median_absolute_discrepancy",
            "p95_absolute_discrepancy",
            "max_absolute_discrepancy",
            "max_tolerance_ratio",
        )

        if row.comparison == "label":
            require(
                all(
                    pd.isna(getattr(row, name))
                    for name in statistics
                ),
                "Unexpected label summary statistics",
            )
        else:
            differences = block[
                "absolute_discrepancy"
            ].to_numpy()

            computed = (
                np.median(differences),
                np.quantile(differences, 0.95),
                np.max(differences),
                block["tolerance_ratio"].max(),
            )

            for name, value in zip(
                statistics, computed
            ):
                close(
                    getattr(row, name),
                    value,
                    f"{row.scope}/{row.quantity}/{name}",
                    atol=1e-15,
                    rtol=1e-10,
                )

    print("PASS: all 72 acceptance summary records")


def audit_convergence_summary(directory=DATA):
    """Reconstruct available Richardson-level summaries."""

    levels = read_evidence(
        "levels.csv", directory
    )

    summary = read_evidence(
        "convergence_summary.csv", directory
    )

    quantities = (
        "u", "w", "p1", "p2", *QUANTITIES
    )

    keys = expected_keys()

    check_keys(
        levels,
        [*KEYS, "level"],
        {
            (*key, level)
            for key in keys
            for level in range(1, 5)
        },
    )

    shifts = (0.04, 0.02, 0.01, 0.005, 0.0025)

    for level in range(1, 5):
        block = levels[levels["level"] == level]

        close(
            block["coarse_fraction"],
            shifts[level - 1],
            "Coarse Richardson fraction",
        )

        close(
            block["fine_fraction"],
            shifts[level],
            "Fine Richardson fraction",
        )

        finite(
            block[list(QUANTITIES)],
            "Richardson quantities",
        )

        require(
            (block[list(QUANTITIES)] >= 0)
            .all().all(),
            "Negative Richardson diagnostic",
        )

        for label, error, threshold in (
            ("divergence_label", "D_error1", 0.01),
            ("trajectory_label", "state_error1", 0.001),
        ):
            require(
                np.array_equal(
                    block[label],
                    (block[error] > threshold)
                    .astype(int),
                ),
                f"Incorrect level {level} {label}",
            )

    changes = [
        f"change_{quantity}"
        for quantity in quantities
    ]

    first = levels[levels["level"] == 1]
    later = levels[levels["level"] > 1]

    require(
        first[changes].isna().all().all(),
        "Level 1 changes must be undefined",
    )

    finite(later[changes], "Richardson changes")

    require(
        (later[changes] >= 0).all().all(),
        "Negative Richardson change",
    )

    for level in range(2, 5):
        current = (
            levels[levels["level"] == level]
            .set_index(KEYS)
            .sort_index()
        )

        previous = (
            levels[levels["level"] == level - 1]
            .set_index(KEYS)
            .sort_index()
        )

        for quantity in QUANTITIES:
            computed = np.abs(
                current[quantity].to_numpy()
                - previous[quantity].to_numpy()
            )

            close(
                current[f"change_{quantity}"],
                computed,
                f"Level {level}: {quantity}",
                atol=1e-15,
                rtol=1e-10,
            )

    expected = {
        (scope, level, quantity)
        for scope in (*COUNTS, "all")
        for level in range(2, 5)
        for quantity in quantities
    }

    check_keys(
        summary,
        ["scope", "level", "quantity"],
        expected,
    )

    for row in summary.itertuples(index=False):
        block = levels[
            levels["level"] == row.level
        ]

        if row.scope != "all":
            block = block[
                block["split"] == row.scope
            ]

        values = block[
            f"change_{row.quantity}"
        ].to_numpy()

        require(
            row.evaluated_count == len(values),
            "Incorrect convergence summary count",
        )

        for name, value in (
            ("median_change", np.median(values)),
            ("p95_change", np.quantile(values, 0.95)),
            ("max_change", np.max(values)),
        ):
            close(
                getattr(row, name),
                value,
                f"{row.scope}/{row.quantity}/{name}",
                atol=1e-15,
                rtol=1e-10,
            )

    print("PASS: all 5,344 Richardson-level records")
    print("PASS: all 144 convergence summary records")

    print(
        "LIMITATION: earlier trajectory-level changes "
        "are summarized rather than independently "
        "reconstructed."
    )


def audit_residuals(directory=DATA):
    """Check the raw initial-condition residual inventory."""

    residuals = read_evidence(
        "initial_residuals.csv", directory
    )

    original = load_original_cases(directory)

    fractions = (
        0.04, 0.02, 0.01, 0.005, 0.0025
    )

    check_keys(
        residuals,
        [*KEYS, "fraction"],
        {
            (*key, fraction)
            for key in expected_keys()
            for fraction in fractions
        },
    )

    columns = [
        "delta",
        "u_initial_residual",
        "w_initial_residual",
    ]

    finite(residuals[columns], "Initial residuals")

    require(
        (residuals[columns] >= 0).all().all(),
        "Negative initial residual",
    )

    for row in residuals.itertuples(index=False):
        initial = original.loc[
            (row.split, row.case_id), "x10"
        ]

        close(
            row.delta,
            row.fraction * initial,
            "Finite-difference displacement",
        )

    print("PASS: all 6,680 initial residual records")

    for name in columns[1:]:
        print(
            f"{name}: "
            f"maximum={residuals[name].max():.12e}"
        )


def audit_metadata(directory=DATA):
    """Verify execution metadata and failure inventory."""

    import json

    metadata = json.loads(
        (
            directory /
            "independent_verification_environment.json"
        ).read_text()
    )

    expected = {
        "solver": "Radau",
        "solver_rtol": 1e-12,
        "solver_atol": 1e-14,
        "shift_fractions": [
            0.04, 0.02, 0.01, 0.005, 0.0025
        ],
        "expected_configurations": 1336,
        "completed_configurations": 1336,
        "failure_records": 0,
    }

    for key, value in expected.items():
        require(
            metadata[key] == value,
            f"Incorrect execution metadata: {key}",
        )

    require(
        metadata["numerical_acceptance_passed"] is True,
        "Unsuccessful numerical acceptance",
    )

    elapsed = metadata["elapsed_seconds"]

    require(
        np.isfinite(elapsed) and elapsed > 0,
        "Invalid execution time",
    )

    failures = read_evidence(
        "failures.csv", directory
    )

    require(
        list(failures.columns) == [
            "split", "case_id", "category",
            "quantity", "message",
        ],
        "Incorrect failure schema",
    )

    require(
        failures.empty,
        "Nonempty failure inventory",
    )

    print("PASS: execution metadata")
    print("PASS: zero recorded failures")


def audit_independent_numerical(directory=DATA):
    """Run the complete read-only post-export audit."""

    print("INDEPENDENT POST-EXPORT NUMERICAL AUDIT")

    audit_metadata(directory)
    audit_residuals(directory)

    records = audit_acceptance(directory)

    audit_acceptance_summary(records, directory)
    audit_convergence_summary(directory)

    audit_trajectories(directory)

    print(
        "\nALL INDEPENDENT POST-EXPORT "
        "AUDIT CHECKS PASSED"
    )


if __name__ == "__main__":
    audit_independent_numerical()
