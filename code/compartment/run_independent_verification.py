"""Independent numerical verification of compartment benchmarks.

Uses Radau integration and finite-difference sensitivities.
Does not import the original benchmark or analytic derivatives.

Protocol: protocols/independent_numerical_verification.md
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]

TIMES = np.linspace(0.0, 5.0, 41)

RTOL = 1e-12
ATOL = 1e-14

SHIFT_FRACTIONS = (
    0.04,
    0.02,
    0.01,
    0.005,
    0.0025,
)

SPLIT_COUNTS = {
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

PARAMETERS = (
    "alpha", "beta", "k", "K", "rho",
)

DIVERGENCE_THRESHOLD = 0.01
TRAJECTORY_THRESHOLD = 0.001


def require(condition, message):
    """Raise an explicit verification failure."""

    if not condition:
        raise ValueError(message)


def compartment_rhs(t, x, parameters):
    """Independently implemented nonlinear vector field."""

    alpha, beta, k, K, rho = parameters

    x1, x2 = x

    transfer = k * x1 / (K + x1)

    return np.array([
        -alpha * x1 - transfer + rho * x2,
        transfer - (beta + rho) * x2,
    ])


def integrate(rhs, initial, times=TIMES):
    """Integrate using the prespecified independent solver."""

    initial = np.asarray(initial, dtype=float)
    times = np.asarray(times, dtype=float)

    require(
        np.isfinite(initial).all(),
        "Nonfinite initial state",
    )

    require(
        (initial > 0).all(),
        "Nonpositive initial state",
    )

    solution = solve_ivp(
        rhs,
        (float(times[0]), float(times[-1])),
        initial,
        method="Radau",
        t_eval=times,
        rtol=RTOL,
        atol=ATOL,
    )

    if not solution.success:
        raise RuntimeError(
            f"Radau integration failed: {solution.message}"
        )

    require(
        np.array_equal(solution.t, times),
        "Incomplete or incorrect evaluation grid",
    )

    values = solution.y.T

    require(
        values.shape == (len(times), len(initial)),
        "Incorrect trajectory shape",
    )

    require(
        np.isfinite(values).all(),
        "Nonfinite trajectory",
    )

    require(
        (values > 0).all(),
        "Nonpositive trajectory",
    )

    return values


def centered_coefficients(reference, plus, minus, delta):
    """Centered first variation and second Taylor coefficient."""

    require(
        np.isfinite(delta) and delta > 0,
        "Invalid finite-difference step",
    )

    reference = np.asarray(reference, dtype=float)
    plus = np.asarray(plus, dtype=float)
    minus = np.asarray(minus, dtype=float)

    require(
        reference.shape == plus.shape == minus.shape,
        "Inconsistent finite-difference trajectory shapes",
    )

    u = (plus - minus) / (2.0 * delta)

    w = (
        (plus - reference) + (minus - reference)
    ) / (2.0 * delta**2)

    require(
        np.isfinite(u).all() and np.isfinite(w).all(),
        "Nonfinite finite-difference coefficients",
    )

    return u, w


def enforce_initial_conditions(u, w):
    """Record residuals and enforce known initial conditions."""

    u = np.array(u, dtype=float, copy=True)
    w = np.array(w, dtype=float, copy=True)

    expected_u = np.zeros(u.shape[1])
    expected_u[0] = 1.0

    residuals = {
        "u_initial_residual": float(
            np.max(np.abs(u[0] - expected_u))
        ),
        "w_initial_residual": float(
            np.max(np.abs(w[0]))
        ),
    }

    u[0] = expected_u
    w[0] = 0.0

    return u, w, residuals


def richardson(coarse, fine):
    """Fourth-order extrapolation for centered differences."""

    coarse = np.asarray(coarse, dtype=float)
    fine = np.asarray(fine, dtype=float)

    require(
        coarse.shape == fine.shape,
        "Inconsistent Richardson coefficient shapes",
    )

    result = (4.0 * fine - coarse) / 3.0

    require(
        np.isfinite(result).all(),
        "Nonfinite Richardson coefficient",
    )

    return result


def reconstruct_sensitivities(rhs, initial, times=TIMES):
    """Reconstruct all five centered and four Richardson levels."""

    initial = np.asarray(initial, dtype=float)

    reference = integrate(rhs, initial, times)

    centered = []

    for fraction in SHIFT_FRACTIONS:
        delta = fraction * initial[0]

        shift = np.zeros_like(initial)
        shift[0] = delta

        plus = integrate(
            rhs, initial + shift, times
        )

        minus = integrate(
            rhs, initial - shift, times
        )

        u, w = centered_coefficients(
            reference, plus, minus, delta
        )

        u, w, residuals = enforce_initial_conditions(
            u, w
        )

        centered.append({
            "fraction": fraction,
            "delta": delta,
            "u": u,
            "w": w,
            **residuals,
        })

    levels = []

    for index in range(1, len(centered)):
        coarse = centered[index - 1]
        fine = centered[index]

        u = richardson(coarse["u"], fine["u"])
        w = richardson(coarse["w"], fine["w"])

        u, w, residuals = enforce_initial_conditions(
            u, w
        )

        levels.append({
            "level": index,
            "coarse_fraction": coarse["fraction"],
            "fine_fraction": fine["fraction"],
            "u": u,
            "w": w,
            **residuals,
        })

    require(
        len(centered) == 5 and len(levels) == 4,
        "Incorrect sensitivity reconstruction levels",
    )

    return reference, centered, levels


def reconstruct_approximations(reference, u, w, epsilon):
    """Construct first- and second-order approximations."""

    p1 = reference + epsilon * u

    h = epsilon**2 * w

    p2 = p1 + h

    for name, values in (
        ("p1", p1),
        ("p2", p2),
        ("h", h),
    ):
        require(
            np.isfinite(values).all(),
            f"Nonfinite reconstructed {name}",
        )

    require(
        (p1 > 0).all(),
        "Nonpositive first-order approximation",
    )

    require(
        (p2 > 0).all(),
        "Nonpositive second-order approximation",
    )

    return p1, p2, h


def reconstruct_case(row):
    """Reconstruct one archived configuration at every level."""

    parameters = tuple(
        float(row[name]) for name in PARAMETERS
    )

    initial = np.array([
        float(row["x10"]),
        float(row["x20"]),
    ])

    epsilon = float(row["epsilon"])

    require(
        np.isfinite(parameters).all()
        and np.all(np.asarray(parameters) > 0),
        "Invalid model parameters",
    )

    require(
        np.isfinite(epsilon) and epsilon > 0,
        "Invalid archived perturbation",
    )

    def rhs(t, x):
        return compartment_rhs(t, x, parameters)

    reference, centered, levels = (
        reconstruct_sensitivities(rhs, initial)
    )

    shift = np.array([epsilon, 0.0])

    actual = integrate(
        rhs, initial + shift
    )

    for level in levels:
        p1, p2, h = reconstruct_approximations(
            reference,
            level["u"],
            level["w"],
            epsilon,
        )

        level.update({
            "p1": p1,
            "p2": p2,
            "h": h,
        })

    return {
        "split": str(row["split"]),
        "case_id": int(row["case_id"]),
        "initial": initial,
        "epsilon": epsilon,
        "reference": reference,
        "actual": actual,
        "centered": centered,
        "levels": levels,
    }


def divergence_kernel(z):
    """Stable evaluation of (1+z)*log(1+z)-z."""

    z = np.asarray(z, dtype=float)

    require(
        np.isfinite(z).all() and (z > -1).all(),
        "Invalid divergence kernel argument",
    )

    result = np.empty_like(z)

    small = np.abs(z) < 1e-3

    q = z[small]

    result[small] = q**2 * (
        1.0 / 2.0
        + q * (
            -1.0 / 6.0
            + q * (
                1.0 / 12.0
                + q * (
                    -1.0 / 20.0
                    + q * (
                        1.0 / 30.0
                        - q / 42.0
                    )
                )
            )
        )
    )

    q = z[~small]

    result[~small] = (
        (1.0 + q) * np.log1p(q) - q
    )

    return result


def weighted_divergence(y, reference, weights):
    """Generalized I-divergence with fixed initial weights."""

    y = np.asarray(y, dtype=float)
    reference = np.asarray(reference, dtype=float)
    weights = np.asarray(weights, dtype=float)

    for array in (y, reference, weights):
        require(
            np.isfinite(array).all()
            and (array > 0).all(),
            "Invalid divergence state or weight",
        )

    require(
        y.shape == reference.shape,
        "Divergence shape mismatch",
    )

    z = (y - reference) / reference

    result = np.sum(
        reference * divergence_kernel(z) / weights,
        axis=-1,
    )

    require(
        np.isfinite(result).all()
        and (result >= 0).all(),
        "Invalid divergence value",
    )

    return result


def compute_quantities(
    reference,
    actual,
    p1,
    p2,
    h,
    u,
    epsilon,
    weights,
    times=TIMES,
):
    """Independently evaluate the archived diagnostic definitions."""

    dtrue = weighted_divergence(
        actual, reference, weights
    )

    d1 = weighted_divergence(
        p1, reference, weights
    )

    d2 = weighted_divergence(
        p2, reference, weights
    )

    pos = np.asarray(times) > 0

    valid = pos & (dtrue > 1e-10)

    require(
        valid.any(),
        "No usable divergence-error evaluation times",
    )

    err1 = np.mean(
        np.abs(d1[valid] - dtrue[valid])
        / dtrue[valid]
    )

    err2 = np.mean(
        np.abs(d2[valid] - dtrue[valid])
        / dtrue[valid]
    )

    state_error1 = (
        np.linalg.norm(actual - p1)
        / max(np.linalg.norm(actual), 1e-12)
    )

    q = p1 - reference

    S = np.sum(
        h * np.log1p(q / reference) / weights,
        axis=1,
    )

    C = weighted_divergence(
        p2, p1, weights
    )

    identity_error = float(
        np.max(np.abs((d2 - d1) - (S + C)))
    )

    require(
        identity_error <= 1e-9,
        "Bregman identity tolerance exceeded",
    )

    denominator = np.maximum(
        d1[pos], 1e-12
    )

    metric = 1.0 / (p1[pos] * weights)

    Q = np.sum(
        metric * q[pos]**2,
        axis=1,
    )

    H = np.sum(
        metric * h[pos]**2,
        axis=1,
    )

    L = np.sum(
        metric * q[pos] * h[pos],
        axis=1,
    )

    fisher_norm = np.mean(
        np.sqrt(H)
        / np.maximum(np.sqrt(Q), 1e-12)
    )

    fisher_alignment = np.mean(
        np.abs(L)
        / np.maximum(Q, 1e-12)
    )

    state_norm = np.mean(
        np.linalg.norm(h[pos] / weights, axis=1)
        / np.maximum(
            np.linalg.norm(
                epsilon * u[pos] / weights,
                axis=1,
            ),
            1e-14,
        )
    )

    values = {
        "D_error1": float(err1),
        "D_error2": float(err2),
        "state_error1": float(state_error1),
        "entropy_exact": float(
            np.mean(
                np.abs(S[pos] + C[pos])
                / denominator
            )
        ),
        "goal_linear": float(
            np.mean(np.abs(S[pos]) / denominator)
        ),
        "fisher_norm": float(fisher_norm),
        "fisher_alignment": float(fisher_alignment),
        "state_norm": float(state_norm),
    }

    require(
        set(values) == set(QUANTITIES),
        "Incorrect diagnostic inventory",
    )

    require(
        np.isfinite(list(values.values())).all()
        and min(values.values()) >= 0,
        "Invalid reconstructed diagnostic",
    )

    return {
        **values,
        "divergence_label": int(
            err1 > DIVERGENCE_THRESHOLD
        ),
        "trajectory_label": int(
            state_error1 > TRAJECTORY_THRESHOLD
        ),
        "max_identity_error": identity_error,
        "valid_divergence_times": int(valid.sum()),
    }


def evaluate_levels(reconstruction):
    """Evaluate all four Richardson reconstructions."""

    for level in reconstruction["levels"]:
        level["quantities"] = compute_quantities(
            reconstruction["reference"],
            reconstruction["actual"],
            level["p1"],
            level["p2"],
            level["h"],
            level["u"],
            reconstruction["epsilon"],
            reconstruction["initial"],
        )

    return reconstruction


def quantity_tolerance(name, reference):
    """Prespecified mixed absolute-relative tolerance."""

    require(
        name in QUANTITIES,
        f"Unknown numerical quantity: {name}",
    )

    absolute = (
        1e-8 if name == "state_error1" else 1e-7
    )

    return absolute + 1e-5 * abs(reference)


def compare_quantity(name, value, reference):
    """Compare one numerical quantity against its reference."""

    require(
        np.isfinite(value)
        and np.isfinite(reference),
        "Nonfinite comparison value",
    )

    discrepancy = abs(value - reference)

    tolerance = quantity_tolerance(
        name, reference
    )

    return {
        "value": float(value),
        "reference": float(reference),
        "absolute_discrepancy": float(discrepancy),
        "tolerance": float(tolerance),
        "tolerance_ratio": float(
            discrepancy / tolerance
        ),
        "passed": bool(discrepancy <= tolerance),
    }


def load_archived_cases(directory=OUT):
    """Read and validate the fixed archived configurations."""

    directory = Path(directory)

    original = pd.read_csv(
        directory / "state_sensitivity_cases.csv",
        float_precision="round_trip",
    )

    prospective = pd.read_csv(
        directory / "target_confirmation_cases.csv",
        float_precision="round_trip",
    )

    require(
        len(original) == 336,
        "Incorrect original archive size",
    )

    require(
        len(prospective) == 1000,
        "Incorrect prospective archive size",
    )

    require(
        set(original["split"])
        == {"discovery", "confirmation"},
        "Incorrect original split inventory",
    )

    require(
        set(prospective["split"])
        == {"prospective_confirmation"},
        "Incorrect prospective split inventory",
    )

    original["trajectory_label"] = original["label"]

    prospective["divergence_label"] = (
        prospective["label"]
    )

    prospective["trajectory_label"] = (
        prospective["state_error1"]
        > TRAJECTORY_THRESHOLD
    ).astype(int)

    columns = [
        "split",
        "case_id",
        *PARAMETERS,
        "x10",
        "x20",
        "epsilon",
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

    require(
        len(cases) == 1336,
        "Incorrect total configuration count",
    )

    require(
        not cases.isna().any().any(),
        "Missing archived configuration value",
    )

    require(
        not cases.duplicated(
            ["split", "case_id"]
        ).any(),
        "Duplicate archived configuration",
    )

    numeric = cases[columns[1:]].to_numpy(
        dtype=float
    )

    require(
        np.isfinite(numeric).all(),
        "Nonfinite archived numerical value",
    )

    positive_columns = [
        *PARAMETERS,
        "x10",
        "x20",
        "epsilon",
    ]

    require(
        (cases[positive_columns] > 0).all().all(),
        "Nonpositive archived parameter or initial state",
    )

    require(
        (cases[list(QUANTITIES)] >= 0).all().all(),
        "Negative archived diagnostic or error",
    )

    require(
        set(cases["split"]) == set(SPLIT_COUNTS),
        "Incorrect split inventory",
    )

    for split, count in SPLIT_COUNTS.items():
        subset = cases[cases["split"] == split]

        require(
            len(subset) == count,
            f"Incorrect configuration count: {split}",
        )

        require(
            np.array_equal(
                np.sort(subset["case_id"].to_numpy()),
                np.arange(count),
            ),
            f"Incomplete case identifiers: {split}",
        )

    for label, quantity, threshold in (
        (
            "divergence_label",
            "D_error1",
            DIVERGENCE_THRESHOLD,
        ),
        (
            "trajectory_label",
            "state_error1",
            TRAJECTORY_THRESHOLD,
        ),
    ):
        require(
            cases[label].isin([0, 1]).all(),
            f"Invalid archived label: {label}",
        )

        expected = (
            cases[quantity] > threshold
        ).astype(int)

        require(
            np.array_equal(
                cases[label].to_numpy(),
                expected.to_numpy(),
            ),
            f"Archived label inconsistency: {label}",
        )

    return cases.reset_index(drop=True)


def case_evidence(row, reconstruction):
    """Construct numerical comparisons and retained evidence."""

    keys = {
        "split": str(row["split"]),
        "case_id": int(row["case_id"]),
    }

    levels = reconstruction["levels"]

    finest = levels[-1]

    previous = levels[-2]

    current_values = finest["quantities"]

    previous_values = previous["quantities"]

    case_record = {
        **keys,
        "max_identity_error":
            current_values["max_identity_error"],
        "valid_divergence_times":
            current_values["valid_divergence_times"],
    }

    failures = []

    for name in QUANTITIES:
        archive = compare_quantity(
            name,
            current_values[name],
            float(row[name]),
        )

        convergence = compare_quantity(
            name,
            previous_values[name],
            current_values[name],
        )

        for comparison, result in (
            ("archive", archive),
            ("convergence", convergence),
        ):
            for field, value in result.items():
                case_record[
                    f"{comparison}_{name}_{field}"
                ] = value

            if not result["passed"]:
                failures.append({
                    **keys,
                    "category": comparison,
                    "quantity": name,
                    "message": (
                        "Numerical tolerance exceeded"
                    ),
                })

    for label in (
        "divergence_label",
        "trajectory_label",
    ):
        expected = int(row[label])

        observed = int(current_values[label])

        passed = expected == observed

        case_record[f"archived_{label}"] = expected

        case_record[f"reconstructed_{label}"] = observed

        case_record[f"{label}_passed"] = passed

        if not passed:
            failures.append({
                **keys,
                "category": "label",
                "quantity": label,
                "message": "Warning label disagreement",
            })

    level_records = []

    for index, level in enumerate(levels):
        record = {
            **keys,
            "level": level["level"],
            "coarse_fraction": level["coarse_fraction"],
            "fine_fraction": level["fine_fraction"],
            **level["quantities"],
        }

        for name in ("u", "w", "p1", "p2"):
            record[f"max_abs_{name}"] = float(
                np.max(np.abs(level[name]))
            )

            if index > 0:
                record[f"change_{name}"] = float(
                    np.max(np.abs(
                        level[name]
                        - levels[index - 1][name]
                    ))
                )

        for name in QUANTITIES:
            if index > 0:
                record[f"change_{name}"] = abs(
                    level["quantities"][name]
                    - levels[index - 1]["quantities"][name]
                )

        level_records.append(record)

    residual_records = []

    for centered in reconstruction["centered"]:
        residual_records.append({
            **keys,
            "fraction": centered["fraction"],
            "delta": centered["delta"],
            "u_initial_residual":
                centered["u_initial_residual"],
            "w_initial_residual":
                centered["w_initial_residual"],
        })

    trajectory_records = []

    arrays = {
        "reference": reconstruction["reference"],
        "actual": reconstruction["actual"],
        "p1": finest["p1"],
        "p2": finest["p2"],
        "u": finest["u"],
        "w": finest["w"],
        "h": finest["h"],
    }

    for index, t in enumerate(TIMES):
        record = {
            **keys,
            "time": float(t),
        }

        for name, array in arrays.items():
            for component in range(2):
                record[f"{name}_{component + 1}"] = (
                    float(array[index, component])
                )

        trajectory_records.append(record)

    return {
        "case": case_record,
        "levels": level_records,
        "trajectories": trajectory_records,
        "residuals": residual_records,
        "failures": failures,
    }


def divergence_kernel(z):
    """Stable evaluation of (1+z)*log(1+z)-z."""

    z = np.asarray(z, dtype=float)

    require(
        np.isfinite(z).all() and (z > -1).all(),
        "Invalid divergence kernel argument",
    )

    result = np.empty_like(z)

    small = np.abs(z) < 1e-3

    q = z[small]

    result[small] = q**2 * (
        1.0 / 2.0
        + q * (
            -1.0 / 6.0
            + q * (
                1.0 / 12.0
                + q * (
                    -1.0 / 20.0
                    + q * (
                        1.0 / 30.0
                        - q / 42.0
                    )
                )
            )
        )
    )

    q = z[~small]

    result[~small] = (
        (1.0 + q) * np.log1p(q) - q
    )

    return result


def weighted_divergence(y, reference, weights):
    """Generalized I-divergence with fixed initial weights."""

    y = np.asarray(y, dtype=float)
    reference = np.asarray(reference, dtype=float)
    weights = np.asarray(weights, dtype=float)

    for array in (y, reference, weights):
        require(
            np.isfinite(array).all()
            and (array > 0).all(),
            "Invalid divergence state or weight",
        )

    require(
        y.shape == reference.shape,
        "Divergence shape mismatch",
    )

    z = (y - reference) / reference

    result = np.sum(
        reference * divergence_kernel(z) / weights,
        axis=-1,
    )

    require(
        np.isfinite(result).all()
        and (result >= 0).all(),
        "Invalid divergence value",
    )

    return result


def compute_quantities(
    reference,
    actual,
    p1,
    p2,
    h,
    u,
    epsilon,
    weights,
    times=TIMES,
):
    """Independently evaluate the archived diagnostic definitions."""

    dtrue = weighted_divergence(
        actual, reference, weights
    )

    d1 = weighted_divergence(
        p1, reference, weights
    )

    d2 = weighted_divergence(
        p2, reference, weights
    )

    pos = np.asarray(times) > 0

    valid = pos & (dtrue > 1e-10)

    require(
        valid.any(),
        "No usable divergence-error evaluation times",
    )

    err1 = np.mean(
        np.abs(d1[valid] - dtrue[valid])
        / dtrue[valid]
    )

    err2 = np.mean(
        np.abs(d2[valid] - dtrue[valid])
        / dtrue[valid]
    )

    state_error1 = (
        np.linalg.norm(actual - p1)
        / max(np.linalg.norm(actual), 1e-12)
    )

    q = p1 - reference

    S = np.sum(
        h * np.log1p(q / reference) / weights,
        axis=1,
    )

    C = weighted_divergence(
        p2, p1, weights
    )

    identity_error = float(
        np.max(np.abs((d2 - d1) - (S + C)))
    )

    require(
        identity_error <= 1e-9,
        "Bregman identity tolerance exceeded",
    )

    denominator = np.maximum(
        d1[pos], 1e-12
    )

    metric = 1.0 / (p1[pos] * weights)

    Q = np.sum(
        metric * q[pos]**2,
        axis=1,
    )

    H = np.sum(
        metric * h[pos]**2,
        axis=1,
    )

    L = np.sum(
        metric * q[pos] * h[pos],
        axis=1,
    )

    fisher_norm = np.mean(
        np.sqrt(H)
        / np.maximum(np.sqrt(Q), 1e-12)
    )

    fisher_alignment = np.mean(
        np.abs(L)
        / np.maximum(Q, 1e-12)
    )

    state_norm = np.mean(
        np.linalg.norm(h[pos] / weights, axis=1)
        / np.maximum(
            np.linalg.norm(
                epsilon * u[pos] / weights,
                axis=1,
            ),
            1e-14,
        )
    )

    values = {
        "D_error1": float(err1),
        "D_error2": float(err2),
        "state_error1": float(state_error1),
        "entropy_exact": float(
            np.mean(
                np.abs(S[pos] + C[pos])
                / denominator
            )
        ),
        "goal_linear": float(
            np.mean(np.abs(S[pos]) / denominator)
        ),
        "fisher_norm": float(fisher_norm),
        "fisher_alignment": float(fisher_alignment),
        "state_norm": float(state_norm),
    }

    require(
        set(values) == set(QUANTITIES),
        "Incorrect diagnostic inventory",
    )

    require(
        np.isfinite(list(values.values())).all()
        and min(values.values()) >= 0,
        "Invalid reconstructed diagnostic",
    )

    return {
        **values,
        "divergence_label": int(
            err1 > DIVERGENCE_THRESHOLD
        ),
        "trajectory_label": int(
            state_error1 > TRAJECTORY_THRESHOLD
        ),
        "max_identity_error": identity_error,
        "valid_divergence_times": int(valid.sum()),
    }


def evaluate_levels(reconstruction):
    """Evaluate all four Richardson reconstructions."""

    for level in reconstruction["levels"]:
        level["quantities"] = compute_quantities(
            reconstruction["reference"],
            reconstruction["actual"],
            level["p1"],
            level["p2"],
            level["h"],
            level["u"],
            reconstruction["epsilon"],
            reconstruction["initial"],
        )

    return reconstruction


def quantity_tolerance(name, reference):
    """Prespecified mixed absolute-relative tolerance."""

    require(
        name in QUANTITIES,
        f"Unknown numerical quantity: {name}",
    )

    absolute = (
        1e-8 if name == "state_error1" else 1e-7
    )

    return absolute + 1e-5 * abs(reference)


def compare_quantity(name, value, reference):
    """Compare one numerical quantity against its reference."""

    require(
        np.isfinite(value)
        and np.isfinite(reference),
        "Nonfinite comparison value",
    )

    discrepancy = abs(value - reference)

    tolerance = quantity_tolerance(
        name, reference
    )

    return {
        "value": float(value),
        "reference": float(reference),
        "absolute_discrepancy": float(discrepancy),
        "tolerance": float(tolerance),
        "tolerance_ratio": float(
            discrepancy / tolerance
        ),
        "passed": bool(discrepancy <= tolerance),
    }


def load_archived_cases(directory=OUT):
    """Read and validate the fixed archived configurations."""

    directory = Path(directory)

    original = pd.read_csv(
        directory / "state_sensitivity_cases.csv",
        float_precision="round_trip",
    )

    prospective = pd.read_csv(
        directory / "target_confirmation_cases.csv",
        float_precision="round_trip",
    )

    require(
        len(original) == 336,
        "Incorrect original archive size",
    )

    require(
        len(prospective) == 1000,
        "Incorrect prospective archive size",
    )

    require(
        set(original["split"])
        == {"discovery", "confirmation"},
        "Incorrect original split inventory",
    )

    require(
        set(prospective["split"])
        == {"prospective_confirmation"},
        "Incorrect prospective split inventory",
    )

    original["trajectory_label"] = original["label"]

    prospective["divergence_label"] = (
        prospective["label"]
    )

    prospective["trajectory_label"] = (
        prospective["state_error1"]
        > TRAJECTORY_THRESHOLD
    ).astype(int)

    columns = [
        "split",
        "case_id",
        *PARAMETERS,
        "x10",
        "x20",
        "epsilon",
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

    require(
        len(cases) == 1336,
        "Incorrect total configuration count",
    )

    require(
        not cases.isna().any().any(),
        "Missing archived configuration value",
    )

    require(
        not cases.duplicated(
            ["split", "case_id"]
        ).any(),
        "Duplicate archived configuration",
    )

    numeric = cases[columns[1:]].to_numpy(
        dtype=float
    )

    require(
        np.isfinite(numeric).all(),
        "Nonfinite archived numerical value",
    )

    positive_columns = [
        *PARAMETERS,
        "x10",
        "x20",
        "epsilon",
    ]

    require(
        (cases[positive_columns] > 0).all().all(),
        "Nonpositive archived parameter or initial state",
    )

    require(
        (cases[list(QUANTITIES)] >= 0).all().all(),
        "Negative archived diagnostic or error",
    )

    require(
        set(cases["split"]) == set(SPLIT_COUNTS),
        "Incorrect split inventory",
    )

    for split, count in SPLIT_COUNTS.items():
        subset = cases[cases["split"] == split]

        require(
            len(subset) == count,
            f"Incorrect configuration count: {split}",
        )

        require(
            np.array_equal(
                np.sort(subset["case_id"].to_numpy()),
                np.arange(count),
            ),
            f"Incomplete case identifiers: {split}",
        )

    for label, quantity, threshold in (
        (
            "divergence_label",
            "D_error1",
            DIVERGENCE_THRESHOLD,
        ),
        (
            "trajectory_label",
            "state_error1",
            TRAJECTORY_THRESHOLD,
        ),
    ):
        require(
            cases[label].isin([0, 1]).all(),
            f"Invalid archived label: {label}",
        )

        expected = (
            cases[quantity] > threshold
        ).astype(int)

        require(
            np.array_equal(
                cases[label].to_numpy(),
                expected.to_numpy(),
            ),
            f"Archived label inconsistency: {label}",
        )

    return cases.reset_index(drop=True)


def case_evidence(row, reconstruction):
    """Construct numerical comparisons and retained evidence."""

    keys = {
        "split": str(row["split"]),
        "case_id": int(row["case_id"]),
    }

    levels = reconstruction["levels"]

    finest = levels[-1]

    previous = levels[-2]

    current_values = finest["quantities"]

    previous_values = previous["quantities"]

    case_record = {
        **keys,
        "max_identity_error":
            current_values["max_identity_error"],
        "valid_divergence_times":
            current_values["valid_divergence_times"],
    }

    failures = []

    for name in QUANTITIES:
        archive = compare_quantity(
            name,
            current_values[name],
            float(row[name]),
        )

        convergence = compare_quantity(
            name,
            previous_values[name],
            current_values[name],
        )

        for comparison, result in (
            ("archive", archive),
            ("convergence", convergence),
        ):
            for field, value in result.items():
                case_record[
                    f"{comparison}_{name}_{field}"
                ] = value

            if not result["passed"]:
                failures.append({
                    **keys,
                    "category": comparison,
                    "quantity": name,
                    "message": (
                        "Numerical tolerance exceeded"
                    ),
                })

    for label in (
        "divergence_label",
        "trajectory_label",
    ):
        expected = int(row[label])

        observed = int(current_values[label])

        passed = expected == observed

        case_record[f"archived_{label}"] = expected

        case_record[f"reconstructed_{label}"] = observed

        case_record[f"{label}_passed"] = passed

        if not passed:
            failures.append({
                **keys,
                "category": "label",
                "quantity": label,
                "message": "Warning label disagreement",
            })

    level_records = []

    for index, level in enumerate(levels):
        record = {
            **keys,
            "level": level["level"],
            "coarse_fraction": level["coarse_fraction"],
            "fine_fraction": level["fine_fraction"],
            **level["quantities"],
        }

        for name in ("u", "w", "p1", "p2"):
            record[f"max_abs_{name}"] = float(
                np.max(np.abs(level[name]))
            )

            if index > 0:
                record[f"change_{name}"] = float(
                    np.max(np.abs(
                        level[name]
                        - levels[index - 1][name]
                    ))
                )

        for name in QUANTITIES:
            if index > 0:
                record[f"change_{name}"] = abs(
                    level["quantities"][name]
                    - levels[index - 1]["quantities"][name]
                )

        level_records.append(record)

    residual_records = []

    for centered in reconstruction["centered"]:
        residual_records.append({
            **keys,
            "fraction": centered["fraction"],
            "delta": centered["delta"],
            "u_initial_residual":
                centered["u_initial_residual"],
            "w_initial_residual":
                centered["w_initial_residual"],
        })

    trajectory_records = []

    arrays = {
        "reference": reconstruction["reference"],
        "actual": reconstruction["actual"],
        "p1": finest["p1"],
        "p2": finest["p2"],
        "u": finest["u"],
        "w": finest["w"],
        "h": finest["h"],
    }

    for index, t in enumerate(TIMES):
        record = {
            **keys,
            "time": float(t),
        }

        for name, array in arrays.items():
            for component in range(2):
                record[f"{name}_{component + 1}"] = (
                    float(array[index, component])
                )

        trajectory_records.append(record)

    return {
        "case": case_record,
        "levels": level_records,
        "trajectories": trajectory_records,
        "residuals": residual_records,
        "failures": failures,
    }


def summarize_evidence(cases):
    """Summarize numerical agreement by ensemble and overall."""

    records = []

    scopes = {
        split: cases[cases["split"] == split]
        for split in SPLIT_COUNTS
    }

    scopes["all"] = cases

    for scope, subset in scopes.items():
        expected_count = (
            sum(SPLIT_COUNTS.values())
            if scope == "all"
            else SPLIT_COUNTS[scope]
        )

        for comparison in ("archive", "convergence"):
            for quantity in QUANTITIES:
                prefix = f"{comparison}_{quantity}"

                errors = subset[
                    f"{prefix}_absolute_discrepancy"
                ].to_numpy(dtype=float)

                ratios = subset[
                    f"{prefix}_tolerance_ratio"
                ].to_numpy(dtype=float)

                passed = subset[
                    f"{prefix}_passed"
                ].to_numpy(dtype=bool)

                records.append({
                    "scope": scope,
                    "comparison": comparison,
                    "quantity": quantity,
                    "expected_count": expected_count,
                    "evaluated_count": len(subset),
                    "missing_count":
                        expected_count - len(subset),
                    "passed_count": int(passed.sum()),
                    "failed_count": int((~passed).sum()),
                    "median_absolute_discrepancy":
                        float(np.median(errors))
                        if len(errors) else np.nan,
                    "p95_absolute_discrepancy":
                        float(np.quantile(errors, 0.95))
                        if len(errors) else np.nan,
                    "max_absolute_discrepancy":
                        float(np.max(errors))
                        if len(errors) else np.nan,
                    "max_tolerance_ratio":
                        float(np.max(ratios))
                        if len(ratios) else np.nan,
                })

        for label in (
            "divergence_label",
            "trajectory_label",
        ):
            passed = subset[
                f"{label}_passed"
            ].to_numpy(dtype=bool)

            records.append({
                "scope": scope,
                "comparison": "label",
                "quantity": label,
                "expected_count": expected_count,
                "evaluated_count": len(subset),
                "missing_count":
                    expected_count - len(subset),
                "passed_count": int(passed.sum()),
                "failed_count": int((~passed).sum()),
                "median_absolute_discrepancy": np.nan,
                "p95_absolute_discrepancy": np.nan,
                "max_absolute_discrepancy": np.nan,
                "max_tolerance_ratio": np.nan,
            })

    return pd.DataFrame(records)


def empty_case_frame():
    """Provide a valid schema even if every reconstruction fails."""

    columns = [
        "split",
        "case_id",
        "max_identity_error",
        "valid_divergence_times",
    ]

    for comparison in ("archive", "convergence"):
        for quantity in QUANTITIES:
            for field in (
                "value",
                "reference",
                "absolute_discrepancy",
                "tolerance",
                "tolerance_ratio",
                "passed",
            ):
                columns.append(
                    f"{comparison}_{quantity}_{field}"
                )

    for label in (
        "divergence_label",
        "trajectory_label",
    ):
        columns.extend([
            f"archived_{label}",
            f"reconstructed_{label}",
            f"{label}_passed",
        ])

    return pd.DataFrame(columns=columns)


def summarize_convergence(levels):
    """Summarize successive Richardson-level changes."""

    records = []

    scopes = {
        split: levels[levels["split"] == split]
        for split in SPLIT_COUNTS
    }

    scopes["all"] = levels

    for scope, subset in scopes.items():
        for level in (2, 3, 4):
            current = subset[
                subset["level"] == level
            ]

            for quantity in (
                "u", "w", "p1", "p2", *QUANTITIES
            ):
                values = current[
                    f"change_{quantity}"
                ].to_numpy(dtype=float)

                records.append({
                    "scope": scope,
                    "level": level,
                    "quantity": quantity,
                    "evaluated_count": len(values),
                    "median_change":
                        float(np.median(values))
                        if len(values) else np.nan,
                    "p95_change":
                        float(np.quantile(values, 0.95))
                        if len(values) else np.nan,
                    "max_change":
                        float(np.max(values))
                        if len(values) else np.nan,
                })

    return pd.DataFrame(records)


def classify_failure(error):
    """Categorize reconstruction failures without suppressing them."""

    message = str(error).lower()

    if "nonpositive" in message:
        return "positivity"

    if "integration" in message:
        return "integration"

    if "nonfinite" in message:
        return "nonfinite"

    if "bregman" in message:
        return "identity"

    if "grid" in message or "shape" in message:
        return "trajectory_structure"

    return "reconstruction"


def run_verification(cases):
    """Execute the fixed numerical verification serially."""

    case_records = []
    level_records = []
    trajectory_records = []
    residual_records = []
    failures = []

    total = len(cases)

    for index, row in enumerate(
        cases.to_dict("records"), start=1
    ):
        keys = {
            "split": str(row["split"]),
            "case_id": int(row["case_id"]),
        }

        try:
            reconstruction = reconstruct_case(row)

            reconstruction = evaluate_levels(
                reconstruction
            )

            evidence = case_evidence(
                row, reconstruction
            )

        except Exception as error:
            failures.append({
                **keys,
                "category": classify_failure(error),
                "quantity": "",
                "message": (
                    f"{type(error).__name__}: {error}"
                ),
            })

            print(
                f"FAIL: {keys}: {error}",
                flush=True,
            )

        else:
            case_records.append(evidence["case"])

            level_records.extend(
                evidence["levels"]
            )

            trajectory_records.extend(
                evidence["trajectories"]
            )

            residual_records.extend(
                evidence["residuals"]
            )

            failures.extend(evidence["failures"])

        if index % 25 == 0 or index == total:
            print(
                f"Processed {index}/{total}; "
                f"completed={len(case_records)}; "
                f"failure_records={len(failures)}",
                flush=True,
            )

    case_frame = (
        pd.DataFrame(case_records)
        if case_records
        else empty_case_frame()
    )

    level_frame = pd.DataFrame(level_records)

    if level_frame.empty:
        level_frame = pd.DataFrame(columns=[
            "split",
            "case_id",
            "level",
            *[
                f"change_{quantity}"
                for quantity in (
                    "u", "w", "p1", "p2", *QUANTITIES
                )
            ],
        ])

    failure_frame = pd.DataFrame(
        failures,
        columns=[
            "split",
            "case_id",
            "category",
            "quantity",
            "message",
        ],
    )

    return {
        "cases": case_frame,
        "levels": level_frame,
        "trajectories":
            pd.DataFrame(trajectory_records),
        "initial_residuals":
            pd.DataFrame(residual_records),
        "failures": failure_frame,
        "summary":
            summarize_evidence(case_frame),
        "convergence_summary":
            summarize_convergence(level_frame),
    }


def verify_protected_archives():
    """Run the existing archive-integrity verifier."""

    import subprocess
    import sys

    subprocess.run(
        [
            sys.executable,
            str(ROOT / "verify_archive.py"),
        ],
        cwd=ROOT,
        check=True,
    )


def export_evidence(evidence, directory):
    """Export independent numerical evidence."""

    directory = Path(directory)

    directory.mkdir(
        parents=True, exist_ok=True
    )

    for name, frame in evidence.items():
        destination = directory / (
            f"independent_verification_{name}.csv"
        )

        temporary = destination.with_suffix(
            ".csv.tmp"
        )

        frame.to_csv(
            temporary,
            index=False,
            float_format="%.17g",
        )

        temporary.replace(destination)

        print(
            f"Saved {destination.name}: "
            f"{len(frame)} records",
            flush=True,
        )



def evidence_keys_complete(evidence):
    """Require complete and unique experimental record keys."""

    expected_cases = {
        (split, case_id)
        for split, count in SPLIT_COUNTS.items()
        for case_id in range(count)
    }

    specifications = {
        "cases": (
            ["split", "case_id"],
            expected_cases,
        ),
        "levels": (
            ["split", "case_id", "level"],
            {
                (*key, level)
                for key in expected_cases
                for level in range(1, 5)
            },
        ),
        "trajectories": (
            ["split", "case_id", "time"],
            {
                (*key, float(t))
                for key in expected_cases
                for t in TIMES
            },
        ),
        "initial_residuals": (
            ["split", "case_id", "fraction"],
            {
                (*key, fraction)
                for key in expected_cases
                for fraction in SHIFT_FRACTIONS
            },
        ),
    }

    for name, (columns, expected) in specifications.items():
        frame = evidence[name]

        if not set(columns).issubset(frame.columns):
            return False

        if frame[columns].isna().any().any():
            return False

        if frame.duplicated(columns).any():
            return False

        observed = set(
            frame[columns].itertuples(
                index=False, name=None
            )
        )

        if observed != expected:
            return False

    return True


def acceptance_passed(evidence):
    """Require complete evidence and all acceptance checks."""

    expected = sum(SPLIT_COUNTS.values())

    expected_sizes = {
        "cases": expected,
        "levels": expected * 4,
        "trajectories": expected * len(TIMES),
        "initial_residuals":
            expected * len(SHIFT_FRACTIONS),
        "summary": 72,
        "convergence_summary": 144,
    }

    complete = all(
        len(evidence[name]) == count
        for name, count in expected_sizes.items()
    )

    summary = evidence["summary"]

    comparisons_pass = (
        (summary["failed_count"] == 0).all()
        and (summary["missing_count"] == 0).all()
        and (
            summary["passed_count"]
            == summary["expected_count"]
        ).all()
    )

    return bool(
        complete
        and evidence_keys_complete(evidence)
        and comparisons_pass
        and evidence["failures"].empty
    )


def main():
    """Execute the complete prespecified verification."""

    import json
    import platform
    import sys
    import time

    import scipy

    started = time.perf_counter()

    verify_protected_archives()

    cases = load_archived_cases()

    print(
        f"Starting independent reconstruction "
        f"of {len(cases)} configurations.",
        flush=True,
    )

    evidence = run_verification(cases)

    export_evidence(evidence, OUT)

    passed = acceptance_passed(evidence)

    elapsed = time.perf_counter() - started

    metadata = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "operating_system": platform.platform(),
        "architecture": platform.machine(),
        "solver": "Radau",
        "solver_rtol": RTOL,
        "solver_atol": ATOL,
        "shift_fractions": list(SHIFT_FRACTIONS),
        "expected_configurations": len(cases),
        "completed_configurations":
            len(evidence["cases"]),
        "failure_records":
            len(evidence["failures"]),
        "elapsed_seconds": elapsed,
        "numerical_acceptance_passed": passed,
    }

    metadata_path = (
        OUT
        / "independent_verification_environment.json"
    )

    metadata_path.write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    print("\n=== Overall numerical results ===")

    summary = evidence["summary"]

    print(
        summary[summary["scope"] == "all"]
        .to_string(index=False)
    )

    print("\n=== Execution metadata ===")

    print(json.dumps(metadata, indent=2))

    verify_protected_archives()

    if not passed:
        print(
            "\nFAIL: numerical acceptance criteria "
            "were not satisfied.",
            file=sys.stderr,
        )

        return 1

    print(
        "\nPASS: all independent numerical "
        "acceptance criteria satisfied."
    )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
