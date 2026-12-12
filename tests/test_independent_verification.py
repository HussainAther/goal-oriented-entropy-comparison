"""Analytical regression tests for independent verification."""

from decimal import Decimal, localcontext
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]

sys.path.insert(
    0, str(ROOT / "code" / "compartment")
)

import run_independent_verification as iv


@pytest.fixture(scope="module")
def linear_solution():
    a = 0.3
    initial = np.array([1.0])

    def rhs(t, x):
        return -a * x

    reference, centered, levels = (
        iv.reconstruct_sensitivities(
            rhs, initial
        )
    )

    exact = np.exp(-a * iv.TIMES)

    return reference, centered, levels, exact


@pytest.fixture(scope="module")
def nonlinear_solution():
    a = 0.3
    x0 = 1.0

    def rhs(t, x):
        return -a * x**2

    reference, centered, levels = (
        iv.reconstruct_sensitivities(
            rhs, np.array([x0])
        )
    )

    denominator = 1 + a * iv.TIMES * x0

    return {
        "reference": reference,
        "centered": centered,
        "levels": levels,
        "exact_reference": x0 / denominator,
        "exact_u": 1 / denominator**2,
        "exact_w":
            -a * iv.TIMES / denominator**3,
    }


def test_linear_reference(linear_solution):
    reference, _, _, exact = linear_solution

    np.testing.assert_allclose(
        reference[:, 0],
        exact,
        atol=1e-11,
        rtol=1e-10,
    )


def test_linear_first_variation(linear_solution):
    _, _, levels, exact = linear_solution

    np.testing.assert_allclose(
        levels[-1]["u"][:, 0],
        exact,
        atol=1e-8,
        rtol=1e-7,
    )


def test_linear_second_coefficient(linear_solution):
    _, _, levels, _ = linear_solution

    np.testing.assert_allclose(
        levels[-1]["w"],
        0.0,
        atol=1e-7,
        rtol=0,
    )


def test_nonlinear_reference(nonlinear_solution):
    result = nonlinear_solution

    np.testing.assert_allclose(
        result["reference"][:, 0],
        result["exact_reference"],
        atol=1e-11,
        rtol=1e-10,
    )


def test_nonlinear_first_variation(nonlinear_solution):
    result = nonlinear_solution

    np.testing.assert_allclose(
        result["levels"][-1]["u"][:, 0],
        result["exact_u"],
        atol=1e-8,
        rtol=1e-7,
    )


def test_nonlinear_second_coefficient(nonlinear_solution):
    result = nonlinear_solution

    np.testing.assert_allclose(
        result["levels"][-1]["w"][:, 0],
        result["exact_w"],
        atol=1e-7,
        rtol=1e-6,
    )


@pytest.mark.parametrize(
    "coefficient,exact_name",
    [
        ("u", "exact_u"),
        ("w", "exact_w"),
    ],
)
def test_richardson_improves_coarse_estimate(
    nonlinear_solution,
    coefficient,
    exact_name,
):
    result = nonlinear_solution

    exact = result[exact_name]

    coarse_error = np.max(np.abs(
        result["centered"][0][coefficient][:, 0]
        - exact
    ))

    richardson_error = np.max(np.abs(
        result["levels"][0][coefficient][:, 0]
        - exact
    ))

    assert richardson_error < coarse_error


def test_initial_conditions(nonlinear_solution):
    result = nonlinear_solution

    for level in (
        result["centered"] + result["levels"]
    ):
        np.testing.assert_array_equal(
            level["u"][0], [1.0]
        )

        np.testing.assert_array_equal(
            level["w"][0], [0.0]
        )


def test_centered_coefficients_exact_polynomial():
    reference = np.array([[2.0, 3.0]])

    u = np.array([[0.5, 0.7]])

    w = np.array([[-0.2, 0.4]])

    delta = 0.01

    plus = (
        reference + delta*u + delta**2*w
    )

    minus = (
        reference - delta*u + delta**2*w
    )

    actual_u, actual_w = (
        iv.centered_coefficients(
            reference, plus, minus, delta
        )
    )

    np.testing.assert_allclose(
        actual_u, u, atol=1e-12, rtol=0
    )

    np.testing.assert_allclose(
        actual_w, w, atol=1e-10, rtol=0
    )


def test_richardson_cancels_quadratic_error():
    exact = np.array([1.0, -2.0])

    coefficient = np.array([3.0, 4.0])

    delta = 0.1

    coarse = exact + coefficient*delta**2

    fine = exact + coefficient*(delta/2)**2

    np.testing.assert_allclose(
        iv.richardson(coarse, fine),
        exact,
        atol=1e-14,
        rtol=0,
    )


@pytest.mark.parametrize(
    "z",
    [
        -0.9,
        -0.1,
        -0.001001,
        -0.001,
        -0.000999,
        -1e-8,
        -1e-12,
        0.0,
        1e-12,
        1e-8,
        0.000999,
        0.001,
        0.001001,
        0.1,
        1.0,
    ],
)
def test_divergence_kernel_high_precision(z):
    with localcontext() as context:
        context.prec = 80

        value = Decimal.from_float(z)

        expected = float(
            (1 + value)*(1 + value).ln()
            - value
        )

    observed = float(
        iv.divergence_kernel(
            np.array([z])
        )[0]
    )

    assert observed >= 0

    np.testing.assert_allclose(
        observed,
        expected,
        atol=1e-30,
        rtol=1e-10,
    )


def test_weighted_self_divergence():
    x = np.array([
        [1.0, 2.0],
        [3.0, 4.0],
    ])

    np.testing.assert_array_equal(
        iv.weighted_divergence(
            x, x, np.array([1.0, 2.0])
        ),
        [0.0, 0.0],
    )


def test_bregman_identity():
    reference = np.array([
        [1.0, 2.0],
        [1.2, 1.8],
    ])

    p1 = reference + np.array([0.1, 0.2])

    h = np.array([
        [-0.01, 0.02],
        [0.03, -0.01],
    ])

    p2 = p1 + h

    weights = np.array([1.0, 2.0])

    left = (
        iv.weighted_divergence(
            p2, reference, weights
        )
        - iv.weighted_divergence(
            p1, reference, weights
        )
    )

    right = (
        np.sum(
            h*np.log(p1/reference)/weights,
            axis=1,
        )
        + iv.weighted_divergence(
            p2, p1, weights
        )
    )

    np.testing.assert_allclose(
        left,
        right,
        atol=1e-14,
        rtol=1e-10,
    )


def test_zero_correction_diagnostics():
    reference = np.tile(
        [1.0, 2.0], (41, 1)
    )

    u = np.tile(
        [1.0, 0.0], (41, 1)
    )

    epsilon = 0.2

    p1 = reference + epsilon*u

    h = np.zeros_like(reference)

    values = iv.compute_quantities(
        reference,
        p1.copy(),
        p1,
        p1.copy(),
        h,
        u,
        epsilon,
        np.array([1.0, 2.0]),
    )

    for quantity in iv.QUANTITIES:
        assert values[quantity] == 0.0

    assert values["divergence_label"] == 0
    assert values["trajectory_label"] == 0


@pytest.mark.parametrize(
    "quantity",
    iv.QUANTITIES,
)
def test_comparison_acceptance(quantity):
    reference = 0.01

    tolerance = iv.quantity_tolerance(
        quantity, reference
    )

    assert iv.compare_quantity(
        quantity,
        reference + 0.9*tolerance,
        reference,
    )["passed"]

    assert not iv.compare_quantity(
        quantity,
        reference + 1.1*tolerance,
        reference,
    )["passed"]


@pytest.mark.parametrize(
    "value",
    [np.nan, np.inf, -np.inf],
)
def test_nonfinite_comparison_rejected(value):
    with pytest.raises(ValueError):
        iv.compare_quantity(
            "D_error1", value, 0.01
        )


def test_invalid_initial_state():
    with pytest.raises(
        ValueError, match="Nonpositive"
    ):
        iv.integrate(
            lambda t, x: -x,
            np.array([0.0]),
        )


def test_nonpositive_approximation():
    with pytest.raises(
        ValueError, match="Nonpositive"
    ):
        iv.reconstruct_approximations(
            np.ones((41, 2)),
            -np.ones((41, 2)),
            np.zeros((41, 2)),
            2.0,
        )


def test_archived_configuration_inventory():
    cases = iv.load_archived_cases()

    assert len(cases) == 1336

    assert cases["divergence_label"].sum() == 823

    assert cases["trajectory_label"].sum() == 779


@pytest.mark.parametrize(
    "corruption",
    ["duplicate", "nonfinite", "label", "parameter"],
)
def test_corrupted_archive_rejected(
    tmp_path, corruption
):
    original = pd.read_csv(
        iv.OUT / "state_sensitivity_cases.csv",
        float_precision="round_trip",
    )

    prospective = pd.read_csv(
        iv.OUT / "target_confirmation_cases.csv",
        float_precision="round_trip",
    )

    if corruption == "duplicate":
        original.iloc[1] = original.iloc[0]

    elif corruption == "nonfinite":
        original.loc[0, "D_error1"] = np.inf

    elif corruption == "label":
        original.loc[0, "label"] = (
            1 - original.loc[0, "label"]
        )

    elif corruption == "parameter":
        original.loc[0, "alpha"] = -1.0

    original.to_csv(
        tmp_path / "state_sensitivity_cases.csv",
        index=False,
    )

    prospective.to_csv(
        tmp_path / "target_confirmation_cases.csv",
        index=False,
    )

    with pytest.raises(ValueError):
        iv.load_archived_cases(tmp_path)


def test_empty_evidence_rejected():
    cases = iv.load_archived_cases()

    evidence = iv.run_verification(
        cases.iloc[:0]
    )

    assert not iv.acceptance_passed(evidence)

    assert len(evidence["summary"]) == 72

    assert len(
        evidence["convergence_summary"]
    ) == 144


def test_failed_configuration_retained(monkeypatch):
    cases = iv.load_archived_cases().iloc[:1]

    def fail(row):
        raise RuntimeError(
            "Radau integration failed"
        )

    monkeypatch.setattr(
        iv, "reconstruct_case", fail
    )

    evidence = iv.run_verification(cases)

    assert evidence["cases"].empty

    assert len(evidence["failures"]) == 1

    failure = evidence["failures"].iloc[0]

    assert failure["category"] == "integration"

    assert failure["case_id"] == cases.iloc[0]["case_id"]

    assert not iv.acceptance_passed(evidence)


def test_evidence_key_integrity(monkeypatch):
    monkeypatch.setattr(
        iv, "SPLIT_COUNTS", {"test": 1}
    )

    evidence = {
        "cases": pd.DataFrame([
            {"split": "test", "case_id": 0}
        ]),
        "levels": pd.DataFrame([
            {
                "split": "test",
                "case_id": 0,
                "level": level,
            }
            for level in range(1, 5)
        ]),
        "trajectories": pd.DataFrame([
            {
                "split": "test",
                "case_id": 0,
                "time": t,
            }
            for t in iv.TIMES
        ]),
        "initial_residuals": pd.DataFrame([
            {
                "split": "test",
                "case_id": 0,
                "fraction": fraction,
            }
            for fraction in iv.SHIFT_FRACTIONS
        ]),
    }

    assert iv.evidence_keys_complete(evidence)

    evidence["levels"].loc[3, "level"] = 3

    assert not iv.evidence_keys_complete(evidence)
