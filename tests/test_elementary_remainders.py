"""Regression tests for independent elementary remainder arithmetic."""

import sys
from pathlib import Path
from decimal import Decimal, localcontext

import pytest


ROOT = Path(__file__).resolve().parents[1]

sys.path.insert(
    0,
    str(ROOT / "code" / "compartment"),
)

import elementary_remainders as er


D = Decimal


@pytest.mark.parametrize(
    "precision",
    [50, 80],
)
def test_identical_states(precision):
    result = er.evaluate_remainders(
        [1.1, 2.2],
        [1.1, 2.2],
        [1.1, 2.2],
        [1.3, 2.7],
        precision=precision,
    )

    for name in ("d1", "S", "C", "Q", "H", "L"):
        assert result[name] == 0

    for name in er.BOUND_NAMES:
        assert result[f"{name}_applicable"]
        assert result[f"{name}_error"] == 0
        assert result[f"{name}_bound"] == 0
        assert result[f"{name}_ratio"] is None
        assert result[f"{name}_strict_pass"] is True
        assert result[f"{name}_adjusted_pass"] is True


@pytest.mark.parametrize(
    "reference,first,second,weights",
    [
        (
            [1, 2],
            [1.1, 2.2],
            [1.11, 2.21],
            [1, 2],
        ),
        (
            [1, 2],
            [1.1, 2.2],
            [1.09, 2.19],
            [1, 2],
        ),
        (
            [1, 2],
            [1.1, 1.9],
            [1.09, 1.92],
            [2, 3],
        ),
        (
            [1, 2],
            [0.9, 1.8],
            [0.89, 1.81],
            [3, 7],
        ),
    ],
)
def test_signed_displacements(
    reference, first, second, weights,
):
    result = er.evaluate_with_sensitivity(
        reference, first, second, weights,
    )

    for name in er.BOUND_NAMES:
        assert result[f"{name}_applicable"]
        assert result[f"{name}_strict_pass"]
        assert result[f"{name}_adjusted_pass"]
        assert result[f"{name}_ratio"] <= 1
        assert not result[f"{name}_repeated_80"]


def test_zero_first_order_displacement():
    result = er.evaluate_remainders(
        [1.1, 2.2],
        [1.1, 2.2],
        [1.11, 2.19],
        [1, 2],
    )

    assert result["a"] == 0
    assert result["Q"] == 0
    assert result["L"] == 0
    assert result["d1"] == 0

    for name in ("S", "D"):
        assert result[f"{name}_bound"] == 0
        assert result[f"{name}_error"] == 0
        assert result[f"{name}_strict_pass"]


def test_zero_second_order_correction():
    result = er.evaluate_with_sensitivity(
        [1, 2],
        [1.1, 2.2],
        [1.1, 2.2],
        [1, 2],
    )

    assert result["b"] == 0
    assert result["C"] == 0
    assert result["H"] == 0
    assert result["L"] == 0

    for name in ("S", "C"):
        assert result[f"{name}_error"] == 0
        assert result[f"{name}_bound"] == 0
        assert result[f"{name}_ratio"] is None
        assert result[f"{name}_strict_pass"]
        assert not result[f"{name}_repeated_80"]


@pytest.mark.parametrize(
    "reference,first,second,expected",
    [
        ([2], [1], [1.1], (False, True, False)),
        ([3], [1], [1.1], (False, True, False)),
        ([1], [1], [2], (True, False, True)),
        ([1], [1], [3], (True, False, True)),
        ([2], [1], [2], (False, False, False)),
    ],
)
def test_bound_specific_applicability(
    reference, first, second, expected,
):
    result = er.evaluate_remainders(
        reference, first, second, [1],
    )

    for name, applicable in zip(
        er.BOUND_NAMES, expected,
    ):
        assert result[f"{name}_applicable"] == applicable

        if not applicable:
            for field in (
                "bound",
                "ratio",
                "excess",
                "strict_pass",
                "adjusted_pass",
            ):
                assert result[f"{name}_{field}"] is None


@pytest.mark.parametrize(
    "shift",
    ["1e-3", "1e-6", "1e-9", "1e-12"],
)
def test_small_displacements(shift):
    with localcontext() as ctx:
        ctx.prec = 80

        delta = D(shift)

        reference = [D(1)]
        first = [D(1) + delta]
        second = [D(1) + 2 * delta]

    result = er.evaluate_with_sensitivity(
        reference, first, second, [D(1)],
    )

    for name in er.BOUND_NAMES:
        assert result[f"{name}_applicable"]
        assert result[f"{name}_adjusted_pass"]
        assert result[f"{name}_bound"] > 0


def test_analytical_fisher_quantities():
    result = er.evaluate_remainders(
        [D(1)],
        [D(2)],
        [D("2.5")],
        [D(4)],
    )

    assert result["Q"] == D("0.125")
    assert result["H"] == D("0.03125")
    assert result["L"] == D("0.0625")
    assert result["a"] == D("0.5")
    assert result["b"] == D("0.25")

    assert result["S_bound"] == D("0.0625")


def test_analytical_divergence():
    with localcontext() as ctx:
        ctx.prec = 50

        expected = 2 * D(2).ln() - 1

        actual = er.weighted_divergence(
            [D(2)],
            [D(1)],
            [D(1)],
        )

        assert abs(actual - expected) <= D("1e-48")


@pytest.mark.parametrize("index", range(4))
@pytest.mark.parametrize(
    "invalid",
    [0, -1, float("nan"), float("inf"), float("-inf")],
)
def test_invalid_inputs(index, invalid):
    inputs = [[1], [1.1], [1.2], [1]]

    inputs[index] = [invalid]

    with pytest.raises(ValueError):
        er.evaluate_remainders(*inputs)


def test_inconsistent_dimensions():
    with pytest.raises(ValueError):
        er.evaluate_remainders(
            [1, 2], [1], [1], [1],
        )


def test_empty_vectors():
    with pytest.raises(ValueError):
        er.evaluate_remainders([], [], [], [])


def test_insufficient_precision():
    with pytest.raises(ValueError):
        er.evaluate_remainders(
            [1], [1], [1], [1],
            precision=49,
        )


def test_exact_float_conversion():
    assert er.decimal_input(0.1) == D.from_float(0.1)


def test_decimal_input_preserved():
    value = D("0.123456789012345678901234567890123456")

    assert er.decimal_input(value) == value


def test_strict_and_adjusted_pass():
    with localcontext() as ctx:
        ctx.prec = 50

        result = er.bound_decision(
            D("1e-10"),
            D("1e-10"),
        )

    assert result["strict_pass"] is True
    assert result["adjusted_pass"] is True
    assert result["ratio"] == 1
    assert result["excess"] == 0


def test_adjusted_only_pass():
    with localcontext() as ctx:
        ctx.prec = 50

        result = er.bound_decision(
            D("1e-45"),
            D(0),
        )

    assert result["strict_pass"] is False
    assert result["adjusted_pass"] is True
    assert result["ratio"] is None


def test_adjusted_failure():
    with localcontext() as ctx:
        ctx.prec = 50

        result = er.bound_decision(
            D("1e-30"),
            D(0),
        )

    assert result["strict_pass"] is False
    assert result["adjusted_pass"] is False


def test_nonapplicable_decision():
    result = er.bound_decision(
        D("0.1"), None,
    )

    assert result["applicable"] is False
    assert result["strict_pass"] is None
    assert result["adjusted_pass"] is None


def test_negative_bound_rejected():
    with pytest.raises(ValueError):
        er.bound_decision(D(1), D(-1))


def test_higher_precision_diagnostic(monkeypatch):
    original = er.evaluate_remainders
    precisions = []

    def wrapped(*args, **kwargs):
        precision = kwargs.get("precision", 50)

        precisions.append(precision)

        result = original(*args, **kwargs)

        if precision == 50:
            result["C_strict_pass"] = False

        return result

    monkeypatch.setattr(
        er,
        "evaluate_remainders",
        wrapped,
    )

    result = er.evaluate_with_sensitivity(
        [1], [1.1], [1.11], [1],
    )

    assert precisions == [50, 80]

    assert result["C_strict_pass"] is False
    assert result["C_repeated_80"] is True
    assert result["C_strict_pass_80"] is True
    assert result["C_strict_changed_80"] is True

    assert result["S_repeated_80"] is False
    assert result["D_repeated_80"] is False
