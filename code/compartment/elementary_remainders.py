"""Independent high-precision elementary remainder evaluation."""

from decimal import Decimal, localcontext
import math


ZERO = Decimal(0)
ONE = Decimal(1)
TWO = Decimal(2)
THREE = Decimal(3)
SIX = Decimal(6)

PRIMARY_PRECISION = 50
DIAGNOSTIC_PRECISION = 80

ABS_TOL = Decimal("1e-40")
REL_TOL = Decimal("1e-35")

BOUND_NAMES = ("S", "C", "D")


def decimal_input(value):
    """Convert a represented input without intermediate rounding."""
    if isinstance(value, Decimal):
        result = value
    else:
        value = float(value)

        if not math.isfinite(value):
            raise ValueError("Nonfinite numerical input")

        result = Decimal.from_float(value)

    if not result.is_finite():
        raise ValueError("Nonfinite Decimal input")

    return result


def positive_vector(values, name):
    result = tuple(decimal_input(v) for v in values)

    if not result:
        raise ValueError(f"{name}: empty vector")

    if any(v <= ZERO for v in result):
        raise ValueError(f"{name}: nonpositive component")

    return result


def weighted_divergence(y, x, omega):
    """Evaluate divergence inside the caller's Decimal context."""
    if not (len(y) == len(x) == len(omega)):
        raise ValueError("Inconsistent vector dimensions")

    return sum(
        (
            ZERO
            if yi == xi
            else (
                yi * (yi / xi).ln() - yi + xi
            ) / wi
        )
        for yi, xi, wi in zip(y, x, omega)
    )


def bound_decision(remainder, bound):
    """Evaluate strict and arithmetic-adjusted comparisons."""
    error = abs(remainder)

    if bound is None:
        return {
            "applicable": False,
            "error": error,
            "bound": None,
            "excess": None,
            "tolerance": None,
            "ratio": None,
            "strict_pass": None,
            "adjusted_pass": None,
        }

    if not bound.is_finite() or bound < ZERO:
        raise ValueError("Invalid elementary bound")

    tolerance = ABS_TOL + REL_TOL * abs(bound)
    excess = error - bound

    return {
        "applicable": True,
        "error": error,
        "bound": bound,
        "excess": excess,
        "tolerance": tolerance,
        "ratio": error / bound if bound > ZERO else None,
        "strict_pass": error <= bound,
        "adjusted_pass": error <= bound + tolerance,
    }


def evaluate_remainders(
    reference,
    first_order,
    second_order,
    weights,
    precision=PRIMARY_PRECISION,
):
    """Reconstruct all elementary quantities from represented states."""
    X = positive_vector(reference, "reference")
    p = positive_vector(first_order, "first_order")
    z = positive_vector(second_order, "second_order")
    omega = positive_vector(weights, "weights")

    if not (len(X) == len(p) == len(z) == len(omega)):
        raise ValueError("Inconsistent component dimensions")

    if precision < PRIMARY_PRECISION:
        raise ValueError("Insufficient arithmetic precision")

    with localcontext() as context:
        context.prec = precision

        q = tuple(pi - xi for pi, xi in zip(p, X))
        h = tuple(zi - pi for zi, pi in zip(z, p))

        a = max(
            abs(qi) / pi
            for qi, pi in zip(q, p)
        )

        b = max(
            abs(hi) / pi
            for hi, pi in zip(h, p)
        )

        d1 = weighted_divergence(p, X, omega)
        C = weighted_divergence(z, p, omega)

        S = sum(
            hi * (pi / xi).ln() / wi
            for hi, pi, xi, wi in zip(h, p, X, omega)
        )

        Q = sum(
            qi**2 / (wi * pi)
            for qi, wi, pi in zip(q, omega, p)
        )

        H = sum(
            hi**2 / (wi * pi)
            for hi, wi, pi in zip(h, omega, p)
        )

        L = sum(
            qi * hi / (wi * pi)
            for qi, hi, wi, pi in zip(q, h, omega, p)
        )

        R_S = S - L
        R_C = C - H / TWO
        R_D = d1 - Q / TWO

        B_S = None
        B_C = None
        B_D = None

        if a < ONE:
            B_S = sum(
                abs(hi) * qi**2 / (wi * pi**2)
                for hi, qi, wi, pi
                in zip(h, q, omega, p)
            ) / (TWO * (ONE - a)**2)

            B_D = sum(
                abs(qi)**3 / (wi * pi**2)
                for qi, wi, pi
                in zip(q, omega, p)
            ) / (THREE * (ONE - a)**3)

        if b < ONE:
            B_C = sum(
                abs(hi)**3 / (wi * pi**2)
                for hi, wi, pi
                in zip(h, omega, p)
            ) / (SIX * (ONE - b)**2)

        result = {
            "precision": precision,
            "a": a,
            "b": b,
            "d1": d1,
            "S": S,
            "C": C,
            "Q": Q,
            "H": H,
            "L": L,
            "R_S": R_S,
            "R_C": R_C,
            "R_D": R_D,
        }

        for name, remainder, bound in (
            ("S", R_S, B_S),
            ("C", R_C, B_C),
            ("D", R_D, B_D),
        ):
            decision = bound_decision(remainder, bound)

            for key, value in decision.items():
                result[f"{name}_{key}"] = value

        return result


def evaluate_with_sensitivity(
    reference,
    first_order,
    second_order,
    weights,
):
    """Repeat strict violations at the fixed higher precision."""
    inputs = (
        tuple(reference),
        tuple(first_order),
        tuple(second_order),
        tuple(weights),
    )

    result = evaluate_remainders(*inputs)

    strict_violations = [
        name for name in BOUND_NAMES
        if result[f"{name}_strict_pass"] is False
    ]

    diagnostic = (
        evaluate_remainders(
            *inputs,
            precision=DIAGNOSTIC_PRECISION,
        )
        if strict_violations
        else None
    )

    for name in BOUND_NAMES:
        repeated = name in strict_violations

        result[f"{name}_repeated_80"] = repeated

        for field in (
            "applicable",
            "error",
            "bound",
            "excess",
            "ratio",
            "strict_pass",
            "adjusted_pass",
        ):
            result[f"{name}_{field}_80"] = (
                diagnostic[f"{name}_{field}"]
                if repeated else None
            )

        result[f"{name}_strict_changed_80"] = (
            diagnostic[f"{name}_strict_pass"]
            != result[f"{name}_strict_pass"]
            if repeated else None
        )

    return result
