"""Rational certificates for two noisy crossed bit pairs. Run with Python 3.10+."""

from fractions import Fraction as F
from math import log, tanh

# h((1 + x) / 2) = 1 - D(x**2). Bounds on 1/ln(2) use atanh(1/3).
TERMS = 40
LN_LOW = 2 * sum(F(1, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(20))
LN_HIGH = LN_LOW + F(2, 41 * 3**41) * F(9, 8)
BASE = F(1442695040888, 10**12)
assert BASE < 1 / LN_HIGH < 1 / LN_LOW < BASE + F(1, 10**12)


def deficit_bounds(t):
    """Enclose the entropy deficit for squared bias t using a geometric tail."""
    assert 0 <= t < 1
    poly = sum(t**j / (2 * j * (2 * j - 1)) for j in range(1, TERMS + 1))
    tail = t ** (TERMS + 1) / ((2 * TERMS + 1) * (2 * TERMS + 2) * (1 - t))
    return BASE * poly, (poly + tail) / LN_LOW


def primal():
    # Each state is (mixture weight, direct correlation, other correlation).
    u, v = F(371, 500), F(117, 250)
    weight = 1 / (4 * u * v)
    a = (1 - weight * (u + v)) / (1 - weight)
    states = [(weight, u, v), (1 - weight, a, F(0))]
    assert all(0 <= x <= 1 for state in states for x in state)
    assert sum(w for w, _, _ in states) == 1
    assert sum(w * (x + y) for w, x, y in states) == 1
    assert sum(w * x * y for w, x, y in states) == F(1, 4)
    # Enumerate all sign outcomes after averaging the flips and the two orientations.
    for bits in range(16):
        ac = (-1) ** (((bits >> 0) ^ (bits >> 2)) & 1)
        bd = (-1) ** (((bits >> 1) ^ (bits >> 3)) & 1)
        mass = sum(
            w * ((1 + x * ac) * (1 + y * bd) + (1 + y * ac) * (1 + x * bd)) / 32
            for w, x, y in states
        )
        assert mass == F((2 + ac) * (2 + bd), 64)
    upper = sum(
        w * (deficit_bounds(x * x)[1] + 2 * deficit_bounds(y)[1]) for w, x, y in states
    )
    return upper - 2 * deficit_bounds(F(1, 4))[0]


def value_and_slope(t):
    """Polynomial lower bound to D and its derivative by simultaneous Horner evaluation."""
    value = slope = F(0)
    for j in range(TERMS, 0, -1):
        value += F(1, 2 * j * (2 * j - 1))
        slope = slope * t + value
        value *= t
    return BASE * value, BASE * slope


def direct_endpoint(v, linear, joint):
    # The float only proposes a tangent point. Every rational choice is valid.
    z = linear + joint * v
    x = F(round(100000 * tanh(float(z) * log(2))), 100000)
    value, slope = value_and_slope(x * x)
    # D_N(u**2) has second derivative at least BASE on the real line.
    return z * x - value + (z - 2 * x * slope) ** 2 / (2 * BASE)


def dual(grid=1024):
    linear, joint = F(717073, 10**6), F(141169, 10**5)
    assert 2 * linear < BASE and joint < BASE
    maximum = F(0)  # Covers both no-direct-link topologies.
    left_value = direct_endpoint(F(0), linear, joint)
    for i in range(grid):
        left, right = F(i, grid), F(i + 1, grid)
        middle = (left + right) / 2
        value, slope = value_and_slope(middle)
        right_value = direct_endpoint(right, linear, joint)
        # After the tangent bound, fixing u gives an affine function in v.
        for v, optimized in [(left, left_value), (right, right_value)]:
            candidate = optimized + linear * v - 2 * (value + slope * (v - middle))
            maximum = max(maximum, candidate)
        left_value = right_value
    return linear + joint / 4 - maximum - 2 * deficit_bounds(F(1, 4))[1]


if __name__ == "__main__":
    lower, upper = dual(), primal()
    assert F(521233, 10**6) < lower <= upper < F(521234, 10**6)
    fixed = deficit_bounds(F(1, 2))
    original = deficit_bounds(F(1, 4))
    fixed_lower, fixed_upper = 2 * fixed[0] - original[1], 2 * fixed[1] - original[0]
    assert F(609526, 10**6) < fixed_lower <= fixed_upper < F(609527, 10**6)
    print("Variable wiring bounds", float(lower), float(upper))
    print("Fixed wiring bounds", float(fixed_lower), float(fixed_upper))
    print(
        "Certified gap in rate exceeds",
        float(F(876, 10000)),
        "bits per four-port block",
    )
    assert fixed_lower - upper > F(876, 10000)
