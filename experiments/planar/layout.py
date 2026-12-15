"""Rational certificates for limiting layout and total mixture rates at p=1/4."""

from fractions import Fraction as F
from functools import cache
from math import log, tanh

from noise import BASE, deficit_bounds, value_and_slope

HALF = F(1, 2)
Q = F(3, 8)
OUTPUT_DEFICIT = 2 * deficit_bounds(F(1, 4))[1]
SCALE = 10**10
# Each row gives a cap in thousandths of a bit, the proposed orientation
# displacement, the first mixture weight, and three dual multipliers.
ROWS = [
    (1, 227934202, 9967487419, 2760230441, 11594804371, 11762752841),
    (5, 509046604, 9813873849, 3633618736, 10941714684, 11858346575),
    (10, 718783266, 9591536718, 4283812711, 10421133533, 12007504753),
    (25, 1131152168, 8811154907, 5570380402, 9239614581, 12571526108),
    (50, 1586877827, 7369702277, 7028404102, 7401850885, 13920092586),
]
UNCONSTRAINED = (1630342965, 7204104635, 7170731847, 7170731847, 14116900355)


def layout_info(delta, q=Q):
    assert 0 <= delta < q
    low, high = deficit_bounds((delta / q) ** 2)
    return q * low, q * high


def feasible_rate(delta, weight):
    """Two-state direct-pair construction, averaged over orientations and flips."""
    u = F(1, 4) / (HALF - delta)
    v = (HALF - delta) / weight
    a = (HALF + delta - weight * u) / (1 - weight)
    states = ((weight, u, v), (1 - weight, a, F(0)))
    assert all(0 <= w < 1 for row in states for w in row)
    assert sum(w * x for w, x, _ in states) == HALF + delta
    assert sum(w * y for w, _, y in states) == HALF - delta
    assert sum(w * x * y for w, x, y in states) == F(1, 4)
    cost = sum(
        w * (deficit_bounds(x * x)[1] + 2 * deficit_bounds(y)[1]) for w, x, y in states
    )
    return cost - 2 * deficit_bounds(F(1, 4))[0]


def dual(left, right, joint):
    """Lower bound R >= intercept - (right-left)*delta + gap*non_direct_mass."""
    midpoint = (left + right) / 2
    assert min(left, right, joint) >= 0 and joint < BASE
    # H + L*(u+v) + K*w - 4 on either non-direct topology.
    other = max(F(0), 2 * midpoint - BASE)

    @cache
    def direct_max(v):
        z = left + joint * v
        # Floating point only proposes tangent locations.
        x = F(round(10**9 * tanh(float(z) * log(2))), 10**9)
        value, slope = value_and_slope(x * x)
        return z * x - value + (z - 2 * x * slope) ** 2 / (2 * BASE)

    # A lower benchmark for the direct maximum at zero singleton correlation.
    x = F(round(10**9 * tanh(float(left) * log(2))), 10**9)
    benchmark = left * x - deficit_bounds(x * x)[1]
    assert benchmark > other
    step = F(1, 10**10)
    todo = [(F(0), F(1))]
    maximum = other
    visited = 0
    while todo:
        a, b = todo.pop()
        center = (a + b) / 2
        value, slope = value_and_slope(center)
        visited += 1
        upper = max(
            direct_max(v) + right * v - 2 * (value + slope * (v - center))
            for v in (a, b)
        )
        if upper <= benchmark + step or b - a <= F(1, 2**19):
            maximum = max(maximum, upper)
        else:
            todo.extend([(a, center), (center, b)])
    return midpoint + joint / 4 - OUTPUT_DEFICIT - maximum, maximum - other, visited


def cap_row(row):
    cap = F(row[0], 1000)
    delta, weight, left, right, joint = [F(x, SCALE) for x in row[1:]]
    d1, d2 = delta - F(1, SCALE), delta + F(1, SCALE)
    assert layout_info(d1)[1] < cap < layout_info(d2)[0]
    intercept, _, count = dual(left, right, joint)
    assert right > left
    lower = intercept - (right - left) * d2
    upper = feasible_rate(d1, weight)
    print(
        "layout cap",
        float(cap),
        "total rate",
        float(lower),
        float(upper),
        "intervals",
        count,
    )
    assert 0 < upper - lower < F(1, 10**8)
    reported = {1: 587994334, 5: 565296973, 10: 551190427, 25: 530871082, 50: 521315294}
    center = F(reported[row[0]], 10**9)
    assert center - F(1, 10**8) < lower <= upper < center + F(1, 10**8)


def saturation():
    d, weight, left, right, joint = [F(x, SCALE) for x in UNCONSTRAINED]
    upper = feasible_rate(d, weight)
    lower, gap, count = dual(left, right, joint)
    assert left == right and gap > 0
    print("unconstrained rate", float(lower), float(upper), "intervals", count)
    assert 0 < upper - lower < F(1, 10**8)
    assert F(52123359855, 10**11) < lower < upper < F(52123359861, 10**11)
    t = (upper - lower) / gap
    print("upper bound on non-direct mass", float(t))
    orient = []
    for row in [
        (7170262524, 7171515604, 14116225507),
        (7171247369, 7169870766, 14117641839),
    ]:
        a, b, k = [F(x, SCALE) for x in row]
        intercept, _, count = dual(a, b, k)
        orient.append((intercept - upper) / (b - a))
    dl = F((orient[0] * SCALE) // 1, SCALE)
    du = F(-((-orient[1] * SCALE) // 1), SCALE)
    assert F(1630266258, SCALE) <= dl < du <= F(1630426813, SCALE) < Q - t
    layout_lo = layout_info(dl)[0]
    # h_2(t) <= t*(log_2(1/t)+1/ln(2)). Use the fixed upper T.
    T = F(1, 2**25)
    assert t < T
    layout_hi = layout_info(du, Q - T)[1] + 28 * T
    print("oriented delta", float(dl), float(du))
    print("layout budget at saturation", float(layout_lo), float(layout_hi))
    assert F(5287078, 10**8) < layout_lo < layout_hi < F(5288242, 10**8)


if __name__ == "__main__":
    saturation()
    for row in ROWS:
        cap_row(row)
