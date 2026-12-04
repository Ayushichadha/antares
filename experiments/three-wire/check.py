"""Exact certificates for the three-wire tensor and the pre-2026 comparison."""

from fractions import Fraction as Q
from functools import cache
from collections import Counter
from itertools import combinations, permutations, product
from math import factorial


@cache
def unit_log_interval(v):
    """Use 12 terms of 2 atanh((v-1)/(v+1)) for 1 <= v <= 2."""
    assert 1 <= v <= 2
    t = (v - 1) / (v + 1)
    lower = 2 * sum(t ** (2 * k + 1) / (2 * k + 1) for k in range(12))
    return lower, lower + 2 * t**25 / (25 * (1 - t * t))


@cache
def log_interval(v):
    power = 0
    while v < 1:
        v *= 2
        power -= 1
    while v > 2:
        v /= 2
        power += 1
    low, high = unit_log_interval(v)
    l2, h2 = unit_log_interval(Q(2))
    return low + min(power * l2, power * h2), high + max(power * l2, power * h2)


@cache
def entropy_upper(lo, hi):
    # Tangent to -p log p at a dyadic midpoint. Even at lo=0 this is finite.
    m = (lo + hi) / 2
    if not m:
        return Q(0)
    log_m, _ = log_interval(m)
    return m + max(lo * (-1 - log_m), hi * (-1 - log_m))


def exponent(values):
    x, y, z = sorted(values, reverse=True)
    if not z:
        return x + y
    return x + y + max(Q(0), (x + y) * z - x * y) ** 2 / (4 * x * y * z)


def binary_certificate():
    counts = Counter()
    threshold = log_interval(Q(3))[0] + Q(3, 4) * log_interval(Q(2))[0]
    stack = [(Q(0), Q(0), Q(1), 0)]
    depth = 0
    while stack:
        x, y, step, level = stack.pop()
        depth = max(depth, level)
        X, Y = x + step, y + step
        z, Z = max(Q(0), 1 - X - Y), min(Q(1), 1 - x - y)
        if x + y > 1 or X < y or Y < z:
            counts["outside"] += 1
            continue
        if min(x, y, z) >= Q(28, 100) and max(X, Y, Z) <= Q(39, 100):
            counts["balanced"] += 1
            continue
        # Restrict to x>=y>=z. Here the flat branch is z <= xy/(x+y).
        if Z * (x + y) <= x * y and x + y > 0:
            counts["flat"] += 1
            continue
        upper = sum(entropy_upper(a, b) for a, b in ((x, X), (y, Y), (z, Z)))
        upper += exponent((X, Y, Z)) * log_interval(Q(2))[1]
        if upper < threshold:
            counts["strict"] += 1
            continue
        assert level < 20
        h = step / 2
        stack.extend(
            (x + i * h, y + j * h, h, level + 1) for i in range(2) for j in range(2)
        )
    return dict(leaf_cells=dict(counts), maximum_level=depth)


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def vertices(constraints):
    found = set()
    for subset in combinations(constraints, 3):
        rows, rhs = zip(*subset)
        divisor = determinant(rows)
        if divisor:
            cols = list(zip(*rows))
            p = tuple(
                Q(determinant(cols[:i] + [rhs] + cols[i + 1 :]), divisor)
                for i in range(3)
            )
            if all(sum(x * y for x, y in zip(a, p)) <= b for a, b in constraints):
                found.add(p)
    return found


def exp_upper(t):
    # Taylor remainder bounded by a geometric tail, t <= log(3) + tiny slack.
    assert 0 <= t < 2
    return sum(t**i / factorial(i) for i in range(17)) + t**17 / factorial(17) / (
        1 - t / 18
    )


def check_polytope(base, shape_bounds, vertex_count, runner_up_bound):
    ordering = [((1, 0, 0), 1), ((0, 0, -1), 0), ((-1, 1, 0), 0), ((0, -1, 1), 0)]
    points = vertices(ordering + shape_bounds)
    assert len(points) == vertex_count and (1, 1, 0) in points
    upper_log = log_interval(Q(base))[1]
    for point in points - {(1, 1, 0)}:
        assert sum(exp_upper(x * upper_log) for x in point) < runner_up_bound
    print(f"Base {base}: verified {vertex_count} vertices, maximum {2 * base + 1}.")


def check_strassen():
    """Expand the seven scalar products over the integers in row-major order."""
    scheme = [
        ((1, 0, 0, 1), (1, 0, 0, 1), (1, 0, 0, 1)),
        ((0, 0, 1, 1), (1, 0, 0, 0), (0, 0, 1, -1)),
        ((1, 0, 0, 0), (0, 1, 0, -1), (0, 1, 0, 1)),
        ((0, 0, 0, 1), (-1, 0, 1, 0), (1, 0, 1, 0)),
        ((1, 1, 0, 0), (0, 0, 0, 1), (-1, 1, 0, 0)),
        ((-1, 0, 1, 0), (1, 1, 0, 0), (0, 0, 0, 1)),
        ((0, 1, 0, -1), (0, 0, 1, 1), (1, 0, 0, 0)),
    ]
    for x, y, z in product(range(4), repeat=3):
        i, j = divmod(x, 2)
        inner, k = divmod(y, 2)
        expected = int(j == inner and z == 2 * i + k)
        assert (
            sum(left[x] * right[y] * output[z] for left, right, output in scheme)
            == expected
        )


def check_binary_powers():
    check_strassen()
    wires = ("AB", "BC", "CA")
    for exponent, expected_rank in [(1, 6), (2, 36), (3, 210)]:
        scalar_products = 0
        square_products = 0
        for word in product(wires, repeat=exponent):
            # A common endpoint stores every label in this block. Its flattening
            # attains the basis-expansion count and the block can be peeled.
            if set.intersection(*(set(edge) for edge in word)):
                scalar_products += 2**exponent
            else:
                assert len(word) == len(set(word)) == 3
                square_products += 1
        assert square_products in (0, 6)
        scalar_products += 7 * square_products
        assert scalar_products == expected_rank
        print(f"Binary tensor power {exponent}: {scalar_products} scalar products.")


def check_fourth_power():
    # Counts use the three wire labels. A doubled label fixes the orientation.
    orientations = Counter()
    easy_words = 0
    for word in product(range(3), repeat=4):
        if len(set(word)) < 3:
            easy_words += 1
        else:
            repeated = next(edge for edge in word if word.count(edge) == 2)
            orientations[repeated] += 1
    assert easy_words == 45 and all(orientations[edge] == 12 for edge in range(3))
    # The two short-edge halves share b and have independent a,c coordinates.
    halves = [
        {((i, j), (j, k), (k, i)) for j, k in product(range(2), range(4))}
        for i in range(2)
    ]
    for half in halves:
        assert (
            len(half)
            == len({b for a, b, c in half})
            == len({(a, c) for a, b, c in half})
            == 8
        )
    for axis in (0, 2):
        assert {p[axis] for p in halves[0]}.isdisjoint({p[axis] for p in halves[1]})
    assert len({c for a, b, c in halves[1]}) == 4
    assert {b for a, b, c in halves[0]} == {b for a, b, c in halves[1]}
    retained = max(orientations.values())
    removed = sum(orientations.values()) - retained
    assert easy_words * 16 + removed * 12 + (7 * (4 * retained)) // 2 == 1176
    assert easy_words * 16 + 35 * 12 + 14 == 1154
    assert easy_words * 16 + 14 * sum(orientations.values()) == 1224
    print("Fourth-power reduction verified: 45 peeled blocks and 36 rectangles.")


if __name__ == "__main__":
    for shape, expected in [
        ((1, 1, 1), Q(9, 4)),
        ((28, 21, 12), Q(49)),
        ((3, 2, 2), Q(16, 3)),
        ((4, 2, 0), Q(6)),
    ]:
        assert all(exponent(tuple(map(Q, p))) == expected for p in permutations(shape))
    check_binary_powers()
    check_fourth_power()
    result = binary_certificate()
    assert sum(result["leaf_cells"].values()) == 862
    print("Binary entropy bound:", result)
    check_polytope(3, [((1, 1, 1), Q(9, 4)), ((28, 21, 12), 49)], 7, Q("6.979"))
    historical_bounds = [
        ((1, 1, Q(".32")), 2),
        ((1, 1, Q(".5")), Q("2.042994")),
        ((1, 1, Q(".7")), Q("2.153048")),
        ((2, 1, 1), Q("3.250385")),
        ((Q("1.2"), 1, 1), Q("2.535063")),
    ]
    check_polytope(4, historical_bounds, 13, Q("8.997"))
