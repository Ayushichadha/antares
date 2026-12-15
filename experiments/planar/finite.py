"""Exact finite TV tests for fixed and variable planar layouts."""

from fractions import Fraction
from itertools import product
from math import comb, prod


def small_errors():
    """Evaluate all 256 full outcomes without symmetrizing or projecting."""

    def mass(bits, layout, correlation):
        return prod(1 + correlation * bits[i] * bits[j] for i, j in layout) / 256

    ac = ((0, 2), (4, 6))
    bd = ((1, 3), (5, 7))
    variable = fixed = Fraction(0)
    for bits in product((-1, 1), repeat=8):
        target = mass(bits, ac + bd, Fraction(1, 2))
        model = sum(mass(bits, t, Fraction(11, 16)) for t in [ac, bd]) / 2
        variable += abs(target - model)
        # Keep AC in both blocks. For B1=+1, draw B2,D2 independently.
        # Otherwise split on B2 and generate each D conditionally.
        edges = ac + (bd[:1] if bits[1] == 1 else bd)
        fixed += abs(target - mass(bits, edges, Fraction(1, 2)))
    return variable / 2, fixed / 2


def directions():
    """Integer directions on the boundary of five nested squares."""
    for size in (1, 2, 4, 8, 16):
        for j in range(-size, size):
            if size > 1 and j % 2 == 0:
                continue
            yield from [(size, j), (-size, -j), (j, -size), (-j, size)]


def probes(opposite):
    indices = (0, 3, 1, 2) if opposite else (0, 1, 2, 3)
    matrix = [
        [9 if i == j else 1 if i ^ j == 3 else 3 for j in indices] for i in range(4)
    ]
    for dx, dy in directions():
        x, y = dx * 512, dy * 512
        weights = [(a * x + b * y, c, d) for a, b, c, d in matrix]
        yield dx, dy, weights, max(7 * x, 7 * y, -13 * x, -13 * y)


def certify(center, radius, tests):
    """Lower bound the rowwise linear tests uniformly on this box."""
    a, b, c, d = center
    best = [0] * 4
    for dx, dy, rows, base in tests:
        z, w = a * dx + b * dy, c * dx + d * dy
        spread = radius * (abs(dx) + abs(dy))
        lo_z, hi_z = z - spread, z + spread
        lo_w, hi_w = w - spread, w + spread
        corners = [
            (z, w, max(base, 7 * z, -13 * z, 7 * w, -13 * w))
            for z, w in product((lo_z, hi_z), (lo_w, hi_w))
        ]
        for i, (fixed, u, v) in enumerate(rows):
            if fixed + u * lo_z + v * lo_w <= 0:
                continue
            low = min(
                100000 * (fixed + u * z + v * w) // denominator
                for z, w, denominator in corners
            )
            best[i] = max(best[i], low)
        if 91 * sum(best) >= 19712000:
            return True
    return False


def verify_chart(opposite):
    stack = [((0, 0, 0, 0), 512)]
    boxes = 0
    tests = list(probes(opposite))
    while stack:
        point, radius = stack.pop()
        boxes += 1
        if certify(point, radius, tests):
            continue
        assert radius > 1, f"Uncertified box at {point}"
        half = radius // 2
        for child in product(*[(x - half, x + half) for x in point]):
            stack.append((child, half))
    return boxes


def fixed_lower(n, d, rank):
    """Walsh majority test at correlation 1/d for a fixed matching."""
    k = (n - 1) // 2
    a, b = d + 1, d - 1
    term = b**n
    total = term
    for j in range(k):
        term, rem = divmod(term * (n - j) * a, (j + 1) * b)
        assert rem == 0
        total += term
    v = Fraction(total, (2 * d) ** n)
    z = Fraction(comb(n - 1, k), 2**n)
    u = Fraction(1, 2) if n % 2 else Fraction(1, 2) - z
    assert 1 - u - z > 0
    cap = (1 - v) / (1 - u - z)
    return u - v - (rank * cap - 1) * z


def switched_error(n, d):
    """Exact TV for two complementary layouts at correlation 1/d."""
    a, b = d * d - 1, 2 * (d * d + 1)
    # Generate coefficients of (a+b x+a x^2)^n via its derivative.
    prev, cur = 0, a**n
    scale = d ** (2 * n)
    base = (d * d + 1) ** n
    top = bottom = 1
    deficit = 0
    for i in range(2 * n + 1):
        if i >= n:
            # At k=i-n, top/bottom=((d+1)/(d-1))^k.
            difference = 2 * top * bottom * base - scale * (top * top + bottom * bottom)
            if difference <= 0:
                break  # the likelihood ratio increases with k
            value, rem = divmod(cur, top * bottom)
            assert rem == 0
            deficit += value * difference * (1 if i == n else 2)
            top *= d + 1
            bottom *= d - 1
        nxt, rem = divmod(b * (n - i) * cur + a * (2 * n - i + 1) * prev, a * (i + 1))
        assert rem == 0 and nxt >= 0
        prev, cur = cur, nxt
    return Fraction(deficit, 2 * base * (4 * d * d) ** n)


def direct_sum(n, d):
    """Independent check by counting agreements on each of the two link types."""
    rho = Fraction(1, d)
    tau = 2 * rho / (1 + rho * rho)

    def weight(k, r):
        return (1 + r) ** k * (1 - r) ** (n - k)

    return sum(
        comb(n, i)
        * comb(n, j)
        * abs(weight(i, rho) * weight(j, rho) - (weight(i, tau) + weight(j, tau)) / 2)
        for i, j in product(range(n + 1), repeat=2)
    ) / (2 * 4**n)


if __name__ == "__main__":
    tv, three = small_errors()
    assert three == Fraction(1, 8) < tv == Fraction(603, 4096)
    assert tv < Fraction(3, 20) < Fraction(77, 500)
    print("Two switched terms", tv, "three fixed terms", three)
    for opposite in (False, True):
        boxes = verify_chart(opposite)
        print("Opposite pivots" if opposite else "Adjacent pivots", boxes)
    print("Two fixed terms have TV at least 77/500.")
    for n, d in product(range(1, 10), [2, 3, 5, 8]):
        assert switched_error(n, d) == direct_sum(n, d)
    for n, d, r, bound in [(1024, 128, 5, 346), (4096, 256, 9, 368)]:
        upper, lower = switched_error(n, d), fixed_lower(n, d, r)
        assert (
            upper
            < Fraction(297, 10000)
            < Fraction(3, 100)
            < Fraction(bound, 10000)
            < lower
        )
        print(
            n,
            "squares, two switched terms",
            float(upper),
            "lower bound for",
            r,
            "fixed terms",
            float(lower),
        )
