"""Check finite matching constructions, binary lower bounds, and the uniform Euclidean bound."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product


def verify_construction(d, k):
    s = min(d, k)
    tensor = Counter()
    # One projected V branch with its two wire labels.
    for i, j in product(range(s), repeat=2):
        tensor[i, j, j, i] += 1
    terms = 0
    for i, j in combinations(range(s), 2):
        # Independent alternating vectors at AB and at CD.
        for a, b, sign_ab in ((i, j, 1), (j, i, -1)):
            for c, e, sign_cd in ((i, j, 1), (j, i, -1)):
                tensor[a, b, c, e] += sign_ab * sign_cd
        terms += 1
    for i, j in product(range(d), repeat=2):
        if max(i, j) >= s:
            tensor[i, j, i, j] += 1
            terms += 1
    assert terms == d * d - s * (s + 1) // 2
    target = Counter({(i, j, i, j): 1 for i, j in product(range(d), repeat=2)})
    assert tensor == target  # Counter equality treats missing entries as zero.
    return terms


def binary_rank(columns):
    pivots = {}
    for col in columns:
        while col:
            pivot = col.bit_length()
            if pivot not in pivots:
                pivots[pivot] = col
                break
            col ^= pivots[pivot]
    return len(pivots)


def verify_binary_minima(d):
    vectors = range(1 << d)
    matrices = [(cols, binary_rank(cols)) for cols in product(vectors, repeat=d)]
    pair_vectors = {
        (x, y): sum(
            1 << (i * d + j)
            for i, j in product(range(d), repeat=2)
            if (x >> i) & (y >> j) & 1
        )
        for x, y in product(vectors, repeat=2)
    }
    minimum = [d * d for _ in range(d + 1)]
    for b, rb in matrices:
        for c, rc in matrices:
            cols = (
                (1 << (i * d + j)) ^ pair_vectors[b[j], c[i]]
                for i, j in product(range(d), repeat=2)
            )
            k = max(rb, rc)
            minimum[k] = min(minimum[k], binary_rank(cols))
    for k in range(d + 1):
        assert min(minimum[: k + 1]) == d * d - k * (k + 1) // 2
    return len(matrices) ** 2, minimum


@cache
def lower_power_two(a):
    """A rational lower bound on 2**a by exact integer comparisons."""
    scale = 2**16
    p, q = a.as_integer_ratio()
    limit = 2**p * scale**q
    lo, hi = scale, 4 * scale + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**q <= limit:
            lo = mid
        else:
            hi = mid
    return F(lo, scale)


def certify_box(a0, a1, b0, b1):
    # Upper bound on c. All six distances were divided by mean width.
    c_max = min(2, a1 + b1, 4 - a0 - b0, 1 + (a1 * a1 + b1 * b1) / 4)
    if c_max <= b0:
        return True
    # For u=2-c and v=2-b, this rounds u/v downward to p/256.
    p = (256 * (2 - c_max)) // (2 - b0)
    if p == 0:
        return 9 <= 2 * lower_power_two(a0)
    q = 256 - p
    # max_{0<=t<=1}(t**(p/256) - t) = (q/256)*(p/256)**(p/q).
    return (9 * F(q, 256)) ** q * F(p, 256) ** p <= (2 * lower_power_two(a0)) ** q


def prove(a0, a1, b0, b1, depth=0):
    if certify_box(a0, a1, b0, b1):
        return 1, depth
    if depth == 24:
        raise AssertionError((a0, a1, b0, b1))
    if a1 - a0 >= b1 - b0:
        mid = (a0 + a1) / 2
        parts = ((a0, mid, b0, b1), (mid, a1, b0, b1))
    else:
        mid = (b0 + b1) / 2
        parts = ((a0, a1, b0, mid), (a0, a1, mid, b1))
    visits = [prove(*part, depth + 1) for part in parts]
    return sum(n for n, _ in visits), max(level for _, level in visits)


if __name__ == "__main__":
    for width in range(1, 13):
        for vertical_width in range(width + 3):
            verify_construction(width, vertical_width)
    print("Integer constructions verified through width 12.")
    for width in (2, 3):
        pairs, minima = verify_binary_minima(width)
        print(
            f"Width {width}, {pairs} binary matrix pairs, minimum residual ranks {minima}."
        )
    leaves, depth = prove(F(0), F(15, 8), F(0), F(15, 8))
    print(
        f"Uniform price bound verified on {leaves} closed boxes, maximum depth {depth}."
    )
