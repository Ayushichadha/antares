"""Check finite matching constructions, binary lower bounds, and the uniform Euclidean bound."""

import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, isqrt
from pathlib import Path


def verify_construction(d, k):
    s = min(d, k)
    tensor = Counter()
    # One projected V branch with its two wire labels.
    for i, j in product(range(s), repeat=2):
        tensor[i, j, j, i] += 1
    terms = 0
    absolute_mass = s**2
    negative_mass = 0
    for i, j in combinations(range(s), 2):
        # Independent alternating vectors at AB and at CD.
        for a, b, sign_ab in ((i, j, 1), (j, i, -1)):
            for c, e, sign_cd in ((i, j, 1), (j, i, -1)):
                weight = sign_ab * sign_cd
                tensor[a, b, c, e] += weight
                absolute_mass += abs(weight)
                if weight < 0:
                    assert (a, b) != (c, e)
                    negative_mass += -weight
        terms += 1
    for i, j in product(range(d), repeat=2):
        if max(i, j) >= s:
            tensor[i, j, i, j] += 1
            absolute_mass += 1
            terms += 1
    assert terms == d * d - s * (s + 1) // 2
    assert negative_mass == s * (s - 1)
    assert absolute_mass == d**2 + 2 * negative_mass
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


def matching_coefficient(labels, pair):
    a, b, c, d = labels
    if pair is None:
        return int(a == d and b == c)
    reverse = tuple(reversed(pair))
    left = int((a, b) == pair) - int((a, b) == reverse)
    right = int((c, d) == pair) - int((c, d) == reverse)
    return left * right


def check_seventh_label_obstruction(branches):
    # Each B probe is a legacy output coordinate. D probes are products of
    # the two slot vectors, so each active word leaves a rank-one AC matrix.
    sizes = (2, 3)
    labels = list(product(range(2), range(3)))
    for y in labels:
        active = [
            branch for branch in branches
            if all(tag is None or coord in tag for tag, coord in zip(branch, y))
        ]
        assert len(active) == 6
        probes = {}
        for u, v in labels:
            supports = ({y[0], u}, {y[1], v})
            probe = [int(a in supports[0] and b in supports[1]) for a, b in labels]
            assert probe[labels.index(y)] == 1
            probes[u, v] = probe
            # The slot maps are signed partial injections supported on the
            # indicated pair (or every retained label on a vertical wire).
            live_at_d = sum(
                all(support.intersection(range(size) if tag is None else tag)
                    for support, tag, size in zip(supports, branch, sizes))
                for branch in active
            )
            assert live_at_d == 6
        # Subtract the center coordinate in either slot to recover the units.
        # This certifies spanning over every field, including characteristic two.
        for u, v in labels:
            left = [(u, 1)] if u == y[0] else [(u, 1), (y[0], -1)]
            right = [(v, 1)] if v == y[1] else [(v, 1), (y[1], -1)]
            recovered = [
                sum(s * t * probes[a, b][i] for a, s in left for b, t in right)
                for i in range(6)
            ]
            assert recovered == [int(pair == (u, v)) for pair in labels]
    print("Seven-label obstruction: six live words and a spanning D basis for each B probe.")


def check_two_copy_protocol():
    # None is a V wire pair. Each unordered label pair is one H2 correction.
    branches = list(product([None, (0, 1)], [None, (0, 1), (0, 2), (1, 2)]))
    used = Counter(sum(x is not None for x in branch) for branch in branches)
    assert used == {0: 1, 1: 4, 2: 3}
    check_seventh_label_obstruction(branches)
    off_target_negative_mass = 0
    for labels in product(range(6), repeat=4):
        binary, ternary = zip(*(divmod(x, 3) for x in labels))
        contributions = [
            matching_coefficient(binary, first) * matching_coefficient(ternary, second)
            for first, second in branches
        ]
        a, b, c, d = labels
        on_target = a == c and b == d
        assert sum(contributions) == int(on_target)
        if not on_target:
            off_target_negative_mass += sum(-x for x in contributions if x < 0)
    assert off_target_negative_mass == 66
    print("Two copies produce width six: all 1,296 tensor entries verified.")
    deficits = {n: 3**n - isqrt(9**n - comb(2**n, 2)) for n in (2, 8, 12, 20)}
    assert deficits == {2: 1, 8: 3, 12: 8, 20: 79}


def check_seven_label_maps():
    path = Path(__file__).with_name("seven-label-maps.json")
    certificate = json.loads(path.read_text())
    denominator = certificate["denominator"]
    maps = certificate["numerators"]
    assert denominator > 0 and len(maps) == 4
    assert all(len(site) == 7 and all(len(row) == 49 for row in site) for site in maps)

    # At each site concatenate the nine two-slot word spaces in this order.
    horizontal = [(i, i, j, j) for i, j in product(range(2), repeat=2)]
    vertical = [(i, j, j, i) for i, j in product(range(3), repeat=2)]
    slots = [(2, horizontal), (2, horizontal), (3, vertical)]
    terms = []
    offset = 0
    for (p, first), (q, second) in product(slots, repeat=2):
        for left, right in product(first, second):
            terms.append(tuple(offset + a*q + b for a, b in zip(left, right)))
        offset += p*q
    assert len(terms) == 289 and offset == 49

    energy = trace = 0
    for a, b, c, d in product(range(7), repeat=4):
        A, B, C, D = maps[0][a], maps[1][b], maps[2][c], maps[3][d]
        coefficient = sum(A[i]*B[j]*C[k]*D[l] for i, j, k, l in terms)
        energy += coefficient**2
        if (a, b) == (c, d):
            trace += coefficient
    deficit = F(energy - 2 * denominator**4 * trace, denominator**8) + 49
    overlap = F(trace**2, 49 * energy)
    assert 0 < deficit < F(703, 100)
    assert overlap > F(8565, 10000)
    print(f"Seven labels: squared error {float(deficit):.8f}, squared overlap {float(overlap):.8f}.")


if __name__ == "__main__":
    check_two_copy_protocol()
    check_seven_label_maps()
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
