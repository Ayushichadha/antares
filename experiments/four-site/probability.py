"""Verify the two-copy probability constructions with integer and rational coefficients."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt


def tv_parameters(side):
    cells = side**2
    short = isqrt(cells // 21)
    long_count, remainder = divmod(cells - 21 * short**2, 2 * short + 1)
    return short, long_count, remainder


def tv_groups(side):
    short, long_count, remainder = tv_parameters(side)
    # Each group has a number of unit entries and at most one partial entry.
    groups = [(short + 1, False)] * long_count
    if remainder:
        groups.append((short, True))
    groups += [(short, False)] * (21 - len(groups))
    occupied = set()
    for row in range(4):
        start = 0
        for whole, partial in groups[5 + row :: 4]:
            cells = [(start + j, row) for j in range(whole + partial)]
            start += len(cells)
            assert start <= side
            occupied.update(cells)
            yield "AD", cells, partial
    available = (p for p in product(range(side), repeat=2) if p not in occupied)
    for index, (whole, partial) in enumerate(groups[:5]):
        size = whole + partial
        if side < 9:
            assert size <= 2
            cells = [next(available) for _ in range(size)]
        else:
            assert size <= side
            cells = [(j, 4 + index) for j in range(size)]
        yield "AB" if index < 4 else "AD", cells, partial


def output_key(cut, left, right):
    a, b = left
    c, d = right
    return (a, b, c, d) if cut == "AB" else (a, d, c, b)


def check_tv(side):
    short, long_count, remainder = tv_parameters(side)
    # Entries are polynomials in t = sqrt(short^2 + remainder) - short.
    output = Counter()
    for cut, cells, partial in tv_groups(side):
        for left, right in product(cells, repeat=2):
            degree = int(partial and left == cells[-1]) + int(partial and right == cells[-1])
            output[output_key(cut, left, right), degree] += 1
    mass, diagonal = Counter(), Counter()
    for ((a, b, c, d), degree), count in output.items():
        mass[degree] += count
        if (a, b) == (c, d):
            assert count == 1
            diagonal[degree] += 1
    # t² = remainder - 2*short*t. The total probability before division is side².
    assert mass[0] + remainder * mass[2] == side**2
    assert mass[1] == 2 * short * mass[2]
    assert diagonal == Counter({0: 21 * short + long_count, 2: int(remainder > 0)})
    if side == 6:
        assert Fraction(side**2 - diagonal[0], side**2) == Fraction(5, 18)


# Mixed words fill 4-by-height rectangles with one component per column.
# (x, y, height, rotate); rotations exchange the two diagonal demands.
TILES = {
    5: [(0, 0, 2, False)] + [(0, y, 1, False) for y in range(2, 5)],
    6: [(0, y, 2, False) for y in (0, 2, 4)] + [(0, 4, 1, True)],
    7: [(0, 0, 3, False), (0, 3, 2, False), (0, 5, 2, False), (0, 4, 2, True)],
    8: [(x, y, 3, False) for x in (0, 4) for y in (0, 3)],
    9: [(x, y, 4, False) for x in (0, 4) for y in (0, 4)],
    10: [(x, y, 5, False) for x in (0, 4) for y in (0, 5)],
}


def check_log_loss(side, tiles):
    cells = side**2
    short, long_count = divmod(cells, 21)
    wanted = Counter({short: 21 - long_count, short + 1: long_count})
    groups = []
    for x, y, height, rotated in tiles:
        for j in range(4):
            labels = [(x + j, y + k) for k in range(height)]
            if rotated:
                labels = [(b, a) for a, b in labels]
            groups.append(("AD", labels))
    covered = [cell for _, group in groups for cell in group]
    assert len(covered) == len(set(covered))
    free = sorted(set(product(range(side), repeat=2)) - set(covered))
    remaining = wanted - Counter(len(group) for _, group in groups)
    for index, size in enumerate(sorted(remaining.elements(), reverse=True)):
        assert size <= (4 if index < 4 else 9)
        groups.append(("AB" if index < 4 else "AD", free[:size]))
        free = free[size:]
    assert not free and len(groups) == 21
    output = Counter()
    for cut, group in groups:
        for left, right in product(group, repeat=2):
            output[output_key(cut, left, right)] += Fraction(1, cells * len(group))
    assert sum(output.values()) == 1
    likelihood_ratios = Counter(
        1 / (cells * output[a, b, a, b]) for a, b in product(range(side), repeat=2)
    )
    assert likelihood_ratios == Counter({size: size * count for size, count in wanted.items()})
    if side == 6:
        assert likelihood_ratios == {1: 6, 2: 30}


if __name__ == "__main__":
    for width in range(5, 65):
        check_tv(width)
    for width, layout in TILES.items():
        check_log_loss(width, layout)
    print("Verified TV witnesses through width 64 and likelihood witnesses through width 10.")
    print("At width six: minimum TV 5/18 and excess log loss 5/6 bit per draw.")
