"""Dense pairwise multiplication counts for closing an eight-site ring."""

from functools import cache
from itertools import combinations
from math import prod

DIAMETERS = ((0, 4), (1, 5), (2, 6), (3, 7))
RESOLUTIONS = [(((0, 2), (4, 6), (3, 7)), (1, 5)), (((0, 6), (2, 4), (1, 5)), (3, 7))]


def work(edges, dimension, fixed=(), reuse=False):
    """Minimize over binary contraction trees for one indexed slice family."""
    ring = [(i, (i + 1) % 8, dimension) for i in range(8)]
    bonds = ring + [(a, b, 2) for a, b in edges]

    @cache
    def boundary(sites):
        return frozenset(
            j
            for j, (a, b, _) in enumerate(bonds)
            if (sites >> a & 1) != (sites >> b & 1)
        )

    @cache
    def cost(sites):
        if sites.bit_count() == 1:
            return 0
        repeats = len(fixed)
        if reuse:
            repeats = sum(bool(sites & ((1 << a) | (1 << b))) for a, b in fixed)
        best = float("inf")
        left = (sites - 1) & sites
        # Exactly one part of each split contains the highest numbered site.
        while left > sites // 2:
            right = sites ^ left
            indices = boundary(left) | boundary(right)
            products = prod(bonds[j][2] for j in indices)
            best = min(best, cost(left) + cost(right) + products * (2**repeats))
            left = (left - 1) & sites
        return best

    return cost((1 << 8) - 1)


def counts(dimension):
    direct = work(DIAMETERS, dimension)
    costs = []
    for reuse in (False, True):
        sliced = min(
            work(kept, dimension, set(DIAMETERS) - set(kept), reuse)
            for n in (0, 1)
            for kept in combinations(DIAMETERS, n)
        )
        signed = sum(
            work(plan, dimension, [fixed], reuse) for plan, fixed in RESOLUTIONS
        )
        costs.extend([sliced, signed])
    return (direct, *costs)


if __name__ == "__main__":
    print("Width, direct, sliced, signed, cached sliced, cached signed")
    for width in (2, 4, 8, 16, 32, 64, 128):
        measurements = counts(width)
        if width == 8:
            assert measurements == (22656, 33280, 24832, 23040, 24832)
        print(width, *measurements)
