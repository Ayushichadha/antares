"""Independent exact checks. Tensor entries are sets of coordinate tuples over F2."""
from collections import defaultdict
from itertools import combinations, product
from math import prod


def coordinates(nonzero_mask):
    return [i for i in range(4) if nonzero_mask & (1 << i)]


def atom(a, b, c):
    return frozenset(product(coordinates(a), coordinates(b), coordinates(c)))


def flatten_rows(support, cut):
    rows = defaultdict(set)
    for point in support:
        row = tuple(x for i, x in enumerate(point) if i in cut)
        col = tuple(x for i, x in enumerate(point) if i not in cut)
        rows[row].add(col)
    return rows.values()


def rank(support, cut):
    basis = {}
    for row in flatten_rows(support, cut):
        row = set(row)
        while row:
            pivot = min(row)
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def hypergraph_block(edges, tag):
    # A coordinate at each party records the block tag and incident edge labels.
    available = [range(q) for _, q in edges]
    return {
        tuple((tag,) + tuple(label for (sites, _), label in zip(edges, labels) if i in sites)
              for i in range(4))
        for labels in product(*available)
    }


def check_cuts():
    # One graph block, two genuine three/four-site hypergraph blocks and a scalar block.
    blocks = [
        [({0, 2}, 3), ({1, 3}, 2), ({0, 1}, 2)],
        [({0, 1, 2}, 2), ({1, 2, 3}, 3)],
        [({0, 1, 2, 3}, 2), ({1}, 2)],
        [],
    ]
    supports = [hypergraph_block(edges, tag) for tag, edges in enumerate(blocks)]
    total = set.union(*supports)
    for mask in range(1, 16, 2):
        if mask == 15:
            continue
        cut = {i for i in range(4) if mask & (1 << i)}
        ranks = [prod(q for sites, q in edges if sites & cut and sites - cut)
                 for edges in blocks]
        assert [rank(s, cut) for s in supports] == ranks
        assert rank(total, cut) == sum(ranks)
    print("4 blocks across 7 cuts: all 28 block ranks and 7 direct-sum ranks agree")


def check_repair():
    factors = [(9, 9, 9), (12, 1, 12), (1, 10, 10), (8, 5, 5),
               (3, 8, 3), (5, 3, 8), (10, 12, 1)]
    seed = [atom(*f) for f in factors]
    target = set()
    for term in seed:
        target.symmetric_difference_update(term)
    assert target == {(2*i+j, 2*j+k, 2*i+k) for i, j, k in product(range(2), repeat=3)}
    catalogue = {atom(*f) for f in product(range(1, 16), repeat=3)}
    # A nonzero binary matrix has rank one iff all its nonzero rows agree.
    # Use that identity directly instead of the pilot's packed elimination.
    one_cut_survivors = all_cut_survivors = completions = 0
    for a, b in combinations(seed, 2):
        residual = a ^ b
        solutions = []
        for first in catalogue:
            final = first ^ residual
            rows = flatten_rows(final, {0})
            if len({frozenset(s) for s in rows}) <= 1:
                one_cut_survivors += 1
                if all(len({frozenset(s) for s in flatten_rows(final, {i})}) <= 1
                       for i in (1, 2)):
                    all_cut_survivors += 1
            if final in catalogue:
                solutions.append((first, final))
        assert set(solutions) == {(a, b), (b, a)}
        completions += len(solutions)
    assert (one_cut_survivors, all_cut_survivors, completions) == (84, 42, 42)
    print("21 two-erasure repairs: 70,875 ordered prefixes, 84/42 one-/all-cut survivors, 42 completions")


if __name__ == "__main__":
    check_cuts()
    check_repair()
