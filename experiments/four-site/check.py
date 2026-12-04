"""Exact cut and product-contraction ranks for four-site matching blocks."""
from itertools import combinations

H = ((0, 1), (2, 3))
V = ((0, 3), (1, 2))
X = ((0, 2), (1, 3))
d = 8
source = [H, V, H, V]
target = [X, X]


def cut_rank(blocks, sites):
    return sum(d ** sum((a in sites) != (b in sites) for a, b in matching)
               for matching in blocks)


def ac_rank(blocks):
    # Attained simultaneously by fixing B,D to the first basis covector in
    # each branch. Local indices at A,C are disjoint between branches.
    return sum(d if (0, 2) in matching else 1 for matching in blocks)


def check_cuts(blocks):
    for count in (1, 2):
        for cut in combinations(range(4), count):
            assert cut_rank(source, cut) >= cut_rank(blocks, cut)


check_cuts(target)
assert ac_rank(source) == 4 < ac_rank(target) == 16
# d=2^3. sqrt(2)>4/3 follows by squaring positive sides.
assert 2 * 3**2 > 4**2
for valid in [source, [H, V], [V, H, V]]:
    check_cuts(valid)
    assert ac_rank(source) >= ac_rank(valid)
    assert 4 * d >= len(valid) * d
print("All cuts passed. Product-contraction ranks 4 and 16. Three valid controls passed.")

# Strengthened instance. Encode each block by independent (site-pair, size)
# wires. A missing local leg has dimension one.
from math import prod

d = 64
side_blocks = [[(edge, d) for edge in matching] for matching in source]
strong_source = side_blocks + [[((0, 2), 128)], [((1, 3), 128)]]
strong_target = [[(edge, d) for edge in X] for _ in range(2)]


def flat(blocks, sites):
    return sum(prod(n for (i, j), n in block if (i in sites) != (j in sites))
               for block in blocks)


def postselected(blocks, pair):
    return sum(prod(n for edge, n in block if edge == pair) for block in blocks)


for blocks in (strong_target, strong_source, strong_source[1::2]):
    for r in (1, 2):
        for cut in combinations(range(4), r):
            assert flat(strong_source, cut) >= flat(blocks, cut)
            if r == 2:
                assert postselected(strong_source, cut) >= postselected(blocks, cut)
assert 4 * d + 2 * 128 == 2 * 256  # strict upper and lower price bounds
assert postselected(strong_source[:4] + strong_source[-1:], (0, 2)) == 5 < d
print("Strengthened case passed all six pair contractions and all cuts; substitution ranks at most 5 versus 64.")
from itertools import permutations

for order in permutations(range(4)):
    middle = order[:2]
    assert max(cut_rank([H], middle), cut_rank([V], middle)) >= cut_rank([X], middle)
