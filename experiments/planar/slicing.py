"""Exact planar-pairing checks when isolated ports may carry unary factors."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from random import Random

from check import bracket_tensor, connected, crosses, expansion, matchings


def partial_matchings(sites):
    if not sites:
        yield ()
        return
    yield from partial_matchings(sites[1:])
    for j in range(1, len(sites)):
        for inside in partial_matchings(sites[1:j]):
            for outside in partial_matchings(sites[j + 1 :]):
                yield ((sites[0], sites[j]),) + inside + outside


def verify_lower_bound():
    """A split of the four diameters makes the target a 16-by-16 identity."""
    pairs = [(i, i + 4) for i in range(4)]
    cuts = [set(choice) for choice in product(*pairs) if choice[0] == 0]
    plans = [frozenset(m) for m in partial_matchings(range(8))]
    maximal = [m for m in plans if not any(m < n for n in plans)]
    profiles = {
        tuple(2 ** sum((a in side) != (b in side) for a, b in plan) for side in cuts)
        for plan in maximal
    }
    assert len(set(plans)) == len(plans) == 323
    assert len(maximal) == 98 and len(profiles) == 54
    best = max(
        min(map(sum, zip(*terms)))
        for terms in combinations_with_replacement(profiles, 3)
    )
    assert best == 12
    print("Four diameters: no three terms exceed rank 12 on their weakest split.")


def planar(edges):
    return not any(crosses(e, f) for e, f in combinations(edges, 2))


def largest_subsets(target):
    for size in range(len(target), -1, -1):
        plans = [p for p in combinations(target, size) if planar(p)]
        if plans:
            return plans
    raise AssertionError("Empty set is planar")


def witness(target, plans):
    for (a, c), (b, d) in combinations(target, 2):
        if not a < b < c < d:
            continue
        left, right = ((a, b), (c, d)), ((a, d), (b, c))
        candidates = [p for p in plans if (a, c) not in p and (b, d) not in p]
        first = next((p for p in candidates if planar(p + left)), None)
        second = next((p for p in candidates if planar(p + right)), None)
        if first is not None and second is not None:
            return ((a, c), (b, d)), ((left, first), (right, second))
    return None


def verify_witness(target, result):
    chosen, alternatives = result
    total = Counter()
    terms = mass = 0
    k = len(target)
    for branch, (resolution, kept) in enumerate(alternatives):
        free = resolution + kept
        assert planar(free)
        fixed = tuple(sorted(set(target) - set(kept) - set(chosen)))
        assert sorted(x for edge in free + fixed for x in edge) == list(range(2 * k))
        for values in product(range(2), repeat=len(fixed)):
            base = sum(bit << i for pair, bit in zip(fixed, values) for i in pair)
            terms += 1
            for labels in product(range(2), repeat=len(free)):
                word, sign = base, 1
                for j, ((a, b), bit) in enumerate(zip(free, labels)):
                    alternate = branch == 0 and j < 2
                    word |= (bit << a) | ((bit ^ alternate) << b)
                    if alternate and bit:
                        sign = -sign
                total[word] += sign
                mass += abs(sign)
    cells = {
        sum(bit << i for pair, bit in zip(target, bits) for i in pair)
        for bits in product(range(2), repeat=k)
    }
    assert {w: t for w, t in total.items() if t} == dict.fromkeys(cells, 1)
    shared = len(alternatives[0][1])
    assert terms == 2 ** (k - shared - 1) and mass == 2 ** (k + 1)


def component_sizes(target):
    unseen = set(target)
    while unseen:
        stack, size = [unseen.pop()], 0
        while stack:
            current = stack.pop()
            neighbors = [edge for edge in unseen if crosses(edge, current)]
            unseen.difference_update(neighbors)
            stack.extend(neighbors)
            size += 1
        yield size


def compress(target):
    labels = sorted(x for edge in target for x in edge)
    rank = {x: i for i, x in enumerate(labels)}
    return tuple((rank[i], rank[j]) for i, j in target)


def smooth(target, first, second):
    a, c = first
    b, d = second
    rest = set(target) - {first, second}
    return (
        tuple(sorted(rest | {(a, b), (c, d)})),
        tuple(sorted(rest | {(a, d), (b, c)})),
    )


@cache
def plan(target):
    """Minimize leaves over trees of binary slicing and crossing resolutions."""
    target_crossings = [(e, f) for e, f in combinations(target, 2) if crosses(e, f)]
    if not target_crossings:
        return 1, ()
    best = float("inf")
    for edge in target:
        sub = tuple(e for e in target if e != edge)
        cost = 2 * plan(compress(sub))[0]
        if cost < best:
            best, action = cost, (edge,)
    for e, f in target_crossings:
        first, second = smooth(target, e, f)
        cost = plan(first)[0] + plan(second)[0]
        if cost < best:
            best, action = cost, (e, f)
    return best, action


def expand(target, fixed=()):
    _, action = plan(compress(target))
    labels = sorted(x for e in target for x in e)
    edges = [(labels[i], labels[j]) for i, j in action]
    if not edges:
        yield target, fixed
    elif len(edges) == 1:
        first, second = edges[0]
        remaining = tuple(e for e in target if e != edges[0])
        for bit in range(2):
            yield from expand(remaining, fixed + ((first, bit), (second, 1 - bit)))
    else:
        for child in smooth(target, *edges):
            yield from expand(child, fixed)


def check_terms(target):
    terms = list(expand(target))
    assert len(terms) == plan(target)[0]
    table = Counter()
    mass = 0
    for matching, fixed in terms:
        assert not any(crosses(a, b) for a, b in combinations(matching, 2))
        assert sorted([i for e in matching for i in e] + [i for i, _ in fixed]) == list(
            range(2 * len(target))
        )
        offset = sum(1 << x for x, t in fixed if t)
        # The first endpoint of a sliced bracket contributes its sign.
        sign = (-1) ** sum(bit for _, bit in fixed[::2])
        for i, coefficient in bracket_tensor(matching).items():
            table[i + offset] += coefficient * sign
            mass += abs(coefficient)
    assert {i: w for i, w in table.items() if w} == bracket_tensor(target)
    return mass


def catalogue(k):
    totals = Counter()
    for target in matchings(list(range(2 * k))):
        subsets = largest_subsets(target)
        positive = 2 ** (k - len(subsets[0]))
        sizes = list(component_sizes(target))
        standard = len(expansion(target))
        assert standard >= 2 ** (k - len(sizes)) >= positive
        assert (standard == positive) == (max(sizes) <= 2)
        totals["targets"] += 1
        totals["standard ties"] += standard == positive
        totals["connected"] += connected(target)
        signed, _ = plan(target)
        assert signed <= positive
        if signed < positive:
            mass = check_terms(target)
            assert signed * mass >= positive * 2**k
            totals["hybrid wins"] += 1
            totals["connected hybrid wins"] += connected(target)
        result = witness(target, subsets)
        if result:
            verify_witness(target, result)
            totals["half-size"] += 1
            totals["connected half-size"] += connected(target)
    expansion.cache_clear()
    return totals


def larger_sample():
    """Use a fixed independent sample beyond the exhaustive catalogue."""
    rng = Random(20261215)
    seen = set()
    counts = Counter()
    while len(seen) < 1024:
        order = rng.sample(range(14), 14)
        target = tuple(sorted(tuple(sorted(order[i : i + 2])) for i in range(0, 14, 2)))
        if target in seen:
            continue
        seen.add(target)
        m = len(largest_subsets(target)[0])
        positive = 2 ** (7 - m)
        signed, _ = plan(target)
        counts["connected"] += connected(target)
        if signed < positive:
            assert signed * check_terms(target) >= positive * 128
            counts["wins"] += 1
            counts["connected wins"] += connected(target)
    assert counts == {"connected": 264, "wins": 240, "connected wins": 83}
    print("14 ports, 1024 distinct targets", dict(counts))


if __name__ == "__main__":
    verify_lower_bound()
    for k, expected in enumerate([(0, 0), (0, 0), (1, 1), (11, 1), (190, 100)], 2):
        stats = catalogue(k)
        assert (stats["half-size"], stats["connected half-size"]) == expected
        assert (stats["hybrid wins"], stats["connected hybrid wins"]) == [
            (0, 0),
            (1, 1),
            (9, 1),
            (146, 81),
            (1990, 546),
        ][k - 2]
        print(2 * k, "ports", dict(stats))
    larger_sample()
