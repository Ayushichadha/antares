"""Check planar binary rewiring by integer tensors and exhaustive small matchings."""

from collections import Counter
from functools import cache
from itertools import combinations, product


def matchings(sites):
    if not sites:
        yield ()
        return
    first, *rest = sites
    for i, partner in enumerate(rest):
        for tail in matchings(rest[:i] + rest[i + 1 :]):
            yield ((first, partner),) + tail


def crosses(first, second):
    a, b = first
    c, d = second
    return a < c < b < d or c < a < d < b


def connected(target):
    seen = {target[0]}
    while True:
        expanded = seen | {e for e in target if any(crosses(e, f) for f in seen)}
        if expanded == seen:
            return len(seen) == len(target)
        seen = expanded


@cache
def expansion(target):
    """Coefficients of products of planar brackets, via the Plücker relation."""
    for first, second in combinations(target, 2):
        if crosses(first, second):
            a, c = first
            b, d = second
            others = set(target) - {first, second}
            terms = Counter()
            for smoothing in [((a, b), (c, d)), ((a, d), (b, c))]:
                terms.update(expansion(tuple(sorted(others.union(smoothing)))))
            return terms
    return Counter({target: 1})


def bracket_tensor(pairing):
    """Sparse coefficients of the product of oriented 2-by-2 determinants."""
    tensor = {}
    for choices in product((0, 1), repeat=len(pairing)):
        word = sum(1 << edge[choice] for edge, choice in zip(pairing, choices))
        tensor[word] = (-1) ** (len(pairing) - sum(choices))
    return tensor


def check_identity(target):
    result = Counter()
    for planar, coefficient in expansion(target).items():
        for word, value in bracket_tensor(planar).items():
            result[word] += coefficient * value
    assert {word: v for word, v in result.items() if v} == bracket_tensor(target)


def star(k):
    return ((0, k),) + tuple((i, 2 * k - i) for i in range(1, k))


def check_probability(k, h):
    """Each branch fixes h copied bits and draws remaining endpoints separately."""
    count = Counter()
    for fixed in product((0, 1), repeat=h):
        for free in product((0, 1), repeat=2 * (k - h)):
            left = fixed + free[: k - h]
            right = fixed + free[k - h :]
            count[left, right] += 1
    denominator = sum(count.values())
    assert denominator == 2 ** (2 * k - h)
    for labels in product((0, 1), repeat=k):
        assert count[labels, labels] * 2 ** (2 * k - h) == denominator


def catalogue(k):
    targets = list(matchings(list(range(2 * k))))
    planar = [
        set(t) for t in targets if not any(crosses(e, f) for e, f in combinations(t, 2))
    ]
    gaps = connected_count = connected_gaps = 0
    for target in targets:
        shared = max(len(p.intersection(target)) for p in planar)
        saves = len(expansion(target)) < 2 ** (k - shared)
        gaps += saves
        if connected(target):
            connected_count += 1
            connected_gaps += saves
        if k <= 4:
            check_identity(target)
    expansion.cache_clear()
    return len(targets), gaps, connected_count, connected_gaps


if __name__ == "__main__":
    expected = [
        (3, 1, 1, 1),
        (15, 6, 4, 0),
        (105, 37, 27, 5),
        (945, 255, 248, 0),
        (10395, 2048, 2830, 91),
    ]
    for k, row in enumerate(expected, 2):
        result = catalogue(k)
        assert result == row
        print(
            f"{2 * k} sites: targets, certified gaps, connected, connected gaps = {result}"
        )
    for k in (2, 4, 6, 8):
        target = star(k)
        assert connected(target) and all((a - b) % 2 == 0 for a, b in target)
        check_identity(target)
        assert len(expansion(target)) <= 2 ** (k - 1)
        check_probability(k, k - 1)
        blocks = tuple(
            (4 * j + i, 4 * j + i + 2) for j in range(k // 2) for i in range(2)
        )
        check_identity(blocks)
        assert len(expansion(blocks)) == 2 ** (k // 2)
        check_probability(k, k // 2)
    print("Integer identities and probability controls passed.")
