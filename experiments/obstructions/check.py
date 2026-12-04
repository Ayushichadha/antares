"""Exact integer certificates for direct sums of rectangular matrix products."""
from argparse import ArgumentParser
from math import log


def invariants(blocks):
    # Each size-q block is an inner product, i.e. <1,q,1>.
    total = sum(blocks)
    count = len(blocks)
    return (total, total, count), total, count, count


def check(n):
    d = 9 * n**2
    big = 25 * n**2
    source = (big, 1, 1)
    target = (d, d)
    src_flat, *src_ranks = invariants(source)
    dst_flat, *dst_ranks = invariants(target)
    assert all(s >= t for s, t in zip(src_flat, dst_flat))
    assert all(s >= t for s, t in zip(src_ranks, dst_ranks))
    # Exact square-root price at exponent 1/2.
    assert 5 * n + 2 < 6 * n
    # Some nonzero target pencil member comes from the source small-block plane.
    assert sum(source[1:]) < min(target)
    # Floating-point optimum is illustrative; the certificate above is exact.
    stationary = log(2 * log(d) / log(big)) / log(big / d)
    candidates = (0., 1., max(0., min(1., stationary)))
    optimum = max(candidates, key=lambda t: 2 * d**t - big**t - 2)
    return (n, src_flat, dst_flat, 5 * n + 2, 6 * n, round(optimum, 5))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--max-n", type=int, default=12)
    args = parser.parse_args()
    print("n, source flattenings, target flattenings, source/target price, optimal edge exponent")
    for size in range(3, args.max_n + 1):
        print(*check(size), sep=" | ")
