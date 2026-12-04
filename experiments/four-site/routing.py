"""Verify exact nonnegative tilings, approximation bounds and a signed block conversion."""

from collections import Counter
from itertools import product
from math import comb, isqrt


def area_bound(n):
    return sum(
        comb(n, h) * 2**h * min(4**h, 9 ** (n - h)) for h in range(n + 1)
    )


def path_alphabets(horizontal, vertical, width, height):
    # AC paths ABC and ADC carry alphabets a,b. BD paths BAD and BCD carry c,d.
    for a, c in product(range(1, width + 1), range(1, height + 1)):
        b = (width + a - 1) // a
        d = (height + c - 1) // c
        if max(a * c, b * d) <= horizontal and max(a * d, b * c) <= vertical:
            return a, b, c, d
    raise AssertionError((horizontal, vertical, width, height))


def check_tiling(n, side, tiles):
    occupied = set()
    used = Counter()
    for h, x, y, width, height in tiles:
        assert 0 <= h <= n
        assert 0 <= x < x + width <= side and 0 <= y < y + height <= side
        a, b, c, d = path_alphabets(2**h, 3 ** (n - h), width, height)
        assert a * b >= width and c * d >= height
        cells = set(product(range(x, x + width), range(y, y + height)))
        assert occupied.isdisjoint(cells)
        occupied.update(cells)
        used[h] += 1
    assert all(count <= comb(n, h) * 2**h for h, count in used.items())
    assert len(occupied) == side**2
    area = area_bound(n)
    assert isqrt(area) == side
    print(f"Power {n}: exact nonnegative width {side}, area bound {area}.")


def check_nonnegative_widths():
    # Tiles specify (horizontal slots, x, y, width, height) in the target square.
    check_tiling(1, 1, [(0, 0, 0, 1, 1)])
    check_tiling(2, 4, [(1, 0, y, 4, 1) for y in range(4)])
    check_tiling(
        3,
        11,
        [(2, 0, y, 9, 1) for y in range(11)]
        + [(1, 9, y, 2, min(2, 11 - y)) for y in range(0, 11, 2)],
    )
    check_tiling(
        4,
        26,
        [(2, x, y, 4, 4) for x in range(0, 16, 4) for y in range(0, 24, 4)]
        + [(3, 16, y, 9, 1) for y in range(26)]
        + [(3, x, y, width, 1) for x, width in ((0, 9), (9, 7)) for y in (24, 25)]
        + [(3, 25, y, 1, 9) for y in (0, 9)]
        + [(1, 25, y, 1, 1) for y in range(18, 26)],
    )
    check_tiling(
        5,
        80,
        [(3, 0, y, 64, 1) for y in range(80)]
        + [(2, 64, y, 16, 1) for y in range(40)]
        + [(4, x, y, width, 1) for x, width in ((64, 9), (73, 7)) for y in range(40, 80)],
    )


def check_approximation():
    # Four mixed paths give the 4-by-4 square. Five singleton words fill row 5.
    path_alphabets(2, 3, 4, 1)
    cells = set(product(range(4), range(4))) | {(x, 4) for x in range(5)}
    assert len(cells) == area_bound(2) == 21
    for side in range(5, 13):
        assert all(x < side and y < side for x, y in cells)
        assert side**2 - len(cells) == max(0, side**2 - area_bound(2))
    for n in range(1, 21):
        row_count = sum(comb(n, h) * 2**h for h in range(n + 1))
        assert row_count == 3**n
        assert all(min(4**h, 9**(n-h)) <= row_count for h in range(n + 1))
    print("Two-copy minimum error at width six: 15 of 36 target units.")


def ceiling_ratio(num, den):
    return (num + den - 1) // den


def check_signed_block():
    # Row i lists (source horizontal count, allocated rows) for i corrections.
    allocation = [
        [(12, 59_049)],
        [(8, 767_637)],
        [(11, 4_605_822)],
        [(11, 16_888_014)],
        [(12, 42_220_035)],
        [(13, 75_996_063)],
        [(13, 101_328_084)],
        [(14, 101_328_084)],
        [(12, 151_360), (13, 291_033), (14, 2_440_566), (15, 68_591_387), (16, 4_521_717)],
        [(16, 33_899_133), (17, 8_140_184), (19, 180_718)],
        [(17, 16_888_014)],
        [(18, 4_605_822)],
        [(16, 20_077), (18, 258_865), (19, 4_079), (20, 454_262), (21, 28_842), (22, 1_456), (23, 56)],
        [(19, 59_049)],
    ]
    side = 3**10
    used = Counter()
    for i, group in enumerate(allocation):
        assert sum(rows for _, rows in group) == side * comb(13, i)
        horizontal = 3**i
        vertical = [3 ** (13 - i + j) for j in ((i + 1) // 2, i // 2)]
        for h, rows in group:
            x, y = 2**h, 3 ** (26 - h)
            u = ceiling_ratio(horizontal, x)
            v = [ceiling_ratio(demand, y) for demand in vertical]
            horizontal_left = x * u // horizontal
            path_lengths = [
                min(horizontal_left, y * boost // demand)
                for boost, demand in zip(v, vertical)
            ]
            strip = path_lengths[0] * path_lengths[1]
            words_per_group = u**2 * v[0] * v[1]
            used[h] += rows * words_per_group * ceiling_ratio(side, strip)
    assert all(count <= comb(26, h) * 2**h for h, count in used.items())
    assert sum(used.values()) == 2_512_847_519_174
    assert 3**13 * side == 3**23
    # 2*4^(7/13) + 9^(6/13) < 6.977 < 6.98 < 3^(23/13).
    assert 4**7 * 1000**13 < 2110**13
    assert 9**6 * 1000**13 < 2757**13
    assert 6980**13 < 3**23 * 1000**13
    print("Signed block: 26 inputs produce 23 ternary crossings.")


if __name__ == "__main__":
    check_nonnegative_widths()
    check_approximation()
    check_signed_block()
