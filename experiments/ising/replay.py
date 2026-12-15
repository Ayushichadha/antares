"""Arb verification of an Ising boundary-state certificate. Requires python-flint."""

import sys
from functools import cache
from itertools import pairwise, product
from math import prod

from flint import arb, arb_mat, ctx


def parameter(s):
    if s == "sqrt2-1":
        return arb(2).sqrt() - 1
    if s.startswith("tanh:"):
        return arb(s[5:]).tanh()
    return arb(s)


def initial(length, t):
    # u(x) = sqrt(h(x)), with the bond carrying the last spin.
    left = [arb_mat([[1, 0]]), arb_mat([[0, 1]])]
    right = [arb_mat([[(1 + t * x * y).sqrt()] for x in (-1, 1)]) for y in (-1, 1)]
    return [left] + [[a * b for a, b in zip(right, left)]] * (length - 2) + [right]


def states(path, t, diamond=False):
    # Any finite MPS works. Binary64 values specify the approximants exactly.
    with open(path, encoding="ascii") as stream:
        length = int(next(stream))
        if length < 2 or (diamond and (length < 4 or length % 2)):
            raise ValueError("invalid row length")
        width = length - int(diamond)
        init = [[arb_mat([[1]])] * 2] * width if diamond else initial(length, t)
        vectors = [init]
        factor = arb(1)
        for _ in range(length - 2):
            factor *= arb(float(next(stream)))
            mps = []
            prev = 1
            for _ in range(width):
                a, b, *tokens = next(stream).split()
                a, b = int(a), int(b)
                if a != prev or b < 1 or len(tokens) != 2 * a * b:
                    raise ValueError("invalid bond or tensor")
                data = [arb(float(x)) for x in tokens]
                mps.append(
                    [
                        arb_mat(
                            a, b, [x for j, x in enumerate(data) if j // b % 2 == spin]
                        )
                        for spin in range(2)
                    ]
                )
                prev = b
            if prev != 1:
                raise ValueError("invalid right boundary")
            mps[0] = [factor * x for x in mps[0]]
            vectors.append(mps)
        if stream.read().strip():
            raise ValueError("unexpected trailing data")
    return vectors


def sandwich(power, t, r):
    """Contract 0, 1 or 2 successive transfers by summing columns of spins."""
    if power == 0:

        def dot(a, b):
            env = arb_mat([[1]])
            for m, n in zip(a, b):
                env = sum(x.transpose() * env * y for x, y in zip(m, n))
            return env[0, 0]

        return dot

    # For a diamond, replace each inactive spin by zero to drop its incident
    # couplings. Keep both assignments in the sum, with the same factors 1/2.
    columns = list(product((-1, 1), repeat=power + 1))
    ends = [(int(c[0] > 0), int(c[-1] > 0)) for c in columns]

    def vertical(c):
        return prod((1 + t * x * y) / 2 for x, y in pairwise(c))

    def link(c, d):
        w = prod((1 + t * c[i] * d[i]).sqrt() for i in (0, -1))
        w *= prod(1 + t * x * y for x, y in zip(c[1:-1], d[1:-1]))
        w *= prod(
            (1 + r * c[i] * d[i + 1]) * (1 + r * c[i + 1] * d[i]) for i in range(power)
        )
        return w

    @cache
    def transitions(old, new):
        def masked(mask):
            return [[x * on for x, on in zip(c, mask)] for c in columns]

        source = masked(old) if old else [[0] * (power + 1)]
        return [[vertical(d) * link(c, d) for c in source] for d in masked(new)]

    def evaluate(a, b, widths=None):
        if widths is None:
            widths = [len(a)] * (power + 1)
        prev, env = (), [arb_mat([[1]])]
        for j, (m, n) in enumerate(zip(a, b)):
            active = tuple(abs(2 * j + 1 - len(a)) < width for width in widths)
            trans = transitions(prev, active)
            env = [sum(x * w for x, w in zip(env, row)) for row in trans]
            env = [m[s].transpose() * x * n[u] for x, (s, u) in zip(env, ends)]
            prev = active
        return sum(x[0, 0] for x in env)

    return evaluate


def cylinder_bounds(length, t, r, q, flip, diamond):
    """Column transfer of the ordinary or spin-flipped trace."""
    size = 1 << q

    def shift(i):
        return (2 * i) % size + ((i >> (q - 1)) ^ flip)

    # Signed shift, reflection and global reversal preserve link weights.
    # Extra boundary spins in a diamond preserve only the parity subgroup.
    groups, reps, seen = [], [], set()
    for i in range(size):
        if i in seen:
            continue
        reps.append(i)
        j = int(format(i, f"0{q}b")[::-1], 2)
        if diamond:
            j = shift(j)
        group = set()
        for _ in range(0, q, 2 if diamond else 1):
            group.update((i, j, size - 1 - i, size - 1 - j))
            i, j = shift(i), shift(j)
            if diamond:
                i, j = shift(i), shift(j)
        if seen.intersection(group):
            raise ArithmeticError("overlapping cylinder orbits")
        groups.append(group)
        seen.update(group)

    side = [(1 + t) ** (q - j) * (1 - t) ** j for j in range(q + 1)]
    diag = [(1 + r) ** (2 * q - j) * (1 - r) ** j for j in range(2 * q + 1)]
    v = [side[(i ^ shift(i)).bit_count()] / size for i in reps]

    def link(i, j):
        return (
            side[(i ^ j).bit_count()]
            * diag[(i ^ shift(j)).bit_count() + (j ^ shift(i)).bit_count()]
        )

    mat = arb_mat(
        [
            [p * sum(link(i, j) for j in group) for group in groups]
            for i, p in zip(reps, v)
        ]
    )

    def edge(i):
        # On each side of the common strip, average over an extra spin on
        # every other row. Its three neighbours are x,y,z in the outer column.
        def spin(k):
            s = 2 * ((i >> (k % q)) & 1) - 1
            return -s if flip and k < 0 else s

        return prod(
            1
            + t * r * spin(k) * (spin(k - 1) + spin(k + 1))
            + r * r * spin(k - 1) * spin(k + 1)
            for k in range(0, q, 2)
        )

    def traces(width, ends):
        col = arb_mat(len(v), 1, [p * b for p, b in zip(v, ends)])
        for k in range(1, width + 1):
            if k > 1:
                col = mat * col
            if k == width or k % 2:
                yield k, sum(x * b * len(g) for x, b, g in zip(col, ends, groups))

    result = {}
    if diamond:
        result.update(traces(length - 2, [edge(i) for i in reps]))
    result[length] = dict(traces(length, [1] * len(v)))[length]
    return result


def verify(path, t, r, q=6, diamond=False, length=None):
    """Enclose log Z for a square or a diamond, with normalized bond weights."""
    if not 2 <= q <= 14 or q % 2 or not (abs(t) < 1 and abs(r) < 1):
        raise ValueError("need even q from 2 to 14 and |t|,|r| < 1")
    v = states(path, t, diamond)
    n = len(v)
    if length is not None and n + 1 != length:
        raise ValueError("unexpected trajectory length")
    width = len(v[0])
    rows = [1 + 2 * min(i, n - i) if diamond else width for i in range(n + 1)]
    plain, twist = [cylinder_bounds(width, t, r, q, f, diamond) for f in (0, 1)]
    B = {k: ((plain[k] + twist[k]) / 2).root(q) for k in plain}
    dot, one, two = [sandwich(k, t, r) for k in range(3)]

    # Bound the exact norm of each residual by expanding its square.
    eta = [arb(0)]
    errors = [arb(0)]
    for i, (x, y) in enumerate(pairwise(v)):
        a, b = rows[i : i + 2]
        squared = two(x, x, (a, b, a)) - 2 * one(x, y, (a, b)) + dot(y, y)
        eta.append(squared.upper().sqrt().upper())
        errors.append(B[min(a, b)] * errors[-1] + eta[-1])

    value = sum(
        (1 if 2 * i == n - 1 else 2) * one(v[i], v[n - 1 - i], rows[i : i + 2])
        for i in range((n + 1) // 2)
    )
    value -= sum(
        (1 if 2 * i == n else 2) * dot(v[i], v[n - i]) for i in range(1, n // 2 + 1)
    )
    radius = sum(eta[i] * errors[n - i] for i in range(1, n))
    if not (value.is_finite() and value > radius):
        raise ArithmeticError("no positive lower bound")
    shift = width * arb(2).log()
    lo = ((value - radius).log() - shift).lower()
    hi = ((value + radius).log() - shift).upper()
    return lo, hi


def ppb(lo, hi):
    """Ceiling of a relative error bound for the geometric midpoint."""
    return int((((hi - lo) / 2).expm1() * 10**9).upper().ceil().unique_fmpz())


def stress(binary, chi=6, q=6):
    import os
    import subprocess
    import tempfile
    from math import sqrt
    from time import perf_counter

    ctx.prec = 160
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    with tempfile.TemporaryDirectory() as root:
        path = os.path.join(root, "mps.txt")
        print("L,t,r,chi,q,log_low,log_high,ppb,verify_s,positive_score")
        for length, side in product(
            (7, 11, 15, 19, 23, 31, 39), ("0.18", "sqrt2-1", "0.62")
        ):
            t = str(sqrt(2) - 1) if side == "sqrt2-1" else side
            for sign in ("0.04", "-0.04"):
                args = [binary, str(length), t, sign, str(chi), "1", "3", path, str(q)]
                subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
                start = perf_counter()
                lo, hi = verify(path, parameter(side), arb(sign), q, length=length)
                elapsed = perf_counter() - start
                score = ""
                if sign[0] != "-":
                    a, b = lo, hi
                else:
                    step = 4 * arb("0.04").atanh()
                    low, high = (a - hi) / step, (b - lo) / step
                    j = low.ceil().unique_fmpz()
                    if j is not None and j - 1 < low and high < j:
                        score = str(2 * j)
                print(
                    length,
                    side,
                    sign,
                    chi,
                    q,
                    lo.str(20),
                    hi.str(20),
                    ppb(lo, hi),
                    f"{elapsed:.6f}",
                    score,
                    sep=",",
                    flush=True,
                )


if __name__ == "__main__":
    if sys.argv[1:2] == ["--stress"]:
        stress(sys.argv[2], *map(int, sys.argv[3:]))
    else:
        diamond = sys.argv[1:2] == ["--diamond"]
        path, t, r, *args = sys.argv[1 + int(diamond) :]
        ctx.prec = int(args[0]) if args else 160
        lo, hi = verify(
            path,
            parameter(t),
            parameter(r),
            int(args[1]) if len(args) > 1 else 6,
            diamond,
        )
        print("log limits", lo.str(20), hi.str(20))
        print("midpoint relative error at most", ppb(lo, hi), "ppb")
