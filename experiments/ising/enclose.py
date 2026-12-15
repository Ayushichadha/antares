"""Arb interval replay for open homogeneous Ising grids. Requires python-flint."""

import sys
from itertools import combinations

from flint import arb, arb_mat, ctx


def col(A, j):
    return arb_mat(A.nrows(), 1, [A[i, j] for i in range(A.nrows())])


def scale(A, j, x):
    for i in range(A.nrows()):
        A[i, j] *= x
        A[j, i] *= x
    A[j, j] = 0


def wedge(x, y):
    a = x * y.transpose()
    return a - a.transpose()


def dot(x, y):
    return (x.transpose() * y)[0, 0]


def solve(n, t, r, rows=None):
    k = n + 1
    ell = (4 * r.atanh()).cosh().log() / 4
    v = ell.tanh()
    u = r * (1 - v) / (1 - v * r * r)
    cells = (n - 1) ** 2
    C = arb_mat(k, k)
    base = cells * (ell.cosh() * (1 - v * r * r)).log()
    tape = []
    basis = [arb_mat(k, 1, [int(i == j) for j in range(k)]) for i in range(k)]

    def apply(i, j, a, m=None):
        nonlocal C, base
        x = col(C, i) + basis[i]
        y = col(C, j) - basis[j]
        q = C[i, j]
        d = 1 + a * q
        base += d.log()
        C += wedge(y * (a / d), x)
        z = None
        if m is not None:
            z = -col(C, m)
            scale(C, m, u)
        tape.append((i, j, m, x, y, q, d, a, z))

    for j in range(1, n):
        apply(j, j + 1, t)
    # Cyclic labels save a matrix permutation between rows.
    for row in range(n - 1):

        def idx(p, row=row):
            return (p - row) % k

        if rows is not None:
            rows.append(
                arb_mat(
                    n,
                    n,
                    [C[idx(i + 1), idx(j + 1)] for i in range(n) for j in range(n)],
                )
            )
        apply(idx(0), idx(1), t)
        for p in range(n - 1):
            i, j, m = idx(p), idx(p + 2), idx(p + 1)
            apply(i, j, u, m)
            apply(i, m, t)
            apply(m, j, t)
        scale(C, idx(n), arb(0))
        tape.append(idx(n))

    G = arb_mat(k, k)
    mu = arb(0)
    for op in reversed(tape):
        if isinstance(op, int):
            scale(G, op, arb(0))
            continue
        i, j, m, x, y, q, d, a, z = op
        if m is not None:
            ge = col(G, m)
            db = -dot(ge, z)
            h = x * y[m, 0] - y * x[m, 0]
            dh = -dot(ge, h)
            scale(G, m, u)
        gx, gy = G * x, G * y
        f = dot(y, gx)
        if m is not None:
            da = q / d + f / d**2
            mix = (
                da * db
                + (dh - dot(x, ge) * dot(z, gy) + dot(y, ge) * dot(z, gx)) / d**2
            )
            moment = -(u**2) + u * (1 + u**2) * (da + db) - (1 + u**2) ** 2 * mix
            mu += ell * moment
        w = a / d
        e, b = basis[i], basis[j]
        G += wedge(gx * w, b) - wedge(gy * w, e) + wedge(e * (w - w * w * f), b)
    A = cells * ell
    upper = (A.cosh() + mu * A.sinh() / A).log()
    cap = 4 * abs(t) + 4 * abs(r) + 12 * v
    if cap < 1:
        alt = mu + ((4 * n - 6) * ell) ** 2 / (2 * (1 - cap))
        upper = min(upper, alt)
    if rows is not None:
        rows.append(base)
    return base + mu, base + upper


def pf(W, indices):
    if len(indices) == 2:
        return W[indices[0], indices[1]]
    i = indices[0]
    total = arb(0)
    for p in range(1, len(indices)):
        term = W[i, indices[p]] * pf(W, indices[1:p] + indices[p + 1 :])
        total += term if p % 2 else -term
    return total


def strip(n, t, u, X, Y):
    # Ordered endpoints around the strip, top left to right then bottom
    # right to left. Separate copies at a spin for each incident link.
    bonds = [(i, j) for i in range(n) for j in range(max(0, i - 1), min(n, i + 2))]
    m = len(bonds)
    order = sorted(bonds, key=lambda e: (e[1], e[0]), reverse=True)
    C = arb_mat(2 * m, 2 * m)
    top = [i for i, j in bonds]
    bottom = [j for i, j in order]
    for i, j in combinations(range(m), 2):
        a, b = top[i], top[j]
        c, d = bottom[i], bottom[j]
        C[i, j] = 1 if a == b else X[a, b]
        C[j, i] = -C[i, j]
        C[m + i, m + j] = 1 if c == d else Y[d, c]
        C[m + j, m + i] = -C[m + i, m + j]
    # Build I-C H by the two nonzero columns per edge.
    P = arb_mat(2 * m, 2 * m)
    vert = []
    for i, (a, b) in enumerate(bonds):
        j = m + order.index((a, b))
        w = t if a == b else u
        for k in range(2 * m):
            P[k, i] = w * C[k, j]
            P[k, j] = -w * C[k, i]
        P[i, i] += 1
        P[j, j] += 1
        if a == b:
            vert.append((i, j))
    ids = sorted(i for pair in vert for i in pair)
    rhs = arb_mat(2 * m, 2 * n, [C[k, i] for k in range(2 * m) for i in ids])
    V = P.solve(rhs)
    W = arb_mat(2 * n, 2 * n)
    for i, j in combinations(range(2 * n), 2):
        W[i, j] = (1 - t * t) * V[ids[i], j] + (t if i + j == 2 * n - 1 else 0)

    def moment(cols):
        return pf(W, sorted(cols) + [2 * n - 1 - k for k in sorted(cols, reverse=True)])

    faces = [{i, i + 1} for i in range(n - 1)]
    first = sum(moment(f) for f in faces)
    second = n - 1 + 2 * sum(moment(a ^ b) for a, b in combinations(faces, 2))
    return first, second - first * first


def tightened(n, t, r):
    rows = []
    lo, hi = solve(n, t, r, rows)
    ell = (4 * r.atanh()).cosh().log() / 4
    delta = ell.tanh()
    u = r * (1 - delta) / (1 - delta * r * r)
    total = var = arb(0)
    for idx in range(n // 2):
        j = n - 2 - idx
        first, variance = strip(n, t, u, rows[idx], rows[j])
        total += first * (1 if idx == j else 2)
        var += variance * (1 if idx == j else 2)
    mu = ell * total
    if not (rows[-1] + mu).overlaps(lo):
        raise ArithmeticError("mean check failed")
    V = (n - 1) * ell * ell * var
    bound = (n - 1) ** 2 * ell - mu
    new = lo + (1 + V * (bound.exp() - 1 - bound) / bound**2).log()
    if not lo < new:
        raise ArithmeticError("row enclosure failed")
    return lo, min(new, hi)


def prove(n, t, r, verbose=True, refine=False):
    bounds = []
    worst = 0
    for value in [r, -r]:
        lo, hi = tightened(n, t, value) if refine else solve(n, t, value)
        if verbose:
            print(n, "log limits", lo.str(18), hi.str(18), flush=True)
        gap = ((hi - lo) / 2).exp() - 1
        if not (lo < hi and gap < arb("1/100")):
            raise ArithmeticError("inconclusive partition bound")
        worst = max(worst, int((gap * 1000000).upper().ceil().unique_fmpz()))
        bounds.append((lo, hi))
    low = (bounds[0][0] - bounds[1][1]) / (4 * r.atanh())
    high = (bounds[0][1] - bounds[1][0]) / (4 * r.atanh())
    j = low.ceil().unique_fmpz()
    if verbose:
        print("Threshold for half the diagonal score", low.str(14), high.str(14))
    if j is not None and j - 1 < low and high < j:
        if verbose:
            print(
                "Exact sign decision for every configuration. Positive iff score >=",
                2 * j,
            )
        return worst, 2 * int(j)
    if verbose and not refine:
        print("First moment inconclusive. Rechecking with strip variances.")
        return prove(n, t, r, True, True)
    if verbose:
        print("No universal sign decision certified.")
    return worst, None


def pair(args):
    n, side, case = args
    # The ordered examples have substantially more interval dependency.
    initial = 512 if side < 2 else 512 * ((2 * n * n + 511) // 512)
    for prec in (initial, 2 * initial, 4 * initial):
        ctx.prec = prec
        t = [arb("9/50"), arb(2).sqrt() - 1, arb("31/50")][side]
        r = arb("1/125") if case == "weak" else arb(1) / (4 * (n - 1))
        try:
            error, cut = prove(n, t, r, False)
            final = cut
            if cut is None:
                _, final = prove(n, t, r, False, True)
        except ArithmeticError:
            continue
        return (*args, prec, error, cut, final)
    raise ArithmeticError(f"unresolved partition bracket for {args}")


def panel(workers):
    from multiprocessing import Pool

    inputs = [
        (n, i, family)
        for n in (39, 31, 23, 19, 15, 11, 7)
        for i in range(3)
        for family in ("scaled", "weak")
    ]
    with Pool(workers) as pool:
        out = []
        print("L side_index family bits max_error_ppm first_pass_score final_score")
        for result in pool.imap_unordered(pair, inputs):
            print(*result, flush=True)
            out.append(result)
    for group in ("scaled", "weak"):
        sub = [row for row in out if row[2] == group]
        print(
            group,
            "bounded partitions",
            2 * len(sub),
            "max ppm",
            max(r[4] for r in sub),
            "decisions",
            sum(r[5] is not None for r in sub),
            "after refinement",
            sum(r[6] is not None for r in sub),
        )


def challenge():
    # Frozen before running the refinement. See the selection protocol.
    ctx.prec = 512
    for n, inputs in [
        (9, [301, 302]),
        (13, [302, 306]),
        (17, [300, 302]),
        (21, [300, 303]),
    ]:
        for code in inputs:
            t = arb(code) / 1000
            r = arb(3) / (10 * (n - 1))
            _, first = prove(n, t, r, False)
            _, final = prove(n, t, r, False, True)
            print(n, code, first, final, flush=True)
            if first is not None or final is None:
                raise ArithmeticError("expected a decision only after refinement")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--challenge"]:
        challenge()
    elif sys.argv[1:2] == ["--panel"]:
        panel(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    else:
        n = int(sys.argv[1]) if len(sys.argv) > 1 else 32
        if n < 2:
            raise ValueError("L must be at least 2")
        ctx.prec = int(sys.argv[2]) if len(sys.argv) > 2 else 512
        prove(n, arb(2) / 5, arb(1) / (4 * (n - 1)))
