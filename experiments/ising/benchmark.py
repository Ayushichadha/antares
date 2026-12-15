"""CPU checks of the open-boundary weak-diagonal Ising approximation."""

import argparse
import csv
import os
import subprocess
from math import atanh, ceil, expm1, log, sqrt
from pathlib import Path
from statistics import median

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def call(program, *args, data=None):
    result = subprocess.run(
        [str(BIN / program), *map(str, args)],
        input=data,
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    )
    return [list(map(float, r.split())) for r in result.stdout.splitlines()]


def general(n, weights):
    inputs = " ".join(str(x) for table in weights for x in table.flat)
    return call("sweep", n, "grid", "-", 1, data=inputs)[0][:3]


def dense(n, weights):
    """Direct transfer between entire rows. No spin symmetries or Pfaffians."""
    hor, vert, slash, back = weights
    bits = 2 * ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1) - 1
    rows = np.prod(1 + hor[:, None, :] * (bits[:, 1:] * bits[:, :-1]), axis=2) / len(
        bits
    )
    state = rows[0]
    for y in range(n - 1):
        tr = np.ones((len(bits), len(bits)))
        for i in range(n):
            tr *= 1 + vert[y, i] * bits[:, i, None] * bits[:, i]
            if i + 1 < n:
                tr *= 1 + slash[y, i] * bits[:, i + 1, None] * bits[:, i]
                tr *= 1 + back[y, i] * bits[:, i, None] * bits[:, i + 1]
        state = rows[y + 1] * (state @ tr)
    return log(state.sum())


def disorder():
    rng = np.random.default_rng(260915)
    errors = []
    for n in range(3, 10):
        c = 0.3 / (n - 1)
        for j in range(14):
            w = [
                rng.uniform(-0.65, 0.65, (n, n - 1)),
                rng.uniform(-0.65, 0.65, (n - 1, n)),
                rng.uniform(-c, c, (n - 1, n - 1)),
                rng.uniform(-c, c, (n - 1, n - 1)),
            ]
            if j == 12:
                w[2].fill(0)
            if j == 13:
                w[2][::2] = 0
                w[3][1::2] = 0
            ref = dense(n, w)
            raw, lo, hi = general(n, w)
            assert lo - 1e-9 <= ref <= hi + 1e-9
            if j >= 12:
                assert max(abs(a - ref) for a in (raw, lo, hi)) < 1e-9
            else:
                errors.append(abs(expm1((lo + hi) / 2 - ref)))
    print(
        "Disordered checks",
        len(errors),
        "plus 14 single-diagonal controls, worst relative midpoint error",
        max(errors),
    )


def panel(n, t, r):
    raw, lo, hi, _ = call("sweep", n, t, r, 1)[0]
    exact = call("transfer", n, t, r, 1)[0][0] if n <= 19 else None
    # On a homogeneous square both opposite single-diagonal layouts have the
    # same partition by reflection, hence only one call is necessary.
    switched = call("sweep", n, t, 2 * r / (1 + r * r), 1, 0)[0][0]
    m6 = call("boundary", n, t, r, 6, 1, 0)[0][0]
    m12, ml, mh, _ = call("boundary", n, t, r, 12, 1, 1)[0]
    m24 = call("boundary", n, t, r, 24, 1, 0)[0][0]
    if exact is not None:
        assert lo - 1.0e-8 <= exact <= hi + 1.0e-8
        assert ml - 1.0e-8 <= exact <= mh + 1.0e-8
    assert max(lo, ml) <= min(hi, mh) + 1.0e-8
    jensen = switched + (n - 1) ** 2 * log(1 + r * r)
    if exact is not None:
        assert jensen >= exact - 1e-8
    return {
        "L": n,
        "t": t,
        "r": r,
        "exact": exact,
        "raw": raw,
        "switched": switched,
        "planar_upper": jensen,
        "lower": lo,
        "upper": hi,
        "mid": (lo + hi) / 2,
        "m6": m6,
        "m12": m12,
        "m24": m24,
        "mps_low": ml,
        "mps_high": mh,
    }


def summary(data):
    known = [a for a in data if a["exact"] is not None]
    rates = [expm1((a["upper"] - a["lower"]) / 2) for a in data]
    print(
        "Relative midpoint bound ≤1%",
        sum(x <= 0.01 for x in rates),
        "/",
        len(data),
        "max",
        max(rates),
        "MPS bounded",
        sum(expm1((a["mps_high"] - a["mps_low"]) / 2) <= 0.01 for a in data),
    )
    for key in ["switched", "planar_upper", "raw", "lower", "mid", "m6", "m12", "m24"]:
        errs = [abs(expm1(a[key] - a["exact"])) for a in known]
        print(
            key, "≤1%", sum(x <= 0.01 for x in errs), "/", len(known), "max", max(errs)
        )
    resolved = 0
    for pos, neg in zip(data[::2], data[1::2]):
        assert pos["r"] == -neg["r"] > 0
        step = 4 * atanh(pos["r"])
        lower = (pos["lower"] - neg["upper"]) / step
        upper = (pos["upper"] - neg["lower"]) / step
        if ceil(lower) - 1 < lower <= upper < ceil(lower):
            resolved += 1
            if pos["exact"] is not None:
                assert ceil(lower) == ceil((pos["exact"] - neg["exact"]) / step)
    print("All-observation sign decisions", resolved, "/", len(data) // 2)
    larger = [a for a in data if a["exact"] is None]
    print(
        "Largest mid vs bond 24 discrepancy at L>19",
        max(abs(expm1(a["mid"] - a["m24"])) for a in larger),
    )


def cases():
    data = []
    for regime, value in [("scaled", None), ("weak", 0.008), ("stress", 0.04)]:
        subset = []
        for n in [7, 11, 15, 19, 23, 31, 39]:
            for t in (0.18, sqrt(2) - 1, 0.62):
                for sign in (1, -1):
                    r = sign * (value if value else 0.25 / (n - 1))
                    item = panel(n, t, r)
                    item["family"] = regime
                    subset.append(item)
        print(regime)
        summary(subset)
        data += subset
        write("cases", data)


def write(name, rows):
    with (OUT / (name + ".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def timings():
    rows = []
    for n in (12, 16, 20, 24, 32, 48):
        t = 0.4
        r = 0.25 / (n - 1)
        row = {"L": n}
        for method in (
            "sweep",
            "transfer",
            "raw6",
            "raw12",
            "bound6",
            "bound8",
            "bound10",
            "bound12",
        ):
            if method == "transfer" and n > 20:
                continue
            if method in ("sweep", "transfer"):
                times = [x[-1] for x in call(method, n, t, r, 5)]
            else:
                check = int(method.startswith("bound"))
                chi = int(method[5:] if check else method[3:])
                reps = call("boundary", n, t, r, chi, 5, check)
                times = [x[-1] for x in reps]
                if check:
                    row[method + "_rel"] = expm1((reps[0][2] - reps[0][1]) / 2)
            row[method] = median(times) * 1000
        print(row, flush=True)
        rows.append(row)
    write("timings", rows)


def strong():
    """Reproduce square stress controls, including expensive Gaussian variances."""
    from itertools import product

    rows = []
    stress = product(
        [7, 11, 15, 19, 23, 31, 39], [0.18, sqrt(2) - 1, 0.62], [-0.04, 0.04]
    )
    harder = product(
        [8, 12, 16, 20, 24, 32, 40, 48],
        [0.25, 0.4, 0.55],
        [-0.08, 0.08, -0.16, 0.16, -0.32, 0.32],
    )
    for panel, grid in (("stress", stress), ("harder", harder)):
        for n, t, r in grid:
            exact = call("transfer", n, t, r, 1)[0][0] if n <= 20 else None

            def record(method, lo, hi, panel=panel, n=n, t=t, r=r, exact=exact):
                if exact is not None and not lo - 1e-8 <= exact <= hi + 1e-8:
                    raise ArithmeticError((method, n, t, r, lo, exact, hi))
                rows.append(
                    {
                        "panel": panel,
                        "L": n,
                        "t": t,
                        "r": r,
                        "method": method,
                        "low": lo,
                        "high": hi,
                        "exact": exact,
                        "passed": hi - lo <= 2 * log(1.01),
                    }
                )

            if panel == "stress" or n <= 20:
                values = call("cylinder", n, t, r, 8, 1)[0]
                for j, label in enumerate(("moment", "plain", "even", "strip")):
                    record(label, *values[3 + 2 * j : 5 + 2 * j])
            for q, mode, chi in [
                (6, 1, 12),
                (6, 2, 12),
                (6, 2, 16),
                (6, 3, 6),
                (6, 3, 8),
                (12, 2, 12),
                (12, 2, 16),
                (12, 3, 8),
                (12, 3, 12),
                (12, 4, 6),
            ]:
                if panel == "stress" and q == 12:
                    continue
                _, lo, hi, _ = call("boundary", n, t, r, chi, 1, mode, "-", q)[0]
                record(f"mode{mode}-q{q}-chi{chi}", lo, hi)
        for label in sorted({a["method"] for a in rows if a["panel"] == panel}):
            passed = [
                a["passed"]
                for a in rows
                if a["panel"] == panel and a["method"] == label
            ]
            print(panel, label, sum(passed), "/", len(passed), flush=True)
    write("strong", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--mode", choices=["checks", "timings", "all", "strong"], default="all"
    )
    args = parser.parse_args()
    BIN = args.binaries.resolve()
    OUT = args.output
    OUT.mkdir(exist_ok=True, parents=True)
    if args.mode == "strong":
        strong()
        raise SystemExit
    if args.mode != "timings":
        disorder()
        cases()
    if args.mode != "checks":
        timings()
