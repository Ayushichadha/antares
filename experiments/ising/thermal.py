"""Enclose thermal observables on the open diamond of Zheng et al., Fig. 1."""

import os
import subprocess
import sys
import tempfile
from time import perf_counter

from replay import arb, ctx, ppb, verify

# L, bond cap, trace power, inverse-temperature increments for the two regimes.
CASES = [
    (12, 12, 10, "0.03", "0.007"),
    (24, 16, 10, "0.025", "0.006"),
    (48, 24, 12, "0.017", "0.004"),
]


def physical(binary, path, size, chi, q, g, beta):
    t, r = beta.tanh(), -(g * beta).tanh()
    subprocess.run(
        [
            binary,
            str(size),
            str(float(t)),
            str(float(r)),
            str(chi),
            "1",
            "6",
            path,
            str(q),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    lo, hi = verify(path, t, r, q, diamond=True, length=size)
    shift = (
        (size**2 // 2) * arb(2).log()
        + (size - 1) ** 2 * beta.cosh().log()
        + size * (size - 2) * (g * beta).cosh().log()
    )
    return (lo + shift).lower(), (hi + shift).upper()


def thermal(logs, h, beta, spins, dt):
    """logs[j] encloses physical log Z at beta+j*h. All energies here are extensive."""
    lo, hi = logs[0]
    # c can be arbitrary. This choice approximately balances the two tails.
    c = (sum(logs[-1]) - sum(logs[1])) / (4 * h)

    def moment(j):
        a, b = logs[-j]
        return ((a - hi - j * h * c).exp().lower(), (b - lo - j * h * c).exp().upper())

    p, q = moment(1), moment(-1)
    u, v = moment(2), moment(-2)
    # Cubic interpolation inequalities for the first moment.
    low = (c + (6 * p[0] - 2 * q[1] - u[1] - 3) / (6 * h)).lower()
    high = (c + (2 * p[1] - 6 * q[0] + v[1] + 3) / (6 * h)).upper()
    if not low < high:
        raise ArithmeticError("could not enclose energy")
    # y=cosh(h*(H-c))-1. Bound E[y] from both sides and E[y^2] from above.
    a = ((p[0] + q[0]) / 2 - 1).lower()
    b = ((p[1] + q[1]) / 2 - 1).upper()
    d = ((u[1] + v[1] - 2) / 4 - 2 * a).upper()
    if not (a > 0 and d > 0):
        raise ArithmeticError("unresolved moments")

    def f(y):
        return (1 + y).acosh() ** 2

    # Jensen under the y-weighted and original laws, respectively.
    m = d / a
    bias = max(abs(low - c).upper(), abs(high - c).upper())
    lower = beta**2 * (a * f(m) / (m * h**2) - bias**2)
    upper = beta**2 * f(b) / h**2
    if not lower < upper:
        raise ArithmeticError("could not enclose specific heat")
    # Uniform bound for all temperatures in [T-dT,T+dT].
    # With x=h(H-c), the changed Gibbs law is tilted by exp(s*x), |s|<=a0.
    temp = 1 / beta
    a0 = (1 / (temp - dt) - beta) / h
    if not 0 < a0 < 1:
        raise ArithmeticError("temperature range exceeds moment step")
    ex = bias * h
    second = f(b)
    shift1 = a0 * (second * (d + 2 * b)).sqrt() + a0**2 * (second * d).sqrt()
    shift2 = 2 * (a0 * (d * (d + 2 * b)).sqrt() + a0**2 * d)
    den_low = 1 - a0 * ex
    den_high = 1 + a0 * ex + 2 * a0**2 * b
    if not den_low > 0:
        raise ArithmeticError("could not bound tilt normalization")
    var_min = (a * f(m) / m - shift2) / den_high - ((ex + shift1) / den_low) ** 2
    var_max = (second + shift2) / den_low
    heat_low = var_min / ((temp + dt) * h) ** 2
    heat_high = var_max / ((temp - dt) * h) ** 2
    if not 0 < heat_low or not heat_low < heat_high:
        raise ArithmeticError("unresolved temperature interval")
    return [x / spins for x in (low, high, lower, upper, heat_low, heat_high)]


def outward(x, sign):
    places = 10**10
    z = sign * int((sign * x * places).upper().ceil().unique_fmpz())
    a, b = divmod(abs(z), places)
    return ("-" if z < 0 else "") + f"{a}.{b:010d}"


def measure(binary, size, chi, q, ratio, temperature, increment):
    started = perf_counter()
    g, beta = arb(ratio), 1 / arb(temperature)
    h = arb(increment)
    dt = arb("0.00005" if ratio == "0.55" else "0.0005")
    spins = size**2 // 2
    with tempfile.TemporaryDirectory() as root:
        path = os.path.join(root, "path.txt")

        def solve(offset):
            return physical(binary, path, size, chi, q, g, beta + offset)

        logs = {j: solve(j * h) for j in (0, -2, -1, 1, 2)}
    lo, hi = logs[0]
    a, b, u, v, wl, wh = thermal(logs, h, beta, spins, dt)
    print(
        size,
        ratio,
        temperature,
        chi,
        q,
        increment,
        outward(lo, -1),
        outward(hi, 1),
        ppb(lo, hi),
        outward(a, -1),
        outward(b, 1),
        outward(u, -1),
        outward(v, 1),
        outward(wl, -1),
        outward(wh, 1),
        round(perf_counter() - started, 3),
        sep=",",
        flush=True,
    )

    return wl.lower(), wh.upper()


def partition64(binary):
    # Only the central partition. The two regimes use different budgets.
    ctx.prec = 224
    for chi, q, ratio, temp in [(28, 14, "0.55", "0.7713"), (24, 12, "1", "2.083")]:
        with tempfile.TemporaryDirectory() as root:
            path = os.path.join(root, "path.txt")
            lo, hi = physical(binary, path, 64, chi, q, arb(ratio), 1 / arb(temp))
        print(
            ratio,
            temp,
            chi,
            q,
            outward(lo, -1),
            outward(hi, 1),
            ppb(lo, hi),
            flush=True,
        )


if __name__ == "__main__":
    ctx.prec = 192
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    if len(sys.argv) < 2 or any(
        size not in {"12", "24", "48", "64"} for size in sys.argv[2:]
    ):
        sys.exit("Usage: python thermal.py /path/to/boundary [12 24 48] or 64 alone")
    if "64" in sys.argv[2:]:
        if len(sys.argv) != 3:
            sys.exit("Request the size-64 partition check separately")
        partition64(sys.argv[1])
        sys.exit(0)
    print(
        "L,g,T,chi,q,h,log_low,log_high,ppb,energy_low,energy_high,heat_low,heat_high,window_low,window_high,seconds",
        flush=True,
    )
    first, second = [], []
    for size, chi, q, h1, h2 in CASES:
        if len(sys.argv) > 2 and str(size) not in sys.argv[2:]:
            continue
        first.append(measure(sys.argv[1], size, chi, q, "0.55", "0.7713", h1))
        second.append(measure(sys.argv[1], size, chi, q, "1", "2.083", h2))
    if len(first) == 3:
        for windows, sign in [(first, 1), (second, -1)]:
            x, y, z = windows
            if not (0 < x[0] and x[1] < y[0] and y[1] < z[0]):
                raise ArithmeticError("growth unresolved")
            # Compare ratios without dividing by potentially small bounds.
            delta = x[0] * z[0] - y[1] ** 2 if sign == 1 else y[0] ** 2 - x[1] * z[1]
            if not delta > 0:
                raise ArithmeticError("ratio comparison unresolved")
        print("Verified opposite changes in successive growth factors", file=sys.stderr)
