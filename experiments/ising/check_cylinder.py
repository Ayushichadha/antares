"""Independent transfer controls for cylinder.cpp. Requires NumPy."""

import os
import sys
from math import atanh, cosh, log
from pathlib import Path
from subprocess import check_output

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


def exact(n, t, r):
    """All spin rows, propagating raw moments along with the reference mass."""
    x = 1.0 - 2 * (np.arange(2**n)[:, None] >> np.arange(n) & 1)
    v = x[:, :-1] * x[:, 1:]
    row = np.prod(1 + t * v, axis=1) / 2**n
    ab = row[:, None] + np.zeros((len(x), len(x)))
    for j in range(n):
        ab *= 1 + t * x[:, j, None] * x[None, :, j]
        if j:
            ab *= 1 + r * x[:, j, None] * x[None, :, j - 1]
            ab *= 1 + r * x[:, j - 1, None] * x[None, :, j]
    s = log(cosh(4 * atanh(r))) / 4 * (v @ v.T)
    g = ab * np.exp(-s)
    p, ref, m, q = row, row, row * 0, row * 0
    for _ in range(n - 1):
        p = ab @ p
        q = g @ q + 2 * (g * s) @ m + (g * s**2) @ ref
        m = g @ m + (g * s) @ ref
        ref = g @ ref
    mu = m.sum() / ref.sum()
    return log(p.sum()), np.array([log(ref.sum()), mu, q.sum() / ref.sum() - mu**2])


if __name__ == "__main__":
    worst, count = np.zeros(3), 0
    program = (
        Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd() / "cylinder"
    )
    for n in [3, 4, 5, 6, 7, 8, 9]:
        for t, r in [
            (0.18, 0.0),
            (0.18, -0.04),
            (-0.37, 0.04),
            (0.62, 0.04),
            (2**0.5 - 1, -0.04),
            (0.4, -0.08),
            (0.55, 0.16),
            (0.55, -0.32),
            (0.25, 0.32),
            (0.0, 0.04),
        ]:
            z, expected = exact(n, t, r)
            for d in range(4, min(n + 1, 8) + 1, 2):
                line = check_output([program, *map(str, [n, t, r, d, 1])])
                values = np.fromstring(line, sep=" ")
                assert len(values) == 12
                worst = np.maximum(worst, abs(values[:3] - expected))
                assert max(worst) < 1e-9
                for j in [3, 5, 7, 9]:
                    assert values[j] - 1e-9 <= z <= values[j + 1] + 1e-9
                assert values[3] <= values[5] + 1e-9 <= values[7] + 2e-9
                assert values[4] >= values[6] - 1e-9 >= values[8] - 2e-9
                count += 1
    print(count, "checks. Largest absolute errors in log Z_G, mean, variance", worst)
