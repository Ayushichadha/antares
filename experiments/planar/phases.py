"""Prove elementary inequalities and bracket the noisy square phase transitions.

Fixed-point intervals use integers throughout. Run with standard Python 3.10+.
"""

from fractions import Fraction
from math import isqrt

SCALE = 10**48


def ceil_ratio(x, y):
    return -(-x // y)


class Interval:
    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    def __str__(self):
        return f"[{self.lo / SCALE:.15f}, {self.hi / SCALE:.15f}]"

    def __add__(self, other):
        b = interval(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        b = interval(other)
        products = [x * y for x in [self.lo, self.hi] for y in [b.lo, b.hi]]
        return Interval(min(products) // SCALE, ceil_ratio(max(products), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        assert b.lo > 0
        return self * Interval(SCALE**2 // b.hi, ceil_ratio(SCALE**2, b.lo))

    def __rtruediv__(self, other):
        return interval(other) / self

    def __lt__(self, other):
        return self.hi < interval(other).lo


def interval(value):
    if isinstance(value, Interval):
        return value
    assert isinstance(value, (str, int))
    v = Fraction(value) * SCALE
    assert v.denominator == 1
    return Interval(v.numerator, v.numerator)


def span(low, high):
    return Interval(interval(low).lo, interval(high).hi)


def sqrt(x):
    x = interval(x)
    return Interval(isqrt(x.lo * SCALE), isqrt(x.hi * SCALE) + 1)


def log(x):
    x = interval(x)
    assert x.lo > 0
    y = (x - 1) / (x + 1)
    y2 = y * y
    assert y2.hi < SCALE
    term = y
    total = interval(0)
    for j in range(320):
        total += term / (2 * j + 1)
        term *= y2
    tail = interval(1) / (1 - y2) * term / 641
    bound = max(abs(tail.lo), abs(tail.hi))
    return 2 * (total + Interval(-bound, bound))


def exp(x):
    x = interval(x)
    assert x.lo >= 0 and x.hi <= 4 * SCALE
    term = total = interval(1)
    for j in range(1, 80):
        term = term * x / j
        total += term
    # First omitted term <= (4/80) times preceding. All later ratios <= 4/80.
    return total + Interval(0, ceil_ratio(term.hi, 19))


def tanh(x):
    t = exp(2 * x)
    return (t - 1) / (t + 1)


def logcosh(x):
    return log((exp(2 * x) + 1) / 2) - x


def atanh(x):
    return log((1 + x) / (1 - x)) / 2


def deficit(x):
    return x * atanh(x) + log(1 - x * x) / 2


def params(z):
    joint = atanh(z) / z
    score = joint * z * z - 2 * deficit(z)
    e = exp(score)
    linear = log(e + sqrt(e * e - 1))
    return linear, joint


def difference(v, linear, joint):
    return (
        logcosh(linear + joint * v)
        + linear * v
        - 2 * deficit(sqrt(v))
        - logcosh(linear)
    )


def derivative(v, linear, joint):
    return joint * tanh(linear + joint * v) + linear - atanh(sqrt(v)) / sqrt(v)


def boundary_check():
    linear, joint = interval(".5"), interval(".9722")
    v = interval(".462")
    assert v < tanh(linear)
    assert interval(".000034") < difference(v, linear, joint)
    assert interval(".012") < derivative(interval(".4"), linear, joint)
    assert derivative(v, linear, joint) < interval("-.00016")
    assert log(2) < interval(".7")
    assert interval(".09") < logcosh(linear)


def triple_point():
    z_low, z_high = (
        interval(".7024098748414999857928"),
        interval(".7024098748414999857930"),
    )
    v_low, v_high = interval(".669794811651091410"), interval(".669794811651091420")
    v_mid = (v_low + v_high) / 2
    linear, joint = params(span(z_low, z_high))
    assert linear < interval(".5")
    assert derivative(v_low, linear, joint).lo > 0
    assert derivative(v_high, linear, joint).hi < 0
    # The sole interior local maximum is in [v_low, v_high]. Bound the
    # difference between that maximum and the midpoint at the lower z.
    slope = derivative(span(v_low, v_high), linear, joint)
    error = Interval(0, max(abs(slope.lo), abs(slope.hi))) * (v_high - v_low)
    assert (difference(v_mid, *params(z_low)) + error).hi < 0
    assert difference(v_mid, *params(z_high)).lo > 0
    return span(z_low, z_high), span(v_low, v_high)


def phase_points(z, v):
    linear, joint = params(z)
    a = tanh(linear)
    u = tanh(linear + joint * v)
    b, c, w = u + v, u * v, z * z
    assert a < v < u
    assert w < c
    slope = (b - a) / c
    assert (slope * w - a).lo > 0
    r0 = a / (1 + sqrt(1 + a * a / w))
    r1 = (1 - sqrt(1 - a * slope)) / slope
    r2 = (1 + sqrt(1 - a * slope)) / slope
    off = (c - w) / b
    r3 = off + sqrt(off * off + w)
    assert interval(0) < r0 < r1 < r2 < r3 < interval(1)
    return [r0, r1, r2, r3]


if __name__ == "__main__":
    boundary_check()
    z, v = triple_point()
    print("Triple point", z, v)
    bounds = [".167531429879", ".233838717089", ".739088161006", ".747377325214"]
    for i, (r, low) in enumerate(zip(phase_points(z, v), bounds)):
        print(f"r{i}", r)
        assert interval(low) < r < interval(low) + interval("0.000000000001")
