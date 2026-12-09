"""Count-law TV and heterogeneous mixture rates; Python standard library."""

from fractions import Fraction
from math import comb, fsum, log2, sqrt


def entropy(p):
    return -sum(x * log2(x) for x in (p, 1 - p) if x)


def channel_rates(q, a, b):
    mean = (1 - q) * a + q * b
    variance = (1 - q) * a * (1 - a) + q * b * (1 - b)
    noise = (1 - sqrt(1 - 4 * variance)) / 2
    quota = (mean - noise) / (1 - 2 * noise)
    original = entropy(mean) - (1 - q) * entropy(a) - q * entropy(b)
    optimal = entropy(mean) - entropy(noise)
    return mean, variance, noise, quota, original, optimal


def binomial(n, p):
    """Build from a mode to avoid underflow in the starting probability."""
    if p == 0:
        return [1.0] + [0.0] * n
    if p == 1:
        return [0.0] * n + [1.0]
    mode = min(n, int((n + 1) * p))
    weights = [0.0] * (n + 1)
    weights[mode] = 1.0
    for k in range(mode, n):
        weights[k + 1] = weights[k] * (n - k) / (k + 1) * (p / (1 - p))
    for k in range(mode, 0, -1):
        weights[k - 1] = weights[k] * k / (n - k + 1) * ((1 - p) / p)
    total = fsum(weights)
    return [x / total for x in weights]


def count_law(d, k, a, b, binom=binomial):
    low, high = binom(d - k, a), binom(k, b)
    law = [0] * (d + 1)
    for i, u in enumerate(low):
        if u:
            for j, z in enumerate(high):
                law[i + j] += u * z
    return law


def exact_binomial(n, p):
    return [comb(n, k) * p**k * (1 - p) ** (n - k) for k in range(n + 1)]


def tv(a, b):
    return sum(abs(u - v) for u, v in zip(a, b)) / 2


def experiment(q, a, b, dims):
    p, v, e, replacement, orig, opt = channel_rates(q, a, b)
    print(f"p={p:.8f} v={v:.8f} replacement e={e:.8f} q={replacement:.8f}")
    print(
        f"original {orig:.9f} optimal {opt:.9f} difference {orig - opt:.9f} bits/coordinate"
    )
    assert orig > opt
    for d in dims:
        k = round(d * q)
        mean_per_site = a + (k / d) * (b - a)
        new_k = round(d * (mean_per_site - e) / (1 - 2 * e))
        original_counts = count_law(d, k, a, b)
        replacement_counts = count_law(d, new_k, e, 1 - e)
        assert abs(fsum(original_counts) - 1) < 1e-12
        assert abs(fsum(replacement_counts) - 1) < 1e-12
        print(f"{d:5} {k:5} {new_k:5} TV {tv(original_counts, replacement_counts):.9f}")


def original_support_bound(d, k, count_probabilities, templates):
    """Mass that falls outside the union of all retained-template supports."""
    bound = Fraction(0)
    for weight in range(k + 1):
        fraction_covered = Fraction(templates * comb(k, weight), comb(d, weight))
        bound += count_probabilities[weight] * max(0, 1 - fraction_covered)
    return bound


def template_comparison(d, k, replacement_k, original_budget):
    target = count_law(d, k, Fraction(0), Fraction(1, 2), exact_binomial)
    model = count_law(
        d, replacement_k, Fraction(1, 10), Fraction(9, 10), exact_binomial
    )
    model_error = tv(target, model)
    lower = original_support_bound(d, k, target, original_budget)
    assert model_error < lower
    print(
        f"{d} items: {comb(d, replacement_k)} replacement templates TV {float(model_error):.9f}; "
        f"{original_budget} original templates TV at least {float(lower):.9f}"
    )
    return target


if __name__ == "__main__":
    experiment(9 / 25, 0, 0.5, [50, 200, 800, 3200, 3221])
    experiment(7 / 16, 0.1, 0.5, [16, 64, 256, 1024, 4096])
    # All complete-vector probabilities within one weight class coincide.
    # This rational check compares the exact layer-sum and the floating recurrence.
    direct = count_law(50, 18, Fraction(0), Fraction(1, 2), exact_binomial)
    replacement = count_law(50, 5, Fraction(1, 10), Fraction(9, 10), exact_binomial)
    exact = tv(direct, replacement)
    assert abs(float(exact) - 0.039249898) < 1e-9
    assert (
        abs(float(exact) - tv(count_law(50, 18, 0, 0.5), count_law(50, 5, 0.1, 0.9)))
        < 1e-14
    )
    print("Exact rational TV for first row:", exact)
    template_comparison(20, 7, 2, 190)
    target = template_comparison(50, 18, 5, 10_000_000)
    coin_error = tv(target, exact_binomial(50, Fraction(9, 50)))
    lower = original_support_bound(50, 18, target, 1_000_000)
    assert coin_error < lower
    print(
        f"One independent product TV {float(coin_error):.9f}; one million original templates TV at least {float(lower):.9f}"
    )
