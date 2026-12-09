"""Exact fixed-quota control. Run with standard Python, no dependencies."""

from fractions import Fraction
from math import comb, erf, log, sqrt


def signed_weights(dimension, quota):
    """Apply the quota law's moment functional to each Lagrange basis polynomial."""
    nodes = [Fraction(i, dimension) for i in range(dimension + 1)]
    moments = [
        Fraction(comb(quota, j), comb(dimension, j)) for j in range(dimension + 1)
    ]
    weights = []
    for node in nodes:
        coefficients = [Fraction(1)]
        for other in nodes:
            if other == node:
                continue
            updated = [Fraction(0)] * (len(coefficients) + 1)
            for j, coefficient in enumerate(coefficients):
                updated[j] -= coefficient * other / (node - other)
                updated[j + 1] += coefficient / (node - other)
            coefficients = updated
        weights.append(sum(c * m for c, m in zip(coefficients, moments)))
    return list(zip(nodes, weights))


def noisy_cell(dimension, quota, weight, error):
    """Direct averaging over clean subsets, grouped by overlap with the output."""
    total = 0
    for overlap in range(max(0, quota + weight - dimension), min(quota, weight) + 1):
        distance = quota + weight - 2 * overlap
        choices = comb(weight, overlap) * comb(dimension - weight, quota - overlap)
        total += choices * error**distance * (1 - error) ** (dimension - distance)
    return total / comb(dimension, quota)


def sequential_probability(dimension, quota, word):
    probability = Fraction(1)
    needed = quota
    for i in range(dimension):
        remaining = dimension - i
        take = (word >> i) & 1
        matching = needed if take else remaining - needed
        if not matching:
            return Fraction(0)
        probability *= Fraction(matching, remaining)
        needed -= take
    return probability


def run(dimension=12, quota=6, error=Fraction(1, 100)):
    terms = signed_weights(dimension, quota)
    atom_count = comb(dimension, quota)
    law = [noisy_cell(dimension, quota, w, error) for w in range(dimension + 1)]
    assert all(p > 0 for p in law)
    assert sum(comb(dimension, w) * p for w, p in enumerate(law)) == 1
    for w, target in enumerate(law):
        mixed = Fraction(0)
        for p, coefficient in terms:
            observed = error + (1 - 2 * error) * p
            mixed += coefficient * observed**w * (1 - observed) ** (dimension - w)
        assert mixed == target
    modes = 0
    for word in range(1 << dimension):
        w = word.bit_count()
        clean_probability = Fraction(int(w == quota), atom_count)
        assert sequential_probability(dimension, quota, word) == clean_probability
        if law[w] > sum(law[(word ^ (1 << i)).bit_count()] for i in range(dimension)):
            modes += 1
    assert modes == atom_count
    neighbors = quota * law[quota - 1] + (dimension - quota) * law[quota + 1]
    layer_mass = atom_count * law[quota]
    r = sum(coefficient != 0 for _, coefficient in terms)
    tv_lower = (2 * layer_mass - 1 - r * law[quota]) / 2
    chebyshev_witness = sum(
        (-1) ** (dimension - w) * comb(2 * dimension, 2 * w) * law[w]
        for w in range(dimension + 1)
    )
    print(
        f"{dimension} bits, quota {quota}, flip {error}, full support {1 << dimension}"
    )
    print(
        f"strong modes {modes}, signed components {r}, mode/neighbor sum {float(law[quota] / neighbors):.9f}"
    )
    print(f"signed weight l1 {float(sum(abs(x) for _, x in terms)):.6f}")
    print(
        f"lower bound on l1 for every signed iid dictionary: {float(abs(chebyshev_witness)):.6f}"
    )
    print(
        f"quota-layer mass {float(layer_mass):.9f}, TV lower for {r} positive products {float(tv_lower):.9f}"
    )


def fair_coin_control(error=Fraction(1, 100)):
    """Exact count distributions. One pair is one true positive and one true negative."""
    u = error * (1 - error)
    denominator = u.denominator
    pair = [u.numerator, denominator - 2 * u.numerator, u.numerator]
    counts = [1]
    for d in range(2, 513, 2):
        new_counts = [0] * (len(counts) + 2)
        for i, count in enumerate(counts):
            for j, multiplier in enumerate(pair):
                new_counts[i + j] += count * multiplier
        counts = new_counts
        if d in (12, 32, 64, 128, 256, 512):
            total = denominator ** (d // 2)
            assert sum(counts) == total
            difference = [
                cell * (1 << d) - total * comb(d, w) for w, cell in enumerate(counts)
            ]
            positive = [w for w, value in enumerate(difference) if value > 0]
            assert positive == list(range(positive[0], positive[-1] + 1))
            tv = Fraction(sum(abs(value) for value in difference), 2 * total * (1 << d))
            print(f"fair-coin TV, {d} bits: {float(tv):.9f}")
    broad = 0.25
    narrow = float(u)
    half_width = sqrt(log(broad / narrow) / (1 / narrow - 1 / broad))
    limiting_tv = erf(half_width / sqrt(2 * narrow)) - erf(half_width / sqrt(2 * broad))
    print(f"asymptotic optimal TV with subexponential components: {limiting_tv:.9f}")


if __name__ == "__main__":
    run()
    run(8, 2, Fraction(1, 100))
    fair_coin_control()
