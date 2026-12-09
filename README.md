# Antares

Antares studies exact tensor constructions and the limits of geometric tests for matrix multiplication. Each result has a proof or experiment and a CPU-only Python verifier.

- **Four-site rewiring.** Two inputs can generate two independent six-valued labels at opposite sites using signed maps. Nonnegative maps reach at most four labels. At six, their exact best total variation distance is 5/18 and their best excess log loss is 5/6 bit per observation. Seven with unrestricted maps remains open. [Probability bounds](experiments/four-site/probability.md) · [Construction and rates](experiments/four-site/routing.md) · [Exact finite obstructions](experiments/four-site/capacity.md)
- **Planar pairings.** A common branch-count rule predicts where cancellation saves resources across different wirings. At eight ports a connected example takes 16 nonnegative branches and at most eight signed branches. The best eight-branch nonnegative model loses one extra bit per observation. [Proof and exhaustive checks](experiments/planar/README.md)
- **Noisy fixed-quota selection.** Choosing six of twelve items with 1% recording noise requires exactly 924 components in a flat mixture of independent-bit models. Thirteen signed terms suffice. A count-aware sequential sampler is exact. [Scaling law and controls](experiments/quota/README.md)
- **Three independent wires.** For integer widths $x\ge y\ge z$, the asymptotic rank is $x+y+1$ except at $(2,2,2)$, conditional on the released multiplication exponents. The first three binary powers require exactly 6, 36 and 210 bilinear multiplications. The fourth requires between 1,176 and 1,224. [Derivation and verifier](experiments/three-wire/report.md)
- **Search benchmark.** In 21 repairs of Strassen’s formula over the two-element field, rank checks rejected every dead end. Direct lookup finished faster. [Measurements and code](experiments/search/README.md)

Run from the repository root with standard Python 3.10 or later.

```sh
python experiments/four-site/capacity.py
python experiments/four-site/routing.py
python experiments/four-site/probability.py
python experiments/three-wire/check.py
python experiments/search/pilot.py
```
