# Antares

Antares studies exact tensor constructions and the limits of geometric tests for matrix multiplication. Each result has a proof or experiment and a CPU-only Python verifier.

- **Four-site rewiring.** At width three, every Euclidean placement accepts a proposed conversion with two horizontal branches. The exact construction needs three. At larger widths the geometric test can undercount the cost by a factor approaching two. [Proof, construction and verifier](experiments/four-site/capacity.md)
- **Three independent wires.** The first three tensor powers of the binary example require exactly 6, 36 and 210 scalar products. The recent matrix multiplication exponents also give an asymptotic rate of about 5.045 per tensor factor. [Derivation and verifier](experiments/three-wire/report.md)
- **Search benchmark.** In 21 repairs of Strassen’s formula over the two-element field, rank checks rejected every dead end. Direct lookup finished faster. [Measurements and code](experiments/search/README.md)

Run from the repository root with standard Python 3.10 or later.

```sh
python experiments/four-site/capacity.py
python experiments/three-wire/check.py
python experiments/search/pilot.py
```
