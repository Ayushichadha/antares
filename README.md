# Antares

Antares studies exact tensor constructions and the limits of geometric tests for matrix multiplication. Each result has a proof or experiment and a CPU-only Python verifier.

- **Four-site rewiring.** Two inputs produce a crossed pair of width six with signed maps. The exact nonnegative maximum is four. Even the best nonnegative approximation to width six has squared overlap only 7/12. At large powers, nonnegative maps reach 0.883989 ternary outputs per input. Signed maps exceed that ceiling in an explicit 26-input construction and have limiting rate one. [Cancellation and constructions](experiments/four-site/routing.md) · [Unrestricted rate and finite obstruction](experiments/four-site/capacity.md)
- **Three independent wires.** For integer widths $x\ge y\ge z$, the asymptotic rank is $x+y+1$ except at $(2,2,2)$, conditional on the released multiplication exponents. The first three binary powers require exactly 6, 36 and 210 bilinear multiplications. The fourth requires between 1,176 and 1,224. [Derivation and verifier](experiments/three-wire/report.md)
- **Search benchmark.** In 21 repairs of Strassen’s formula over the two-element field, rank checks rejected every dead end. Direct lookup finished faster. [Measurements and code](experiments/search/README.md)

Run from the repository root with standard Python 3.10 or later.

```sh
python experiments/four-site/capacity.py
python experiments/four-site/routing.py
python experiments/three-wire/check.py
python experiments/search/pilot.py
```
