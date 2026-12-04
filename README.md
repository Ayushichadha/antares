# Antares

Antares studies exact tensor constructions and the limits of geometric tests for matrix multiplication. Each result has a proof or experiment and a CPU-only Python verifier.

- **Four-site rewiring.** A width-three conversion has optimal asymptotic rate one. At every finite number of copies it falls short of exact one-for-one conversion, even with a reusable auxiliary tensor. Two copies do construct a width-six output. [Proof, construction and verifier](experiments/four-site/capacity.md)
- **Three independent wires.** The first three powers of the binary example require exactly 6, 36 and 210 bilinear multiplications. The fourth requires between 1,176 and 1,224. [Derivation and verifier](experiments/three-wire/report.md)
- **Search benchmark.** In 21 repairs of Strassen’s formula over the two-element field, rank checks rejected every dead end. Direct lookup finished faster. [Measurements and code](experiments/search/README.md)

Run from the repository root with standard Python 3.10 or later.

```sh
python experiments/four-site/capacity.py
python experiments/three-wire/check.py
python experiments/search/pilot.py
```
