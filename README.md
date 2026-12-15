# Antares

Antares studies exact tensor constructions and the limits of geometric tests for matrix multiplication. The experiments and verifiers run on CPUs. The Ising solver uses C++17 and has a separate Python interval check.

- **Crossed Ising interactions.** On open lattices of 72, 288 and 1,152 spins, the growth factor of heat capacity per spin increases in one regime and decreases in another. Interval arithmetic certifies the comparison over two narrow temperature ranges. [Physical model, proof and reproduction](experiments/ising/strong.md) · [Original square solver and likelihood test](experiments/ising/README.md) · [Gaussian tail bounds](experiments/ising/cylinder.md)
- **Four-site rewiring.** Two inputs can generate two independent six-valued labels at opposite sites using signed maps. Nonnegative maps reach at most four labels. At six, their exact best total variation distance is 5/18 and their best excess log loss is 5/6 bit per observation. Seven with unrestricted maps remains open. [Probability bounds](experiments/four-site/probability.md) · [Construction and rates](experiments/four-site/routing.md) · [Exact finite obstructions](experiments/four-site/capacity.md)
- **Planar pairings.** Allowing ordinary index slicing removes the earlier star advantage. A different eight-port problem has exact cost four signed terms or eight nonnegative terms. The smaller expression loses to cached slicing on a matrix-ring control. [Proof, exhaustive checks and cost comparison](experiments/planar/slicing.md)
- **Noisy crossed bits.** At 25% copying noise on two squares and 15% total variation tolerance, changing layouts reduces the exact term count from three to two. When each signal weakens as the problem grows, two layouts can reach 3% error where one fixed layout needs at least linearly many terms. A width-four sequential model is exact. [Finite certificates](experiments/planar/finite.md) · [Weak signals and signed rank](experiments/planar/weak.md) · [Fixed noise, optimal layouts and their cost](experiments/planar/noise.md)
- **Noisy fixed-quota selection.** Choosing six of twelve items with 1% recording noise requires exactly 924 components in a flat mixture of independent-bit models. Thirteen signed terms suffice. A count-aware sequential sampler is exact. [Scaling law and controls](experiments/quota/README.md)
- **Three independent wires.** For integer widths $x\ge y\ge z$, the asymptotic rank is $x+y+1$ except at $(2,2,2)$, conditional on the released multiplication exponents. The first three binary powers require exactly 6, 36 and 210 bilinear multiplications. The fourth requires between 1,176 and 1,224. [Derivation and verifier](experiments/three-wire/report.md)
- **Search benchmark.** In 21 repairs of Strassen’s formula over the two-element field, rank checks rejected every dead end. Direct lookup finished faster. [Measurements and code](experiments/search/README.md)

Run these Python checks from the repository root with standard Python 3.10 or later. The [Ising reproduction instructions](experiments/ising/README.md#reproduction) include the additional compiler and library requirements for that experiment.

```sh
python experiments/four-site/capacity.py
python experiments/four-site/routing.py
python experiments/four-site/probability.py
python experiments/planar/slicing.py
python experiments/planar/noise.py
python experiments/planar/finite.py
python experiments/planar/phases.py
python experiments/planar/layout.py
python experiments/planar/ring.py
python experiments/three-wire/check.py
python experiments/search/pilot.py
```
