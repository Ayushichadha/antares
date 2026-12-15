# Estimating an Ising partition function with crossing interactions

An Ising model assigns a weight to each possible grid of plus and minus spins. Converting those weights into probabilities requires their sum, the **partition function**. For a 32 × 32 grid the sum has 2¹⁰²⁴ terms. An ordinary square grid has fast exact methods at zero magnetic field. Adding both diagonals in every square breaks the direct planar construction.

**Stronger interactions.** A [follow-up on a published open Ising lattice](strong.md) bounds heat capacity per spin on systems of 72, 288 and 1,152 spins. The factor by which heat capacity grows between sizes increases in one regime and decreases in the other, even allowing small temperature changes. This uses a corrected boundary MPS and interval arithmetic. A [separate refinement of the original solver](cylinder.md) handles moderate diagonals on homogeneous squares.

We tested a replacement for each crossed square that lets us calculate the partition of a nearby model exactly in real arithmetic. A reverse pass measures the omitted interaction. Convexity then gives a lower and an upper bound for the original partition. This uses the geometry of the [earlier crossed-copy problem](../planar/finite.md), with a different algorithm and error criterion. Directly reusing the two switched layouts failed 16 of 24 scaled-noise tests with exact controls.

**Result.** On 84 test grids with weak diagonals, the geometric midpoint of our bounds is within 0.60% of the full partition function. Arbitrary-precision interval arithmetic verified the bounds. The small double-precision solver is faster and reports the approximation interval without enclosing rounding error. With stronger diagonals it often gives an interval too wide to be useful.

[Derivation of the solver](method.md) · [When the modified model approximates the full distribution](threshold.md) · [CPU implementation](sweep.cpp) · [Interval verifier](enclose.py)

## What can someone do with this calculation?

Suppose a square grid of spins is observed. Two models have the same interactions between horizontal and vertical neighbors. In the first model the diagonal neighbors prefer to agree. In the second they prefer to disagree, with equal strength. Which assigns higher probability to the observation? The two normalizers differ, so comparing just the observed energies can give the wrong decision.

For a concrete example take a 32 × 32 open grid, zero field, edge weights t=2/5 on sides and r=±1/124 on both diagonals. Here an edge with weight t contributes a factor 1+t σᵢσⱼ. Let D be the number of agreeing diagonal pairs minus the number of disagreeing pairs. There are 1,922 diagonal pairs.

| Observed diagonal agreements | Higher likelihood |
| ---: | --- |
| 1,444 to 1,922 | Positive diagonal interaction |
| 0 to 1,443 | Negative diagonal interaction |

This rule holds for **every configuration** under these two specified models. The positive model wins precisely when

    D/2 > (log Z₊ − log Z₋) / (4 atanh |r|).

This follows by taking the log likelihood ratio. The right-hand side is between 482.0680 and 482.4236 by interval arithmetic. The left-hand side is an integer. Thus D≥966 is necessary and sufficient. With equal model priors this is also the maximum-posterior decision. It reproduces the likelihood comparison. It cannot guarantee which stochastic model generated an observation.

We tested 42 pairs of models on the two weak-coupling panels below. The first-moment bound settled the decision for every possible observation in 37 pairs. A [refinement using the variance within each row](method.md#6-a-tighter-bound-from-row-fluctuations) settled the other five. The refinement was developed using those five misses.

For a separate challenge we selected eight further pairs solely because their first-moment comparisons were inconclusive. For each L=9, 13, 17, 21, set |r|=0.30/(L−1) and scan t upward from 0.300 in 0.001 steps, taking the first two ambiguous cases. This gave t=(0.301,0.302), (0.302,0.306), (0.300,0.302), (0.300,0.303), respectively. All eight were resolved with the row bound. The first positive scores D were 28, 30, 64, 66, 114, 116, 176 and 182. The six cases through L=17 also agreed with direct transfer. This is a deliberately selected test. A likelihood threshold arbitrarily close to an integer may still be ambiguous.

## Controlled tests

These are computational statistical-physics instances. No observed material or device data was used. The sizes and parameter grid below were fixed locally after development on other sizes. The row-variance refinement was added after seeing the primary test outcomes.

For each family we ran L=7, 11, 15, 19, 23, 31, 39 at side weights 0.18, √2−1 and 0.62, with both signs of the diagonal weight. The middle side weight is the infinite-volume critical point of the **unperturbed** nearest-neighbor system. Adding the diagonals can shift criticality.

| Diagonal magnitude | Our first-pass 1% bounds | MPS 1% bounds, bond 12 | Worst observed midpoint error through L=19 |
| --- | ---: | ---: | ---: |
| 0.25/(L−1) | 42/42 | 40/42 | 0.362% |
| 0.008 | 42/42 | 40/42 | 0.032% |
| 0.04, stress test | 11/42 | 41/42 | 17.021% |

An interval [a,b] in log units passes if exp((b−a)/2)−1 ≤ 0.01. The first two rows were replayed with Arb for our method. The stress and matrix product state (MPS) bounds control truncation in real arithmetic and were evaluated in double precision. The exact row-transfer algorithm also uses floating point. A failed bound is inconclusive about the actual error. At fixed nonzero diagonal strength the simple worst-case bound deteriorates with area.

### Controls and failures

On each family's 24 grids through L=19, we also measured actual relative error against [symmetry-reduced transfer](transfer.cpp). Counts below meet the same 1% target.

| Approximation | Scaled | Fixed 0.008 | Fixed 0.04 |
| --- | ---: | ---: | ---: |
| Two complementary layouts | 8 | 18 | 3 |
| Equal planar split, upper endpoint | 8 | 20 | 8 |
| Solvable replacement alone | 7 | 14 | 2 |
| Replacement plus mean correction, lower endpoint | 24 | 24 | 24 |
| Geometric midpoint of the interval | 24 | 24 | 11 |
| Boundary MPS, bond 6, point estimate | 24 | 24 | 24 |

The lower endpoint was empirically closer than the midpoint on average in the stress test. The midpoint trades that accuracy for a smaller worst-case log error. The bond-6 point estimate had less than 0.034% observed error on all 72 exact comparisons. Larger instances use a bond-24 numerical cross-check, without treating it as exact.

We also tested 84 heterogeneous grids of sizes 3 through 9 with independent side weights uniform on [−0.65,0.65] and diagonal weights uniform on [−0.3/(L−1),0.3/(L−1)]. All first-pass intervals contained the dense row-transfer result within 10⁻⁹ log units. Worst observed midpoint error was below 0.083%. Fourteen further controls with at most one active diagonal per cell agreed to 10⁻⁹. The disorder tests use NumPy seed 260915.

## Runtime on one CPU thread

Median milliseconds over five runs rebuilding the solver state, excluding compilation and process startup. The timing panel uses t=0.4 and r=+0.25/(L−1). The host was an Intel Xeon Platinum 8573C, GCC 14.2, with the C++ MPS using single-thread SciPy OpenBLAS. These are implementation measurements on a shared host. The much slower Arb replay is separate.

| L | Our sweep with bounds | Exact transfer | MPS 6 estimate | MPS 12 with residual bound |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 0.12 | 0.31 | 0.45 | 3.81 |
| 16 | 0.40 | 12.86 | 0.97 | 8.30 |
| 20 | 0.70 | 482.91 | 2.30 | 16.63 |
| 24 | 1.49 | — | 2.19 | 26.79 |
| 32 | 4.92 | — | 4.25 | 53.20 |
| 48 | 23.37 | — | 10.37 | 132.92 |

The exact method does more work by summing without truncation. We stopped timing it at L=20. At L=32 the sweep and MPS 12 both bound error below 1%, while MPS with bounds at bonds 6, 8 and 10 did not. At L=48 the bond-12 residual bound was inconclusive. MPS 6 without a residual check was already faster than our sweep at L=32 and L=48. Our sweep costs O(L⁴) arithmetic and O(L³) storage. A fixed-bond MPS has more favorable size scaling. The evidence supports a specific use case for inexpensive error bounds with weak diagonal interactions.

## Reproduction

Run in this directory. The main solver and exact transfer need only a C++17 compiler. The solver accepts grid sides 2 through 128. The last number in the example is the number of repetitions.

```sh
mkdir -p /tmp/antares-ising
c++ -std=c++17 -O3 -march=native sweep.cpp -o /tmp/antares-ising/sweep
c++ -std=c++17 -O3 -march=native transfer.cpp -o /tmp/antares-ising/transfer
/tmp/antares-ising/sweep 32 0.4 0.008064516129032258 1
```

Each output line contains the log partition of the solvable reference, the lower and upper log limits for the target, and seconds. Use (lower+upper)/2 as the log estimate and exp((upper−lower)/2)−1 as the relative error bound, subject to floating-point accuracy. If a second diagonal weight follows the repetition count, it replaces the backslash weight.

For nonuniform couplings use `sweep L grid - 1 < weights.txt`. Supply four whitespace-separated arrays in row-major order. They are horizontal L×(L−1), vertical (L−1)×L, slash (bottom left to top right) and backslash (top left to bottom right), both (L−1)×(L−1). All values must be strictly between −1 and 1. The code assumes zero magnetic field. Near-unit weights can cause numerical instability.

The separate interval proof uses Python with `python-flint` 0.9.0. The default replays the 32×32 example. The panel verifies both weak regimes and recomputes unresolved likelihood thresholds using strip variances. The argument 3 selects three worker processes. Replaying the panel takes minutes on a CPU. The first-moment solver has no Arb accuracy claim on the stress panel. The [follow-up verifier](strong.md#reproduction) covers it with a corrected MPS.

```sh
python enclose.py
python enclose.py --panel 3
python enclose.py --challenge
```

The comparison harness also needs NumPy and the MPS baseline linked to BLAS/LAPACK with 32-bit integer indices. For the reported timings we linked to the SciPy OpenBLAS library with prefixed symbols using `-DSCIPY_BLAS`. For a standard system installation use

```sh
c++ -std=c++17 -O3 -march=native boundary.cpp -llapack -lblas -o /tmp/antares-ising/boundary
python benchmark.py /tmp/antares-ising /tmp/antares-ising/results
```

On Linux with only versioned runtime libraries the corresponding linker flags can be `-l:liblapack.so.3 -l:libblas.so.3`. The harness writes the individual cases and median timings as CSV. It sets common BLAS thread counts to one. Machine, compiler, BLAS and background load affect timings.

## Controls and prior work

* **Exact transfer.** Keep one row of spins and the last old spin needed for the diagonal interaction. Global spin reversal lets the last bit of each completed row be fixed. The algorithm scales exponentially in row width.
* **Planar split.** Keep either all slash or all backslash bonds with their physical interaction doubled. Reflection gives identical normalizers. This is the original two-layout substitution. Adding (L−1)² log(1+r²) to its normalized log gives the equal-split Jensen upper bound from [Globerson and Jaakkola, §3](https://proceedings.neurips.cc/paper_files/paper/2006/file/975e6107778ce7a40b9878bfb96a16a7-Paper.pdf). We did not optimize their decomposition.
* **Boundary MPS.** Our [compiled comparator](boundary.cpp) applies the symmetric row transfer T, using the square root of the horizontal weight on each side, the vertical factors divided by two and both diagonals. If u is the vector of square roots of horizontal weights, Z=2^(−L) uᵀ T^(L−1) u. Symmetry halves the number of applications. A [zip-up contraction](https://arxiv.org/abs/1002.1305) keeps the leading left singular directions via a Gram matrix split into spin-flip sectors. A separate NumPy SVD calculation checked the implementation. No variational refinement was used.
* **MPS error control.** Put B=tr(T⁶)^(1/6), evaluated by exact transfer around a six-row periodic cylinder. This bounds the operator norm since T is real symmetric. With s₀=u, normalized compressed states sⱼ and positive compression scale λⱼ, a QR contraction evaluates dⱼ=‖T sⱼ₋₁−λⱼ sⱼ‖₂ after aligning row directions. The triangle inequality bounds normalized vector error by eⱼ=(B eⱼ₋₁+dⱼ)/λⱼ, starting at zero. At the center the exact vector differs from a unit vector by at most e. The resulting quadratic form error is at most 2e+e² times 1 for odd L or B for even L. The logged limits restore the accumulated scales. A wide interval does not imply an inaccurate point estimate.
* **Established foundations.** [Li et al., Eqs. 9–10](https://arxiv.org/abs/2211.14483) give the equal-coupling free-fermion condition. [Samuel, §XII](https://escholarship.org/content/qt04j2922x/qt04j2922x.pdf#page=58) already developed perturbation expansions about free-fermion weights through second order. [Kager, Lis and Meester](https://arxiv.org/abs/1208.5325) describe the signed crossing polynomial. [Bravyi](https://arxiv.org/abs/0801.2989) treats Gaussian matchgates, and [Aizenman et al.](https://arxiv.org/abs/1801.04960) discuss boundary spin Pfaffians. Related algorithmic work includes [planar Ising inference](https://arxiv.org/abs/1812.09587) and [weakly interacting fermions](https://arxiv.org/abs/2512.12010).

The research claims worth further scrutiny are the local minimax criterion, the explicit forward and reverse implementation with finite error enclosures, and the [limits on positive local representations](threshold.md). Priority is open. The benchmarks establish a computational application on a standard statistical-physics model. They do not establish an advantage for general tensor contraction, materials prediction or matrix multiplication.
