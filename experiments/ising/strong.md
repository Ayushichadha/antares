# Heat capacity on an open, frustrated Ising lattice

**Question.** If we double the linear size of a spin system twice, does its heat capacity per spin grow by a larger or a smaller factor the second time? Close to a phase transition this is one way to see how a finite system responds to size. Small errors in partition functions can swamp the changes in energy and heat capacity obtained by differentiating them.

**Finite result.** Let C(L) be the heat capacity **per spin** of the open diamond defined below. For the sizes 12, 24 and 48, C increases at both steps. The two settings have opposite changes in the growth factor. The bounds in this table hold throughout the indicated closed temperature ranges.

| Coupling g | Temperature T | C(24)/C(12) | C(48)/C(24) | Second growth factor |
|---|---|---:|---:|---|
| 0.55 | 0.77125 to 0.77135 | [1.548, 1.582] | [1.621, 1.821] | larger |
| 1 | 2.0825 to 2.0835 | [1.556, 1.603] | [1.427, 1.549] | smaller |

These are deterministic bounds including numerical uncertainty. Each temperature range has radius half a unit in the last reported decimal of the reference temperature. The comparison was chosen after exploring the results. It concerns exactly these values of g and these three sizes. It does not identify a transition order, critical exponent or critical temperature. The two settings also differ in temperature, so the comparison cannot isolate the causal effect of g.

[Interval verifier](replay.py) · [Thermal bounds and size comparison](thermal.py) · [MPS implementation](boundary.cpp) · [Untruncated control](diamond.cpp) · [Original square experiment](README.md)

## Where the test came from

[Zheng, Chen, Deng and Zhang, preprint v2](https://arxiv.org/abs/2610.25270v2) give the model and open boundary tensors in equations 1, 2, 6 and 7 and [Fig. 1](https://arxiv.org/pdf/2610.25270v2#page=3). The temperatures 0.7713 and 2.083 are from their [Fig. 11(c,d)](https://arxiv.org/pdf/2610.25270v2#page=10), which plots sampling acceptance. We use those parameters to study the thermodynamic observables in their [Eq. 35 and Fig. 14](https://arxiv.org/pdf/2610.25270v2#page=12). The paper already shows the heat-capacity curves. Our calculation bounds the observables and the ratios without relying on reading the plotted values, a sampling assumption or an estimate of the differentiation error.

Spins σ are ±1. With Boltzmann constant one and β=1/T,

    H = −Σ_side σᵢσⱼ + g Σ_diagonal σᵢσⱼ
    Z = Σ exp(−βH),     U = E[H]/n,     C = β² Var(H)/n.

Here U and C are both per spin. On the paper's even L by L tensor grid, keep spins on sites (a,b) with a+b even. In physical coordinates x=(a+b)/2 and y=(a−b+L−2)/2 the rows have widths 1,3,…,L−1,L−1,…,3,1. Use unit horizontal and vertical neighbors and both diagonals, keeping a bond only when both ends are present. This yields n=L²/2 spins, (L−1)² side bonds and L(L−2) diagonal bonds. There is no magnetic field and nothing wraps around. The distinction between the tensor grid and a square filled with L² spins matters at these sizes.

The normalized solver takes t=tanh β and r=−tanh(gβ), with edge factors 1+t σᵢσⱼ or 1+r σᵢσⱼ and a uniform reference probability. Before computing any observable restore

    log Z = log Znorm + n log 2 + (L−1)² log cosh β + L(L−2) log cosh(gβ).

## Results and independent checks

All endpoints below are rounded out. The partition column bounds the relative error of the geometric midpoint, in parts per billion, at the central temperature. The last column covers **every** temperature in the first table. The program recomputes the comparisons with unrounded bounds.

| g | L | Spins | Partition error ≤ ppb | U at center | C at center | C across window |
|---|---:|---:|---:|---:|---:|---:|
| 0.55 | 12 | 72 | 152 | [−0.71566, −0.71560] | [0.35373, 0.35471] | [0.35347, 0.35497] |
| 0.55 | 24 | 288 | 8,290 | [−0.77710, −0.77679] | [0.55064, 0.55817] | [0.54967, 0.55913] |
| 0.55 | 48 | 1,152 | 446,632 | [−0.81660, −0.81501] | [0.91241, 0.99522] | [0.90672, 1.00064] |
| 1 | 12 | 72 | 12 | [−0.98491, −0.98483] | [0.53588, 0.53662] | [0.53422, 0.53828] |
| 1 | 24 | 288 | 3,152 | [−1.14572, −1.14527] | [0.84386, 0.85003] | [0.83767, 0.85619] |
| 1 | 48 | 1,152 | 45,692 | [−1.25528, −1.25402] | [1.24613, 1.27420] | [1.22259, 1.29725] |

An easy check of the sign uses C(12) C(48) − C(24)². Even the rounded intervals put this above 0.0078 in the first regime and below −0.0034 in the second. The error bounds on Z alone would not justify either sign.

* **Direct small-system control.** An untruncated transfer sums the partition and both raw energy moments by expanding (H+ΔH)² as each bond enters. It exploits reflection and global spin flip. At L=24 it gives (U,C) approximately (−0.77696349, 0.55136780) and (−1.14550463, 0.84436897). All four L=12 and 24 pairs fall inside the stated intervals. These independent sums were evaluated in floating point. A separate checkerboard transfer agreed through L=12 and exhaustive spin sums agreed at L=4 and 6.
* **Larger numerical check.** As a check on the size-48 intervals, we also used the ordinary one-direction compression at cap 40, stopping at the middle. Numerically differentiating its physical log Z gave C around 0.944 and 1.251. We halved the respective inverse-temperature steps from 0.0004 and 0.0001. The changes were under 0.000011. This calculation shares code with the solver and has no rigorous differentiation bound.
* **External consistency.** Interpolating the preprint's Fig. 14 curves at the two temperatures gave differences from direct transfer under 0.00037 in U and 0.00081 in C through L=24, within the plotted strokes. At L=48 the figure suggests C around 0.96 and 1.25. These are approximate visual checks. The authors did not supply tabulated values for this comparison.
* **What the extra work bought.** The earlier first-moment solver gave no 1% partition guarantee for any of the twelve open cases at sizes 12, 24, 48, 64, 96, 128. We switched to a corrected version of a boundary matrix product state (MPS), originally used as a control. The original geometric solver has a [separate improvement on squares](cylinder.md).
* **Larger sizes.** At L=64 the same bond cap 24 and trace power 12 used at L=48 missed the 1% target for g=0.55. At L=96 and 128, both settings with those resources failed to give a positive lower limit. These are failures of the bound. We have no heat-capacity comparison beyond L=48.

## How the error is certified

### 1. Correct the scalar before bounding the error

Write N=L−1 for the number of row transfers and W for the maximum row width. Pad inactive positions by independent spins with all incident edge coefficients zero. A transfer Tᵢ from row i−1 to i contains square roots of both rows' horizontal weights, the vertical factors divided by two at each position, and both types of diagonal factor. Each end vector u contains the square root of the first row's horizontal weight. Then

    2^W Znorm = uᵀ T_N … T₁ u,      T_(N+1−i) = Tᵢᵀ.

For the diamond W=L−1 and u is all ones. For the homogeneous square W=L and all transfers are identical. Let x₀=v₀=u and xᵢ=Tᵢ xᵢ₋₁. Choose arbitrary approximate vectors v₁,…,v_(N−1). Define

    dᵢ = Tᵢ vᵢ₋₁ − vᵢ,    ηᵢ ≥ ‖dᵢ‖₂,    Bᵢ ≥ ‖Tᵢ‖₂,
    E₀ = 0,     Eᵢ = Bᵢ Eᵢ₋₁ + ηᵢ.

Induction gives ‖xᵢ−vᵢ‖₂ ≤ Eᵢ. The corrected value and radius are

    V = Σ_{i=1}^N v_(N−i)ᵀ Tᵢ vᵢ₋₁ − Σ_{i=1}^{N−1} v_(N−i)ᵀ vᵢ,
    R = Σ_{i=1}^{N−1} ηᵢ E_(N−i).
    |2^W Znorm − V| ≤ R.

To prove it, telescope the exact scalar into uᵀ T_N v_(N−1) plus Σ x_(N−i)ᵀ dᵢ. The exact state on the other side is x_(N−i) by reflection. Replacing it by v_(N−i) gives V. The remainder is Σ (x_(N−i)−v_(N−i))ᵀ dᵢ, bounded by R. Each term in the expanded radius contains **two** residual norms. The correction requires nearly twice as many sweeps as terminating at the middle, and saves the entire approximate trajectory. For fixed physical dimension, its MPS work is O(L²χ³) and storage O(L²χ²) at bond cap χ, apart from the cylinder calculation.

### 2. Control propagation by short cylinders

Spin reversal S commutes with each transfer. For even q, put K=TᵢᵀTᵢ. It is positive semidefinite and entrywise positive. Its largest eigenvector is unique up to scaling and spin-even by Perron–Frobenius. Therefore

    Bᵢ = ((tr K^(q/2) + tr(S K^(q/2)))/2)^(1/q)

bounds the full spectral norm even if a computed residual breaks spin symmetry. This sums the q-th powers of singular values on the even sector before taking a root. For a square it reduces to the even part of tr(T^q). The second trace flips all spins across the closing seam.

Compute the traces by summing columns of q spins on a short cylinder. For a step between widths p and p+2, widths alternate around the cylinder. On each side of the common strip integrate each extra spin exactly. With nearest common-column spin y and the two neighboring diagonal spins x,z including any seam signs, this multiplies the endpoint column by

    ½ Σ_{s=±1} (1+t sy)(1+r sx)(1+r sz) = 1 + t·r·y(x+z) + r²xz.

Group common columns by global spin reversal, signed cyclic shift and reflection. With alternating widths use shifts by two and a reflection preserving the two parities. Simultaneous transformation preserves all weights, so summing entries into each orbit gives an exact smaller transfer. The unreduced column calculation costs O(W 4^q) operations for all common widths. This dependence on q limits how far the method scales.

### 3. Enclose numerical uncertainty

The fast program compresses row vectors, optionally doing a full orthogonalizing sweep before truncation in the reverse direction. It measures full row residuals by QR and uses doubles throughout. These limits can collapse numerically when the true error is tiny.

The separate verifier treats the exported binary64 coefficients and scales as **exact choices of approximants**. It reconstructs u and T from the intended parameters with Arb interval arithmetic. It contracts strips of one, two or three spin rows to evaluate inner products directly, including

    ‖dᵢ‖² = vᵢ₋₁ᵀ Tᵢᵀ Tᵢ vᵢ₋₁ − 2 vᵢᵀ Tᵢ vᵢ₋₁ + vᵢᵀ vᵢ.

It recomputes both traces, V and R, and requires V>R. The proof does not assume accurate eigenspaces, optimal compression or a correct QR factorization. For physical log endpoints l,h, the partition error of exp((l+h)/2) relative to true Z is at most exp((h−l)/2)−1. The verifier was checked against explicit small matrices for both seam choices, including 144 rectangular transfer comparisons.

## From five partition values to thermal bounds

For any finite, temperature-independent Hamiltonian choose h>0, an arbitrary energy center c, and x=h(H−c). We use a center from the two neighboring log midpoints. The same five partition enclosures supply

    Mⱼ = E exp(jx) = exp(−jhc) Z(β−jh)/Z(β),    j = −2,…,2.

**Energy.** Let l(x)=exp(x)−exp(−x)/3−exp(2x)/6−1/2. The derivative of x−l(x) is (exp(x)−1)³/(3 exp(x)), so x−l(x) has minimum zero at zero. Take expectations of l(x) ≤ x ≤ −l(−x), then rescale to enclose U. This gives bounds without an unaccounted finite-difference remainder.

**Second moment.** Set y=cosh x−1, A=E y=(M₁+M₋₁)/2−1 and D=E y²=(M₂+M₋₂−2)/4−2A. Let f(y)=acosh(1+y)². Then f(y)=x², f is concave and f(y)/y is decreasing and convex. Indeed,

    f′(y) = 2 ∫₀^∞ dt/(1+y+cosh t)

by the substitution tanh(t/2), so f′ is decreasing and convex, and f(y)/y is its average at sy over 0≤s≤1. Apply Jensen first under the ordinary law, then under the law with probability reweighted by y/A. This gives

    A² f(D/A)/D ≤ E x² ≤ f(A).

If A=0 then x=0 almost surely. Otherwise a lower bound for A and upper bound for D suffice on the left since f(y)/y is positive and decreasing. Subtract a bound on (E x)² for the variance lower endpoint. Dropping this nonnegative term gives a safe upper endpoint. Multiply by β²/(n h²) for C.

**Temperature ranges.** Write T₀=1/β and let T vary by at most δ. Reweight the central Gibbs law by exp(sx), where s=(β−1/T)/h and |s| ≤ a=(1/(T₀−δ)−β)/h < 1. Suppose |E x|≤e and m≤E x²≤M. For the new normalization P=E exp(sx),

    1−ae ≤ P ≤ 1+ae+2a² A.

This follows from 0≤exp(sx)−1−sx≤2a²y by the power series. Also |exp(sx)−1|≤a|sinh x|+a²y. Since sinh²x=y²+2y and x²≤2y, Cauchy–Schwarz gives

    |E[x exp(sx)] − E x|   ≤ b₁ = a√(M(D+2A)) + a²√(MD),
    |E[x² exp(sx)] − E x²| ≤ b₂ = 2a√(D(D+2A)) + 2a²D.

When 1−ae>0 and m>b₂, a lower bound on the new variance of x is (m−b₂)/(1+ae+2a²A) − ((e+b₁)/(1−ae))². An upper bound is (M+b₂)/(1−ae). Use the extreme values of 1/(n h² T²) and check positivity. This argument covers a continuum of temperatures with the same five solves per size.

## Controls, limits and prior work

On the two L=48 diamonds with trace power 12, the following are upper bounds on relative partition error in percent. The estimates use geometric midpoints. The comparison uses doubles to evaluate mathematical truncation bounds. Only the final row here also received an independent Arb replay.

| Boundary calculation | Bond cap | g=0.55 | g=1 |
|---|---:|---:|---:|
| Linear error propagation to center | 24 | 27.15% | 9.37% |
| Linear, orthogonalize before truncation | 24 | 5.76% | 1.11% |
| Linear, orthogonalize before truncation | 40 | 0.380% | 0.081% |
| Linear, larger cap | 48 | 0.911% | 0.296% |
| Corrected scalar | 24 | 0.754% | 0.263% |
| Corrected scalar, orthogonalize before truncation | 24 | 0.045% | 0.0046% |

Increasing the ordinary cap can also close the 1% test. Cap alone is an incomplete measure of resources. The corrected algorithm retains more states. The orthogonalization sweep temporarily uses a larger intermediate bond. In the interval replay, verifying a single L=48 partition took about a CPU minute on an Intel Xeon Platinum 8573C. L=24 direct transfer took a few seconds, faster than verifying all five approximate partitions there. There is no demonstrated general speedup.

At L=64 we increased the resources after inspecting the numerical bounds. A separate central-partition replay with Arb gave the following. These checks use 2,048 spins. They do not extend the heat-capacity table.

| g | Cap | q | Physical log Z enclosure | Relative midpoint error at most |
|---|---:|---:|---:|---:|
| 0.55 | 28 | 14 | [2909.57768, 2909.58579] | 0.406% |
| 1 | 24 | 12 | [2023.54991, 2023.55322] | 0.165% |

**Return to the original squares.** On the [42 stress cases](README.md#controlled-tests) at |r|=0.04, the first-moment method met the 1% target 11 times. The [Gaussian variance and tail calculation](cylinder.md) improved that to 42 in doubles. Independently the corrected MPS at cap 6 and q=8 verified all 42 in Arb, worst bound 0.746%, and settled all 21 likelihood rules. The linear control at cap 12 already passed all 42 numerically after including the flipped seam. These cases informed development.

An additional comparison used L=8,12,16,20,24,32,40,48, t=0.25,0.4,0.55 and r=±0.08,±0.16,±0.32, giving 144 cases. One L=12 case was a development example. The q=6 comparison was selected before the full runs. Higher q and orthogonalization followed inspection. Passes below refer to the width of truncation bounds evaluated in doubles. All checked intervals contained untruncated transfer through L=20 with 10⁻⁸ log tolerance.

| Method | Cap | q=6 | q=12 |
|---|---:|---:|---:|
| Linear, even sector | 12 | 137 | 139 |
| Linear, even sector | 16 | 142 | 144 |
| Corrected scalar | 8 | 136 | 139 |
| Corrected scalar | 12 | — | 144 |
| Corrected scalar, orthogonalize first | 6 | — | 144 |

For q=12 the largest relative error bounds were 0.633% for linear cap 16 and 0.073% for corrected cap 12. The Gaussian tail calculation passed only 25 of the 72 additional cases through L=20. Its cost and deterioration at large fixed diagonal weights rule it out as the preferred approach here.

**Priority.** Primal and dual residual corrections are established in [Huynh, Pichi and Rozza, Eq. 40](https://arxiv.org/pdf/1801.06553#page=22) and [Ştefănescu and Sandu, Eqs. 26–27](https://arxiv.org/pdf/1901.05343#page=12). See [Chan and Rechnitzer](https://arxiv.org/abs/1411.7442) on even periodic strips and symmetry reduction, [Stoudenmire and White](https://arxiv.org/abs/1002.1305) on MPS compression, and [Manabe and Pan](https://arxiv.org/abs/2610.06574) on complementary environments. Other routes to certified observables or partition bounds include [Ono, Zhang and Po](https://arxiv.org/abs/2603.17856) and [Midha and Zhang](https://arxiv.org/abs/2510.02290). The candidate contribution is a finite, independently checkable contraction and thermal comparison in the specified geometry. Priority of this combination remains open.

## Reproduction

Run from this directory with Python 3.10+, python-flint 0.9.0 and LP64 BLAS/LAPACK. NumPy is needed for the additional square controls. The [base instructions](README.md#reproduction) give alternate linker flags. We used GCC 14.2, one BLAS thread, and the OpenBLAS shipped with SciPy for the main panel. BLAS and compiler differences can change the approximants and resulting limits. Arb verifies the actual approximants generated. Run time depends strongly on size and includes writing temporary MPS files.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
B=/tmp/antares-ising
mkdir -p "$B"
g++ -O3 -march=native -std=c++17 boundary.cpp -llapack -lblas -o "$B/boundary"
g++ -O3 -march=native -std=c++17 diamond.cpp -o "$B/diamond"
"$B/diamond" 24 0.55 0.7713
python thermal.py "$B/boundary" 12
python thermal.py "$B/boundary"
python thermal.py "$B/boundary" 64
~~~

The untruncated control prints L,g,T, physical log Z, U, C, normalized log Z and seconds. The small thermal check uses only L=12. The default verifies all six thermal rows and the inequalities, with 192-bit precision. The size-64 option verifies only the two central partitions at 224 bits. It prints g,T,χ,q, log endpoints and error in parts per billion. The full replay can take many minutes.

For the L=48 thermal bounds, (χ,q)=(24,12) and h=0.017,0.004 for g=0.55,1 respectively. At L=24 these values are (16,10) and 0.025,0.006. At L=12 they are (12,10) and 0.03,0.007. The step sizes and bond caps were chosen during exploration.

~~~sh
g++ -O3 -march=native -std=c++17 transfer.cpp -o "$B/transfer"
g++ -O3 -march=native -std=c++17 cylinder.cpp -o "$B/cylinder"
python benchmark.py "$B" "$B/results" --mode strong
python replay.py --stress "$B/boundary" 6 8
"$B/boundary" 12 .4 -.08 6 1 3 "$B/trajectory.txt" 8
python replay.py "$B/trajectory.txt" .4 -.08 160 8
~~~

The fast CLI is `boundary L t r chi reps mode [path|- [q]]`. It prints log estimate, lower and upper normalized logs, and seconds. Mode 0 prints just the estimate and time. A lower endpoint of −∞ means inconclusive. The default q is 6. Pass a dash to skip export. For a single corrected run, a file path exports an approximate trajectory for replay. The file starts with L, followed for each of L−2 steps by its scale and W site lines containing two bond dimensions and the flattened left-bond × spin × right-bond array. The verifier accepts q up to 14, the numerical code up to 16.

| Geometry | Linear | Linear with orthogonalization | Corrected | Corrected with orthogonalization |
|---|---|---|---|---|
| Square | 2 | linear2 | 3 | 4 |
| Diamond | diamond-linear | diamond-linear2 | 5 | 6 |

Mode 1 is the original square linear control without the spin-flipped seam. The thermal program checks all six rows in about nine CPU minutes on the reported host. Checking both additional size-64 normalizers took about four CPU minutes. For a diamond file use `replay.py --diamond` before the file name. Decimal arguments are interpreted as the intended weights. For physical thermal claims use the thermal program, which constructs t and r from the stated temperatures with Arb.
