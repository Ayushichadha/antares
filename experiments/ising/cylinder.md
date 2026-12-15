# Tail bounds for the homogeneous crossed grid

[Base model](method.md) · [CPU prototype](cylinder.cpp) · [Small transfer checks](check_cylinder.py)

The free-fermion correction is a sum of plaquette signs. Its maximum can be much larger than a typical fluctuation. Using only its mean, variance and range allows too much probability near that maximum. We bound the two tails separately by solving much shorter cylinders at deliberately exaggerated couplings. The result is an inequality in exact arithmetic. This implementation uses doubles, without a rounding-error certificate.

## What improved and what failed

On the [original stress cases](README.md#controlled-tests) with |r|=0.04, the first-moment method gave a 1% relative error bound in 11/42 cases. Adding the full variance and using the sharp range bound gave 39/42. Short tilted cylinders at d=8 gave 42/42. The maximum bound fell from 2.913% with the variance and range alone to 0.312% with ordinary traces and 0.243% with the spin-even trace. The strip-only control succeeded in 20/42. These cases informed development. The independent row-sum test below checked 150 combinations on 70 small grids, including both signs and zero coefficients. The largest absolute difference in the reference log partition, mean or variance was below 2×10⁻¹⁴.

For the larger diagonal weights in the [additional panel](strong.md#controls-limits-and-prior-work) through L=20, the even-sector bound passed 23/24 at |r|=0.08, 2/24 at 0.16 and 0/24 at 0.32. Computing the full variance is expensive. At L=39 the median runtime over the six stress cases was roughly three seconds on one CPU thread. We use a corrected boundary MPS for the harder physics problem. The [square benchmark](benchmark.py) reproduces the comparisons with its strong option.

## Reproduction

```sh
mkdir -p /tmp/antares-ising
g++ -O3 -march=native -std=c++17 cylinder.cpp -o /tmp/antares-ising/cylinder
/tmp/antares-ising/cylinder 39 0.41421356237309515 -0.04 8 1
python check_cylinder.py /tmp/antares-ising/cylinder
```

Arguments are grid side L, common side coefficient t, common diagonal coefficient r, even cylinder height d and repeats. All use the normalized factors in [the base model](method.md#1-problem-and-normalization). Each line contains log Z_G, μ, V, then four pairs of lower and upper endpoints for log Z, then elapsed seconds for the complete calculation. The pairs use range and variance alone, the ordinary trace, the even-sector trace, and a separate strip-only control, in order. Thus columns 8 and 9 give the main interval. For log endpoints l,h the geometric midpoint has worst relative error at most exp((h−l)/2)−1. At r=0 the solver reports the exact free-fermion expression in all columns.

## Tail inequality

Let Z(g) multiply the original grid weight by exp(g Σ Qᵢ), with Qᵢ the product of the four spins on face i. The target is Z(0). Write

    ℓ = ¼ log cosh(4 atanh r),    Z_G = Z(−ℓ),     S = ℓ Σ Qᵢ,
    M = (L−1)² ℓ,     μ = E_G S,     Y = S−μ,     V = E_G Y².

Then Z(0) = Z_G exp(μ) E_G exp(Y). The initial control uses the sharp two-moment bounds on the interval [−A,B] = [−M−μ,M−μ].

    (V exp(−A) + A² exp(V/A))/(V+A²) ≤ E_G exp(Y)
        ≤ (V exp(B) + B² exp(−V/B))/(V+B²).

For the upper bound, interpolate exp by a quadratic at B and in value and slope at −V/B. The cubic remainder has the sign of (Y−B)(Y+V/B)². The expected quadratic equals its expectation under the two-point law on the interpolation nodes with mean zero and variance V. That law exists since V≤AB. The lower bound follows by interpolation at −A and V/A. A degenerate variable needs no correction.

Now take c>1 and bounds U₊,U₋ on E_G exp(±cY). Define

    R(z) = (exp z−1−z)/z² = ∫₀¹(1−s)exp(sz) ds,
    P(z,b) = exp(−bz) (z²q + 8zq² + 27q³)/6,    q = 1/(eb).

For any cutoffs x,y>0,

    1 + V R(−y) − U₋ P(y,c) ≤ E_G exp(Y) ≤ 1 + V R(x) + U₊ P(x,c−1).

Indeed, R is increasing and R′(z)≤exp(max(z,0))/6. For Y=x+u with u>0, the excess of exp(Y) over 1+Y+Y²R(x) is at most (x+u)²u exp(Y)/6. After division by exp(cY) bound each monomial by sup_{u≥0} uᵏexp(−bu) = (k/(eb))ᵏ with b=c−1. For Y=−y−u the deficit below 1+Y+Y²R(−y) is at most (y+u)²u/6. Divide by exp(−cY) and use b=c. On the remaining side of each cutoff the corresponding penalty is unnecessary. Taking expectations proves the inequalities. The code intersects these bounds over a finite grid of cutoffs and exponents, so suboptimal grid choices only affect tightness.

## Short cylinders

The tilted moments equal exp(∓cμ) Z((±c−1)ℓ)/Z_G. For each g write H(x) for the product of horizontal factors of row x and D_g(x,y) for all inter-row factors including exp(g Σ Qᵢ) between the two rows. Set

    v(x) = sqrt(H(x)/2ᴸ),      T(x,y) = v(x) D_g(x,y) v(y).

Then Z(g)=vᵀT^(L−1)v. T is symmetric because the two diagonal coefficients coincide. Spin reversal F commutes with T and fixes v. For even d≤L+1, let aⱼ=vᵀTʲv. On the spin-reversal invariant subspace, the dth power of the operator norm is bounded by the sum of the dth powers of the eigenvalues there. Therefore

    Z(g) ≤ a_(d−2) [ (tr(Tᵈ)+tr(FTᵈ))/2 ]^((L−d+1)/d).

Apply the operator norm to T^((d−2)/2)v on both ends. Using tr(Tᵈ) alone is valid and weaker. The three terms are partition functions for L columns and respectively d−1 open rows, d periodic rows and d rows with a spin reversal at the seam. The seam negates each crossing side and diagonal interaction, leaving Q unchanged. Rotate these small rectangles to sum one column at a time, pairing each column with its spin reverse. Cost for fixed c is O(L 4ᵈ) arithmetic and O(4ᵈ) memory.

The strip-only upper bound uses g=0. For its lower bound the sequence a₂ₖ is log convex by Cauchy–Schwarz. Extend the last slope between log a_(d−4) and log a_(d−2) to the largest even exponent ≤ L−1. For even L append one row initially independent with its own horizontal law, which has normalized partition one. Jensen across the join adds at least L log(1−t²)/2 + (L−1) log(1−r²), since each cross-row spin product is unbiased under the independent laws. This control can be loose.

## Exact Gaussian moments

The following gives details for auditing the independent real-skew implementation. The reference face factor is a constant times 1+u AC+u BD−u² Q with u=r(1−tanh ℓ)/(1−r² tanh ℓ). Retain the constant from [the base method](method.md#1-problem-and-normalization) in log Z_G. Expand the remaining polynomial and sum the spins. An edge subset survives if every vertex has even degree, with a minus sign per doubly selected diagonal crossing.

**Skew matrix.** Orient every bond east, northeast, north or northwest, using one consecutive pair of ports per directed bond. Set the within-pair upper entry of A to −1. Mark each tail by the bond coefficient and each head by one. For ports at a common vertex, in ascending counterclockwise direction from east, put the product of their marks in A, with the reverse entry negated. All other entries vanish.

To see the sign, fix the bonds whose ports are paired locally at vertices. An even set of local ports in angular order has Pfaffian equal to the product of its marks, by expansion along the first row of the all-ones upper triangle. Thus it suffices to use the consecutive local pairing, which has positive sign in that order. Smooth each such pairing in a small disk about the vertex, obtaining closed curves. Relative to all inactive bonds, a length-k curve traversing b edges backwards contributes the sign

    −(−1)^(b+k) ∏ sign(outgoing port angle − incoming port angle).

Ordering its edges in traversal order is an even permutation of pairs. Reversing b pairs contributes (−1)ᵇ, cyclically shifting the ports by one to pair them locally contributes −1, and division by k inactive entries contributes (−1)ᵏ. If θ,φ in [0,2π) are the successive travel headings, write their principal turn as φ−θ−2πj. The local angle sign is (−1)ʲ times −1 for a forward incoming edge or +1 for a backward one, since the incoming port points opposite to θ. The curve sign reduces to (−1)^(1+w) for winding number w of its tangent. Smoothing a transverse crossing compatibly with the orientations preserves total turning and changes the parity of the number of curves. Disjoint simple curves each have winding ±1. The combined sign is therefore precisely the parity of the original diagonal crossings. This proves the claimed signed expansion for Pf(A) relative to the empty term. Elimination by whole bond pairs has nonzero pivots in exact arithmetic since each prefix gives a positive model with both, one or neither diagonal present.

**Insertions.** Write G=A⁻¹ restricted to ports of diagonals, and v₀=1+u². On each face let D=diag(√v₀,√v₀/u,√v₀,√v₀/u) and H have upper entries −1/u within each diagonal pair. Extend both by block diagonal sums and set K=DGD+H. Then for a face set I,

    E_G ∏_{i∈I} Qᵢ = (−1)^|I| Pf(K[I]),

where the minor takes all four ports per face. Indeed multiplying one face by Q replaces both u by −1/u and multiplies the result by −u². Equivalently change both inactive entries from −1 to u² and multiply by −1/u². With update block U having upper entry v₀ on each selected pair, Pfaffian elimination gives ratio Pf(U⁻¹+G[I])/Pf(U⁻¹) for the matrix change. Rescaling by D gives the displayed formula. The implementation handles r=0 directly.

For i≠j write Kᵢ=K[ii], C=K[ij], Pᵢ=Pf(Kᵢ)Kᵢ⁻¹ extended polynomially. Then

    Cov(Qᵢ,Qⱼ) = det C − ½ ⟨Pᵢ C, C Pⱼ⟩_F.

The eight-port Pfaffian terms with zero inter-face pairs cancel. Four such pairs yield det C. For two pairs, choosing distinct ports a,b and c,d gives the signed complementary local entries times C_ac C_bd−C_ad C_bc, equivalently the displayed Frobenius contraction. Add the diagonal variances 1−Pf(Kᵢ)² and twice each unordered covariance, then multiply by ℓ².

**Cost.** If a two-port pivot has upper entry h and trailing rows x,y, its Schur complement adds (yxᵀ−xyᵀ)/h. With W the inverse of that complement, the two off-diagonal inverse rows are yᵀW/h and −xᵀW/h. The inverse entry within the pivot is (−1−yᵀWx/h)/h. The reverse sweep first recovers inverse entries in the original band. The same recurrence recovers distant columns in batches, seeding nearby entries from that band. With O(L²) ports and O(L) bandwidth this takes O(L⁵) time and O(L³) space. This cost is substantial. The first-moment sweep remains much cheaper.
