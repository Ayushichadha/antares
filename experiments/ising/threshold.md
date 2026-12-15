# The cost of replacing crossed Ising interactions by local matchgates

[Experiment](README.md) · [Partition solver and notation](method.md)

This note asks when a tractable modification also represents the **whole spin law** accurately. The scalar partition estimate is a different question. For example, a partition correction can use the mean of a four-spin observable even when sampling directly from the uncorrected reference would be inaccurate.

Consider the open square lattice of side L with m=(L−1)² elementary cells. Around each cell j label the spins A,B,C,D in cyclic order. The target P has bounded nearest-neighbor couplings, bounded fields, and diagonal log interactions J₁ AC + J₂ BD in each cell. All target bounds are uniform in L. Write

    r = tanh J₁,   s = tanh J₂,   tⱼ = ABCD,
    h(a,b) = ¼ log[cosh(2(a−b))/cosh(2(a+b))],
    αⱼ = −h(J₁,J₂),     V = Σⱼ αⱼ².

All logarithms are natural. A competitor is a normalized product of arbitrary positive one-spin and side factors and **one positive even matchgate factor per cell**, in the same geometry. Even means invariant under flipping all four spins. Limits of these laws are allowed. This definition permits inhomogeneous couplings. The lower bounds cover arbitrary fields in this class. Efficient planar Pfaffian evaluation of the construction below uses zero fields. Extra hidden variables shared between cells or a change of geometry are outside the lower bound.

## One local matchgate per face

Every competitor Q has Hellinger affinity Aff(P,Q)=Σ√(PQ) at most exp(−cV) for some c>0 depending only on the target bounds. Consequently TV ≥ 1−exp(−cV).

For an explicit competitor G, add −αⱼ tⱼ to the target log weight in each cell. Put S=Σⱼ αⱼ tⱼ. If the hyperedge interactions Kₑ of G obey

    κ = max over spins i of Σ_{e containing i} (|e|−1) tanh|Kₑ| < 1,

then the true and modified partition functions satisfy

    0 ≤ log Z_P − log Z_G − E_G S ≤ 8V/(1−κ),     TV(P,G) ≤ 2√(V/(1−κ)).

Thus with κ bounded away from one, vanishing TV is achievable by one competitor exactly when V→0. For equal diagonal magnitudes |r|=|s|=u→0 one has |αⱼ| ∼ 2u². The threshold is **u=o(m^(−1/4))**. The high-temperature hypothesis holds eventually for uniformly bounded nearest-neighbor tanh magnitudes below 1/4. The lower bound holds at all temperatures subject to fixed finite coupling bounds.

### Local identity and lower proof

For an even positive weight w write w_U for its Walsh coefficient on spin subset U. The four-leg matchgate identity is

    w_∅ w_ABCD − w_AB w_CD + w_AC w_BD − w_AD w_BC = 0.

Use x=AC, y=BD, z=AB. Twice the left side equals the uniform average over x,y of xy w(x,y,+1)w(x,y,−1), by expanding the two factors. In log w let a,b,K denote the AC, BD and ABCD coefficients. The terms involving z cancel in the product. The identity therefore reduces to K=h(a,b). This recovers the usual free-fermion condition. The added plaquette interaction in G enforces it exactly.

Group cells by both coordinates of their lower-left corners modulo three. Condition on all spins outside the four-spin blocks in one of the nine groups. The blocks are independent under both laws because no other cell or side touches two blocks. Any external cell touching a block contributes a function of at most one side after conditioning. Thus it cannot alter the AC, BD or ABCD coefficients in the conditional log probability. This remains true of arbitrary unary factors.

Write p,q for one block's conditional laws. The functional d=K−h(a,b) on log probabilities equals αⱼ for p and zero for q. Both partial derivatives of h have magnitude at most one. Hence some outcome satisfies |log(p/q)|≥|αⱼ|/3. Every target conditional atom has probability at least δ>0 uniformly over exterior assignments, by bounded degree and target couplings. Thus

    1−Aff(p,q) = ½ Σ(√p−√q)² ≥ (δ/2)(1−exp(−|αⱼ|/6))² ≥ c₀ αⱼ².

Choose the group carrying at least V/9, multiply its conditional affinities and sum over exterior spins, whose marginal affinity is at most one. Continuity extends the bound to limits. For any probability law Q=Σᵢ wᵢ Qᵢ with R such components and W=Σᵢ |wᵢ|, even with signed mixing coefficients, subadditivity of the square root gives Aff(P,Q) ≤ √(RW) exp(−cV).

### Upper proof

Set F(v)=log E_G exp(vS), 0≤v≤1. Then F′(0)=E_G S, F(1)=log(Z_P/Z_G), and F″(v) is the variance of S under the interpolating law. Its plaquette interactions shrink toward zero, so the same κ applies throughout.

For completeness, a random single-site heat-bath step contracts expected Hamming distance between configurations initially differing at one spin by a factor at most 1−(1−κ)/L². Couple the update site and optimally couple its conditional spins. Changing a neighboring spin affects the update probability by at most the sum of tanh|Kₑ| over edges containing both, by telescoping the individual field changes. The contraction follows by summing this bound. Hence the transition operator contracts Lipschitz seminorm by the same factor. Applying this to eigenfunctions gives spectral gap at least (1−κ)/L². Reversibility and the Dirichlet form then yield

    F″(v) ≤ Σᵢ E Var(S | spins except i)/(1−κ)
           ≤ Σᵢ (Σ_{j containing i}|αⱼ|)²/(1−κ) ≤ 16V/(1−κ).

Integrating with weight 1−v proves the log bound. The gap is also KL(G‖P), so Pinsker gives the TV bound.

## Flat mixtures at and above the threshold

Suppose |r|=|s|=u→0 in every cell, with arbitrary signs, and lim inf m u⁴>0. For vanishing TV the optimal **logarithm** of the positive mixture count is Θ(m u²). The claim holds without a temperature condition.

**Upper.** For the factor f=(1+r AC)(1+s BD), the equal-weight average of the following four factors is exactly f.

    1+4r AC,     1+4s BD,
    (1+√2 r AB)(1+√2 s CD),     (1−√2 r AB)(1−√2 s CD).

All are positive local matchgates for sufficiently small u. Each divided by f is 1+O(u) uniformly and their mean ratio is one. Choose factors independently across cells, keeping all other target interactions unchanged. The resulting unnormalized density relative to P has expectation one pointwise and second moment at most exp(C m u²). Averaging R independent draws gives expected ℓ₁ error at most √(exp(C m u²)/R) by Cauchy–Schwarz. Normalizing the average increases ℓ₁ error by at most a factor of two. Taking log R=(C+1)m u² plus rounding suffices. The proof establishes existence without requiring that P's partition function be known.

**Lower.** Condition on the exterior of a largest group as above, leaving N≥m/9 blocks. Each component is conditionally a product. Set a=|αⱼ|, common across cells. For every target conditional pⱼ define a centered score gⱼ by taking the gradient of sign(αⱼ)d with respect to its 16 probabilities at pⱼ and subtracting its pⱼ mean. These scores are uniformly bounded since pⱼ≥δ. For each candidate block qⱼ, Taylor expansion gives

    E_{qⱼ} gⱼ ≤ −a + C [1−Aff(pⱼ,qⱼ)].

Indeed the Hessian is bounded near pⱼ and squared Euclidean distance is at most eight times the affinity deficit. Outside a fixed neighborhood the deficit is bounded below, so enlarging C suffices.

For a branch with sum of deficits ≥Na/(2C), the product affinity is at most exp(−Na/(2C)). Remove the conditional set where that branch density exceeds the target. The set has at most this target probability, and its complement at most this branch probability. The union of all removed sets is negligible under the target if log R≤Na/(4C).

Every remaining branch gives T=Σⱼ gⱼ/√N mean at most −a√N/2≤−b for some fixed b>0, while the target mean is zero. Under each product, T minus its mean has uniformly bounded variance. Clip T to [−M,M] for a large fixed M. Its target expectation is at least −O(1/M), and on every remaining branch the expectation is at most −b+O(1/(M−b)), by monotonicity in the mean and the variance bound. Set the test to −M on the removed union. This can only decrease branch expectations, makes high-deficit branches have expectation near −M, and changes the target expectation by o(1). All estimates are uniform in the exterior. This gives a constant conditional TV gap for every positive mixture even when its conditional weights depend on the exterior. Averaging under the target exterior law gives at most twice the joint TV by the triangle inequality. This proves the log-count obstruction.

## What persists without the high-temperature condition

Take a homogeneous nearest-neighbor zero-field square lattice with any fixed finite ferromagnetic coupling β≥0 and |r|,|s|=O(1/L), allowing arbitrary signs. Then Var_G(S)→0, TV(P,G)→0 and the Jensen log gap vanishes. No quantitative rate at criticality is claimed.

For every bulk cell, condition on the exterior of a growing square centered at that cell. Its conditional plaquette mean tends uniformly to the infinite-volume nearest-neighbor Ising expectation. Otherwise center a violating sequence and extract a subsequential local weak limit. All finite conditional kernels converge to the nearest-neighbor kernels because the extra interactions vanish uniformly. The limit is therefore a Gibbs measure of the unperturbed lattice. By [Aizenman–Higuchi, discussed in Coquille and Velenik, introduction and Corollary 1.1](https://arxiv.org/abs/1003.6034), these measures agree on every spin-flip-even observable, including the plaquette product. This is a contradiction.

Consequently the covariance of sufficiently distant bulk plaquette products is uniformly o(1), by conditioning on a growing box excluding the other plaquette. Choose box radius tending to infinity but o(L). The boundary strip and close pairs contribute o(1) to the weighted variance because |αⱼ|=O(1/m). This proves the variance assertion. The centered S is uniformly bounded, so the exponential Taylor remainder and Cauchy–Schwarz give the two convergence statements. In the ordered phase β>βc, Theorem 1.1 of the same source gives a pure-box bias O(R^(−δ)) for any δ<1/2. Adding the vanishing perturbations on an R-box changes that bias by O(R²/L) when R²/L is small. Choosing R of order L^(1/(2+δ)) gives a Jensen log gap O(L^(−γ)) for any 0<γ<1/5.

These are representation results for a restricted factor class. A lower bound on the number of positive components does not imply a lower bound on the work to estimate a single normalizer. The public solver uses zero fields. Priority of these extensions remains open.
