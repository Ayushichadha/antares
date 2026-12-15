# How many different planar layouts buy the full gain?

Use the [noisy crossed-pair model](noise.md). Each of n four-port blocks has independent fair input spins A,B with noisy copies C,D at error probability p in (0,1/2). The joint target is the product of n copies of the one-block law P. A term uses arbitrary real pair tables on a noncrossing partial matching, with singleton factors elsewhere. Count terms r and distinct global matchings M in the chosen representation. Products with redundant factors may choose whichever legal matching realizes them. Signed representations must give a final probability law and have total absolute branch mass exp(o(n)).

The layout budget α bounds the asymptotic exponent log₂ M/n. The cost R(α) is the smallest limiting exponent log₂ r/n needed to approach the full target in total variation. A layout is a matching assigned to a term, with its pair tables free to vary. The term count already includes all choices of layout. The budget tracks how many different patterns a family of terms must support.

**Main consequences.** A fixed menu, a polynomial-size library, and even any subexponential number of layouts all have the same rate as one fixed layout. Every positive layout exponent helps. At p = 1/4 the smallest exponent attaining the full variable-layout optimum lies between **0.05287078 and 0.05288242 bits per block**. This is far smaller than the optimal total term exponent, about 0.521234. The exponent gap concerns very large blocks. The counts alone do not imply a finite runtime saving. The [small-menu result](#how-many-terms-can-a-polynomial-menu-of-layouts-save) quantifies the lower-order savings. The [phase calculation](phases.md#exact-layout-budget-at-the-unrestricted-optimum) gives α∗ implicitly at all noise levels.

| Layout budget α | Best total term exponent R(α), bits per block |
|---:|---:|
| 0 | 0.609526 to 0.609527 |
| 0.001 | 0.587994334 |
| 0.005 | 0.565296973 |
| 0.010 | 0.551190427 |
| 0.025 | 0.530871082 |
| 0.050 | 0.521315294 |
| Unrestricted | 0.52123359855 to 0.52123359861 |

Interior values are within 0.00000001 of the optimum. [Rational checker](layout.py)

## Rate region

Use four canonical block layouts L. A direct layout keeps AC or BD, with the other ports single. Without a direct edge a block can be completed to AB and CD or AD and BC by inserting products of independent singleton vectors. Fix a deterministic completion for ties. The restriction of any global layout to a block, dropping edges to other blocks, has one of these completions. Thus each global matching specifies one length-n string of layout labels, shared by all its terms.

Let Z index members of a finite mixture of one-block products V on the indicated layouts. Write X for the observed four spins. Require that X has law P, with conditional law V given (L,Z). Then

    R(α) = min I(X ; L,Z)     subject to I(X ; L) ≤ α.

Both the positive and the permitted signed models have this rate. An optimizer exists. For each layout take the compact convex hull of pairs (V,H(V)) in finite dimensions, average over the four layout weights, and use continuity of mutual information and compactness. This also supplies a finite cardinality bound per layout by Carathéodory's theorem. The α = 0 constraint forces every positive-weight layout to synthesize the whole target conditionally. Each must leave at least one requested link split into singleton marginals, so the fixed-layout bound applies. A single fixed layout achieves that bound.

**Construction.** Choose an outer rate A slightly above I(X ; L) and a total rate R slightly above I(X ; L,Z), with R ≥ A. Independently draw about 2^(nA) length-n layout words from the product law of L. For each word independently draw about 2^(n(R−A)) conditional Z words. Average the resulting conditional X laws with equal weights. This uses at most the given number of layout words and terms. To justify convergence, for a given output x truncate each conditional mass W(x | l,z) to zero whenever either

    W(x | l,z) / Pⁿ(x) > 2^(n(I(X ; L,Z)+η))
    W(x | l)   / Pⁿ(x) > 2^(n(I(X ; L)+η)),

where the second conditional law averages over Z. Under the joint law the discarded mass tends to zero by the law of large numbers. If T denotes a retained mass at x, the empirical variance is bounded by E[T²] divided by the number of terms plus E[(E[T | Lⁿ])²] divided by the number of outer words, by conditioning on the outer codebook. Bound each second moment by its respective truncation ceiling times Pⁿ(x). Summing the resulting standard deviations over x yields vanishing expected absolute error for small enough η. Restoring the discarded mass gives normalized, nonnegative models. Approaching the two exponents with decreasing slack yields the stated asymptotic budgets, including the boundary.

**Converse.** Suppose the exponents are at most α+o(1) and R+o(1) with R < R(α). For each nonzero term use its normalized entrywise absolute product law B and its deterministic layout string. Its expected joint empirical law of (layout, block outcome) is

    J(l,x) = (1/n) Σ_{j : lⱼ=l} Bⱼ(x),

with Bⱼ the block marginal. Each Bⱼ lies in the specified one-block dictionary, even when the original global matching spans several blocks. By subadditivity H(B) ≤ Σⱼ H(Bⱼ). Compactness of the one-block convex hull implies that, for small enough η > 0, if the X marginal of J is sufficiently close to P and its mutual information is at most α+2η, then H(B)/n ≤ H(P)−R−3η. Otherwise limits of these mixtures would contradict the minimum formula.

Under Pⁿ the empirical block law is close to P except with exponentially small probability. Simultaneously, every available layout word has empirical mutual information with the output at most α+η except with exponentially small probability. Indeed, for a given deterministic word and joint empirical law J', the number of outputs is bounded by 2^(n H_{J'}(X|L)), each of target probability at most 2^(−n H_{J'}(X)). There are polynomially many joint types, and at most 2^(nα+o(n)) words. This gives the union bound.

Take the preceding event with a smaller neighborhood of P than the one in the entropy test. Every branch failing the test has exponentially small probability on the event. Its empirical joint law concentrates around J by bounded differences, since changing one independent pair or singleton affects at most two blocks, and mutual information is uniformly continuous on a finite simplex. For branches passing the test use the uniform information-content tail bound in the [original converse](noise.md). Each places all but exponentially small mass on at most 2^(n(H(P)−R−2η)) strings. Remove the union of these small sets and require target likelihood at most 2^(−n(H(P)−η)). The remaining event has target probability tending to one exponentially and exponentially small probability under all normalized absolute branches. Total absolute mass exp(o(n)) leaves this conclusion unchanged after summation. Thus TV tends to one whenever the rate is strictly below the formula.

## What a small layout budget buys

Let ρ = 1−2p, q = 2p(1−p), b(t) = h₂((1+t)/2) and f(t) = 2b(√t) for t ≥ 0. Define c = b′(ρ)−f′(ρ) > 0, as in the [switching proof](noise.md). For a direct layout write u for the correlation on the direct pair and v for the correlation on the missing pair. Put s = +1 for AC, −1 for BD, and s = 0 if neither link is present. Set W = (AC−BD)/2 and δ = E[s W]. In an inequality involving only layout and data, s = 0 can be replaced by an independent fair sign.

Under P the event |W| = 1 has probability q. Conditional on that event W is a fair sign. By the chain rule and binary Fano inequality, or by bounding the entropy of the prediction error W≠s, we get

    I(X ; L) ≥ φ(δ) = q [1− b(δ/q)].

For a branch missing one link, its entropy is at most 1+b(u)+f(|v|) by subadditivity, since the two missing endpoints are independent. This remains true for a branch missing both links for either orientation. Use fair orientation in that case. The functions b(u) and f(|v|) are concave, including the cusp at v = 0, by the positive series for their deficits. Their tangents at ρ yield

    R(0)−R(α) ≤ c δ ≤ c √(2q ln(2) α),

for an optimizer. Here the oriented means are ρ+δ and ρ−δ, and 1−b(t) ≥ t²/(2 ln 2).

For small δ > 0 choose AC or BD uniformly. Conditional on that orientation, choose (u,v) equally between (ρ+2δ,ρ) and (ρ,ρ−2δ). Use a fair direct pair with spin correlation u and independent singletons with common bias +√v or −√v, chosen with equal probabilities. The sign is part of Z. Conditional on L the pair correlations average to ρ+δ, ρ−δ and the four-spin moment to ρ². Averaging layouts gives P exactly. Conditional output orientations are fair. The only information about L is the changed sign balance in W when |W|=1, so I(X ; L) = φ(δ). The gain in mean component entropy is cδ+O(δ²), and φ(δ) = δ²/(2q ln 2)+O(δ⁴). Thus, as α decreases to zero,

    R(0)−R(α) ∼ c √(2q ln(2) α).

In particular the gain is strictly positive for every α > 0, by monotonicity. The expansion holds at fixed interior p after taking the many-block limit.

## A finite check for nonnegative models

With positive mixtures the same region is a necessary condition at every finite n for exact synthesis, with α = log₂ M/n and R = log₂ r/n. In fact, if Zₙ is the mixture component, Lₙ is its global layout and J is a uniform independent block, then independence of the target blocks gives

    I(Xⱼ ; Zₙ,J) ≤ I(Xⁿ ; Zₙ)/n ≤ log₂ r/n,
    I(Xⱼ ; Lⱼ) ≤ I(Xⁿ ; Lₙ)/n ≤ log₂ M/n.

Here Xⱼ and Lⱼ denote the random block and its restricted layout at index J. These inequalities follow by subadditivity of conditional entropy and the common block law. The conditional marginals given (Zₙ,J) lie in the one-block dictionaries.

For TV error ε ≤ 3/4 the following lower bound holds at every n.

    log₂ r/n ≥ R(0) − c √(2q ln(2) · log₂ M/n)
                       − 2|f′(ρ)| ε − h₂(ε) − ε log₂ 3.

Couple the target Xⁿ to a generated Yⁿ with mismatch probability ε and then sample the latent term Zₙ from its posterior given Yⁿ. The preceding two information bounds on X still apply. Choose a missing requested pair for each restricted layout, using a deterministic tie break. Conditional on (Zₙ,J), the two Y endpoints of that pair are independent. The conditional X pair differs in total variation from its Y counterpart by at most the conditional mismatch probability. The average absolute conditional pair entropy difference is at most h₂(ε)+ε log₂ 3 by the two conditional Fano inequalities applied to the coupled pairs and concavity. The actual average mismatch is at most ε and this expression increases up to 3/4. Their average spin correlations x and y differ by at most 2ε. The conditional Y pair entropy, averaged over terms and blocks, is at most f(ρ)+f′(ρ)(y−ρ) by the tangent bound.

Express I(Xⱼ ; Zₙ,J) as an average of divergences to P and project each divergence onto the selected pair. Its cross-entropy against a fair noisy pair, averaged over the latent variable, is 1+b(ρ)+b′(ρ)(x−ρ). Subtracting the conditional entropy bound gives the expression above since ρ−x is exactly the oriented advantage E[s W] on the true X, bounded by the same Fano argument. For this proof s always chooses a sign, even when neither link is present. The finite control uses nonnegative term probabilities. The signed asymptotic converse was proved separately.

## Certifying the curve and its saturation point at p = 1/4

Now ρ = 1/2 and q = 3/8. A feasible two-state construction, within each direct orientation, uses (u,v) with weight λ and (a,0) otherwise. Set

    u = 1 / (4(ρ−δ)),     v = (ρ−δ) / λ,     a = (ρ+δ−λu)/(1−λ).

When the parameters are feasible, the three moments are ρ+δ, ρ−δ and 1/4. Apply the same orientation and sign choices as above. This yields layout information φ(δ) and total information

    H(P) − 1 − λ[b(u)+f(v)] − (1−λ)[b(a)+2].

For lower bounds choose nonnegative rational A,B,K. Write L₀=(A+B)/2 and γ=B−A. In each branch V let U=E[AC], V'=E[BD], w=E[ABCD] and D=s(U−V')/2. Bound the score

    H(V) + L₀(U+V') + K w − γD − 4.

On a direct layout this is bounded by the maximum over 0 ≤ u,v ≤ 1 of

    A u + B v + K uv − [1−b(u)] − 2[1−b(√v)].

The direct and missing correlations may be replaced by their absolute values since A,B,K are nonnegative and w is their product. On a non-direct layout D=0. From the [two-table entropy bound](noise.md), with J a rational lower bound on 1/ln 2 and K≤J, the score is at most M₀=max(0,2L₀−J). Indeed each of the two tables with spin means x,y and parity mean z contributes at most (K−J)z²/2 + (L₀−J/2)(x²+y²)/2.

Let M ≥ M₀ be a certified upper bound on the direct score and let t be the weight of non-direct branches. Averaging gives the rate inequality

    R ≥ L₀ + K/4 − 2[1−b(1/2)] − M − γδ + (M−M₀)t.

For positive γ use the Fano upper bound on δ. The [checker](layout.py) brackets φ⁻¹(α) with rational displacements, uses the smaller for a feasible mixture and the larger for the dual. For the direct maximum it uses the 40-term deficit bound from [noise.py](noise.py). Tangent minorants on the v axis reduce each interval to two endpoints. A global second-derivative lower bound on the u deficit handles each endpoint. Adaptive subdivision only reduces arithmetic work. The proof uses upper bounds on every interval left at termination. Floating point merely proposes tangent locations.

**Why the saturation interval covers the true optimum.** Define α∗ as the smallest I(X ; L) over all unrestricted optimal ensembles. The minimum exists by compactness. A nearly optimal primal witness alone would not certify its layout budget. Use the zero-γ dual first. The score gap M−M₀ and the tiny primal-dual gap imply t < 2^−25 for every unrestricted optimizer. Two asymmetric duals, one of each sign of γ, then certify 0.1630266258 ≤ δ ≤ 0.1630426813 in every optimizer. The lower bound α∗ ≥ φ(0.1630266258) follows.

For the upper bound symmetrize an unrestricted optimizer by separate output flips of the two requested pairs and by swapping the two requested links. Keep the transformed canonical layout, putting any additional symmetry choice within the latent index. This remains an optimizer, preserving t and δ. Given a direct layout, both output orientations are uniform and the two parities carry all layout information. By symmetry between the two direct layouts, their conditional probabilities differ only on |W|=1. Let q_d be the total probability of that event together with a direct layout. Then the direct part of layout information, weighted by 1−t, equals q_d[1−b(δ/q_d)]. It is at most (q−T)[1−b(0.1630426813/(q−T))] with T=2^−25, since q_d≥q−t and this expression decreases with q_d by convexity of the entropy deficit. Distinguishing direct from non-direct contributes at most h₂(t), and distinguishing the two non-direct layouts contributes at most t more. Their sum is at most 28T. Combining the inequalities certifies

    0.05287078 < α∗ < 0.05288242.

## How many terms can a polynomial menu of layouts save?

Consider n noisy copies of the four-port block and permit at most Mₙ distinct global planar partial matchings among all rₙ terms. All logarithms of counts are base two. The noise p is fixed strictly between zero and one half. Put

    mₙ = log₂ Mₙ,     mₙ → ∞,     mₙ/n → 0,
    ρ = 1−2p,         q = 2p(1−p),
    b(t) = h₂((1+t)/2),     f(t) = 2b(√t),
    R₀ = 1+b(ρ)−f(ρ),      c = b′(ρ)−f′(ρ) > 0.

**Claim.** The asymptotically attainable count for total variation tending to zero is

    log₂ rₙ = nR₀ − c √(2q ln(2) n mₙ) + o(√(n mₙ)).

More precisely, a positive model attains this expansion. Any improvement by a fixed positive multiple of √(n mₙ) along a subsequence forces total variation to one along that subsequence. This converse allows signed models with normalized probability output and total absolute mass 2^o(mₙ). This hypothesis is stronger than 2^o(n) in the first-order theorem.

For a library of n^a layouts with a > 0 at p = 1/4, the leading saving in log₂ term count is approximately 0.72517 √(a n log₂ n). The gain disappears on division by n. Nonetheless the multiplicative saving in term count grows faster than any polynomial. This is an asymptotic result for this model. It neither gives a concrete finite sample size nor pays for layout storage or execution.

### Achievability with the given number of layouts

Let tₙ = √(2q ln(2) mₙ/n). Fix 0 < η < 1/4 and choose the balanced two-orientation construction above at displacement dₙ = (1−η) tₙ. Each orientation uses the two correlation states (ρ+2dₙ,ρ) and (ρ,ρ−2dₙ) with equal probabilities, and the two independent singleton biases have common random sign. These are interior probabilities for all large n. The per-block layout information is (1−η)² mₙ/n + O((mₙ/n)²). Total information per block is R₀−c(1−η)tₙ+O(tₙ²).

Use Mₙ independent outer words and the same integer number of inner words per outer word. Round up to obtain a total log₂ size at least n[R₀−c(1−2η)tₙ] with o(1) overhead, since this budget is exponentially larger than Mₙ. Apply the two truncations in the [rate-region proof](#rate-region), using thresholds halfway between each information mean and the corresponding log budget. For the layout layer, the information density per block is uniformly O(dₙ) because the conditional outcome probabilities approach the strictly positive target with discrepancies O(dₙ). Its n-block variance is O(n dₙ²) = O(mₙ), while the gap to the threshold is of order mₙ. At the full layer, the one-block information densities remain uniformly bounded, and their aggregate variance is O(n) while the gap is of order n tₙ. Chebyshev makes both discarded masses o(1). Both remaining terms of the double variance bound vanish because mₙ and n tₙ diverge. This proves achievability at every fixed slack. A diagonal choice of η decreasing to zero gives the stated expansion.

### Converse with the location of every missing pair allowed to vary

For every global layout choose one absent requested link per block and let sⱼ be +1 for a missing BD and −1 for a missing AC. With spins ±1, define

    Wⱼ = (AⱼCⱼ−BⱼDⱼ)/2,
    Zⱼ = (AⱼCⱼ+BⱼDⱼ)/2,
    Yⱼ = Zⱼ−sⱼWⱼ.

The chosen missing-pair spin product is Yⱼ. Under the target, Wⱼ are independent, centered and symmetric with variance q. The sample average of Zⱼ lies above ρ−η tₙ/2 except with probability exp(−Ω(mₙ)) by bounded differences. Independently of which deterministic layout word is tested, the log moment generating function of sⱼWⱼ is qλ²/2+O(λ⁴) at λ=0, in natural units. Applying Chernoff at λ=(1+η/2)tₙ/q, then summing over at most Mₙ words, shows that all the chosen layouts satisfy

    Σⱼ Yⱼ / n ≥ ρ−(1+η)tₙ

on one common event Eₙ with target probability 1−exp(−Ω(mₙ)). Indeed the tail for each orientation word is at most exp(−[(1+η/2)²+o(1)] ln(2) mₙ). The Z average is common to all layouts, so it requires no union penalty. This separation of the two fluctuations supplies the coefficient q.

For each branch let B denote the marginal of its normalized absolute law on the 2n selected endpoints for *that branch's* layout. It is a product of independent singleton and pair factors, possibly connecting blocks. The two selected endpoints of each individual block are independent under B, as the associated link is absent. Let P₀ be the fair two-spin law of correlation ρ. Subadditivity and the tangent inequality for f give

    D(B ‖ P₀ⁿ) ≥ nR₀ + c( E_B Σⱼ Yⱼ − nρ ).

Indeed the target cross-entropy for that pair at mean product y is 1+b(ρ)+b′(ρ)(y−ρ). The branch marginal entropy is at most f(|y|) ≤ f(ρ)+f′(ρ)(y−ρ). Both estimates use the actual per-block expectation of Yⱼ.

Two concentration bounds hold uniformly over all choices of B. First, the sum of Yⱼ deviates from its expectation by n times a fixed positive multiple of tₙ with probability at most exp(−Ω(mₙ)), since each independent factor can change at most two summands by two each. Second, the log likelihood log₂(B/P₀ⁿ) falls below its mean by such a deviation with at most the same probability order. The target log likelihood is an affine function of ΣⱼYⱼ. The self-information under B is a sum over at most 2n independent factors with at most four states each. For the natural-log self-information of a factor with probabilities bᵢ, the moment generating function at h is Σ bᵢ^(1−h). Its second derivative for |h| ≤ 1/2 is uniformly bounded because √x ln² x is bounded on [0,1]. Jensen or a Taylor expansion at zero then bounds the centered log moment generating function by C h² for an absolute constant C. Chernoff at a small constant multiple of tₙ gives the claimed tail. Constant base conversions do not affect the exponential order.

If the mean of ΣⱼYⱼ/n under B is below ρ−(1+2η)tₙ, Eₙ has exponentially small branch probability in mₙ by the first bound. For every other branch take its cylinder of observed full strings on which

    log₂(B / P₀ⁿ) ≥ n[R₀−c(1+3η)tₙ].

The cylinder depends only on that branch's selected endpoints. It has target mass at most 2^(−n[R₀−c(1+3η)tₙ]) by change of measure and branch mass at least 1−exp(−Ω(mₙ)) by the second concentration bound.

Suppose log₂ rₙ ≤ n[R₀−c(1+4η)tₙ]. Remove the union of the high-likelihood cylinders from Eₙ. The removed target probability is at most 2^(−n c η tₙ), and every normalized absolute branch assigns at most exp(−Ω(mₙ)) probability to the remainder. Multiplication by 2^o(mₙ) still leaves o(1). The event therefore separates the target and final mixture with total variation tending to one. Since η is arbitrary, this proves the converse.

A bounded nonempty layout menu also cannot give log-count savings of order ω(√n) with vanishing TV in the positive class. Enlarge its permissible log budget to any mₙ growing slowly enough that √(n mₙ) is smaller than the claimed saving, and apply the converse. This does not identify a sharp √n coefficient for a constant menu.

### Control with a restricted pattern of switches

A large number of allowed layouts can be misleading when they all have common structure. Suppose each admitted layout permits a choice of missing-pair orientation with at most h constant runs along the n blocks, and fix such a word for each layout. For arbitrary h, including h growing with n,

    E max_{at most h runs} Σⱼ sⱼ Wⱼ ≤ 2 √(n q h).

To see this, let U₀=0, clip Uⱼ₋₁+Wⱼ into [−a,a] to get Uⱼ, and call the signed overflow dⱼ. Then

    (Uⱼ₋₁ + Wⱼ)² ≥ Uⱼ² + 2a |dⱼ|.

Taking expectations, using independent centered increments and summing gives E Σ|dⱼ| ≤ nq/(2a). The unclipped sum on any run differs from its signed overflow sum by an endpoint difference of size at most 2a. Thus the expected maximum score is at most 2ah+nq/(2a). Choose a = √(nq/(4h)).

Changing one block alters this maximum by at most two, so it fluctuates above its expectation by O(√n) in probability. In the positive model the preceding testing converse therefore rules out savings growing faster than √(nh) in log₂ term count, independently of the number of admitted layouts. Specifically, if the saving gₙ obeyed gₙ/√(nh) → ∞, repeat the argument with a threshold tₙ tending to zero satisfying √(h/n) ≪ tₙ ≪ gₙ/n. The maximum score and the common Z fluctuation are then o(n tₙ) in probability. The two branch concentration bounds have exponential order n tₙ², which diverges. The same likelihood-cylinder union gives TV tending to one.

For example, an orientation that changes once has order n choices yet cannot reproduce the leading √(n log n) saving available with an unstructured n-layout menu. This is a converse for structured menus. It leaves the best achievable constant and rate under a run constraint open.

## Connections and limitations

 The two-layer achievability step is an application of established superposition soft covering. The fixed-layout endpoint uses Wyner’s common information. [Goldfeld, Cuff and Permuter, Lemma 4](https://arxiv.org/pdf/1608.00743#page=24) · [Wyner](https://doi.org/10.1109/TIT.1975.1055346) The parameter α measures an exponential layout menu size. Constant per-layout implementation costs or any polynomial restriction on the number of layouts call for separate interpretations. The matching-specific rate region, small-budget law and numerical saturation interval are candidate results whose priority requires further literature review.
