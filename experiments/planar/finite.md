# How many components does changing the wiring save?

We want to copy two bits across a square. Each copy sometimes flips. If we draw both links they cross, which is forbidden inside one component of the [model](noise.md). Can a mixture get closer to the right distribution if each component can choose a different link?

    Target                First component       Second component
    A   B                 A   B                 A   B
     ╲ ╱                   ╲                       ╱
      ╳                     ╲                     ╱
     ╱ ╲                     ╲                   ╱
    D   C                 D   C                 D   C
    both links            AC in all squares     BD in all squares

In our two-term construction, flip one fair coin for the entire group of squares. Keep the selected link in every square and make it more reliable than the target. Draw the other two bits independently. A fixed layout can still change the probabilities in each component, but it must use the same set of links throughout. The comparison below allows **every** noncrossing fixed pairing, including links between different squares.

We count terms needed to reach a given total variation (TV) distance from the joint law. TV is the largest absolute error in probability over all events. Lower bounds here hold for arbitrary signed coefficients, even with unbounded cancellation. The upper bounds use only nonnegative terms. The order of the ports and the restriction to a single global sum of products are essential.

| Squares | Pair correlation | TV tolerance | Variable layout | One fixed layout |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1/2 | 15% | **2** | **3** |
| 1,024 | 1/128 | 3% | **2** | **at least 6** |
| 4,096 | 1/256 | 3% | **2** | **at least 10** |

These are selected, reproducible examples. The last two deliberately reduce correlation as the problem grows. Their thresholds do not describe the scaling at fixed noise. The [weak-signal theorem](weak.md) gives a regime where two terms suffice at a fixed tolerance and every fixed layout needs at least linearly many.

## Two squares at 25% readout noise

Take two four-port blocks. In each, two independent fair bits A and B are copied to C and D, each flipping independently with probability 1/4. Compare two-term models for the joint law of all eight bits. A term is a product of arbitrary real pair tables on one noncrossing partial matching and arbitrary unary tables elsewhere. The final sum must be a probability distribution. A fixed layout requires both terms to use the same matching. Varying the layout lets each term choose a matching.

* **Two variable-layout terms achieve total variation 603/4096, about 0.14722.** Both terms use nonnegative probabilities.
* **Every two-term fixed-layout model has total variation at least 77/500, or 0.154.** This includes signed coefficients of any size and all interblock edges allowed by planarity.

Thus the gap is at least 0.00678 in TV. The minimum component counts are exact throughout the tolerance interval [603/4096, 77/500). The optimum errors themselves could differ from the displayed bounds. Any one-term model is a fixed-layout model and can be padded with a zero term. The explicit variable-layout formula was selected after exploring the parameter space. This is a representation comparison for a specified distribution, with a uniform lower bound against all fixed choices. Direct generation from the two bits and their flips is inexpensive.

### The two constructions

Use spin labels ±1. With probability one half, retain the AC edge in both blocks, setting its correlation to 11/16 with fair marginals and drawing all other bits independently and fairly. With the remaining probability retain BD in both blocks instead, with the same parameters. Thus each term has just two edges. An edge xy of correlation t contributes a factor 1+txy to density relative to the uniform distribution. The verifier sums absolute errors at all 256 outcomes using rational arithmetic and divides by two.

For three terms on one fixed layout, keep AC in both blocks at the true correlation. Condition on B in block one, drawing its D correctly in both cases. If B is positive, make B and D in block two independent fair spins. This uses one term. If B is negative, further split on B in block two and draw its D correctly. This uses two terms. The three weights are 1/2, 1/4 and 1/4. Only the first case has error, giving overall TV (1/2)(1/4) = 1/8.

### Reducing all fixed competitors to a rank bound

A fixed matching must miss at least one requested diagonal per block. Retain a missed diagonal from each block and marginalize onto the four retained ports. The only surviving pair edges connect the two blocks. Orient the two retained target pairs across a cut so all such actual edges lie within sides. One interblock edge fixes the orientation of the second pair given the first. Two interblock edges necessarily give consistent requirements since they match opposite endpoints. For more blocks, a [selection argument](#a-rank-cut-retaining-one-noisy-pair-from-every-square) gives a suitable cut.

Each term now factors as a function of the row pair times a function of the column pair. The projected model Q therefore has rank at most two and total mass one. Relabeling endpoints of the target gives in binary order

    P = (1/64) [[9,3,3,1],
                [3,9,1,3],
                [3,1,9,3],
                [1,3,3,9]].

The target is symmetric under simultaneous permutations of rows and columns preserving Hamming distance. Marginalization can only decrease total variation. It suffices to lower-bound half the entrywise absolute distance between P and every real rank-at-most-two matrix of total mass one.

### An exact interval certificate for the rank bound

Choose a two-dimensional subspace of the right kernel of Q. In a four-by-two basis matrix choose two rows of largest absolute two-by-two determinant. Change basis so these rows form the identity. Every other coefficient then belongs to [−1,1] by Cramer's rule. Up to the Hamming symmetries there are two choices of pivot positions, adjacent or opposite vertices of the binary square. Order the remaining positions consistently. The kernel vectors have form

    v = (x, y, ax+by, cx+dy),  with  a,b,c,d in [−1,1].

For each target row choose any such nonzero v separately and define D(v) = max over coordinates of max(7vᵢ, −13vᵢ). The vector w = 91v/(10D(v)) has entries in [−0.7,1.3]. The assembled matrix of row tests W satisfies ⟨W,Q⟩=0. Since P and Q each sum to one, subtracting 0.3 from every test entry leaves the pairing with P−Q unchanged. Hence

    2 TV ≥ ⟨W−0.3,P−Q⟩ = ⟨W,P⟩.

We can also use the zero vector for a row. On each box of possible a,b,c,d, test a fixed finite collection of integer directions (x,y). The verifier uses the unscaled integer rows of 64P. For each row and direction, lower-bound the ratio (64P)ᵢ·v / D(v) by the minimum at the four corners of the range rectangle of the last two entries of v whenever the numerator is positive throughout. Indeed for a nonnegative proposed lower bound L, the numerator minus L times D is concave, so it suffices to check vertices. Rounding each bound down in units of 1/100000 and taking the strongest nonnegative one per row remains valid. Let S be the sum of the four resulting integers. A box is certified when 91S ≥ 19,712,000, since then 91S/(10·64·100000) ≥ 2·77/500. Uncertified boxes are halved along all four coordinates, with all children checked. Endpoints and tests use integers throughout.

Run `python finite.py` from this directory. The verifier covers 10,193 boxes for adjacent pivots and 27,889 for opposite pivots, including their ancestors. It checks only the analytic inequality on the full parameter domain. No numerical optimizer output is used.

## A rank cut retaining one noisy pair from every square

Fix a global noncrossing partial matching on n consecutive four-port blocks. Form a multigraph with all 2n requested diagonals as vertices. For each actual matching edge, connect the two requested diagonals containing its endpoints. A directly present diagonal gives a loop. Maximum degree is two, counting loops twice.

We can retain one requested diagonal per block so the induced graph has only paths, isolated vertices and even cycles.

* Skip every loop and retain its blockmate. Two diagonals in a block cross, so only one can be a loop. The actual chord encloses just one endpoint of the other diagonal on the short arc. This endpoint is necessarily unmatched by planarity, so the forced retained diagonal has degree at most one and belongs to no cycle.
* Each remaining odd cycle of length at least three is a separate connected component. A cycle containing both diagonals of one block is broken by every selection. Every other odd cycle touches at least three distinct blocks, all freely choosable. A block touches at most two cycles because it has two diagonals and cycles are vertex-disjoint. In the bipartite incidence graph, each collection of s such cycles therefore touches at least 3s/2 blocks. By Hall's marriage theorem assign a distinct block to each such cycle, and skip the diagonal from the cycle in that block. Fill all remaining choices arbitrarily.

After marginalizing onto the retained pairs, an edge with its other endpoint removed contributes a unary factor or scalar. Orient each remaining requested diagonal with one endpoint on the row side and one on the column side. Propagate orientations along each path or even cycle so each retained matching edge lies within one side. Indeed each traversal of a requested diagonal switches sides, and each traversal of a layout edge preserves sides. The assignment closes on every even cycle, including parallel edges.

On this cut, every term has matrix rank at most one. An r-term sum has ordinary rank at most r, irrespective of signs and cancellations. The projected target is still n independent noisy binary copies, since endpoints within a target pair are interchangeable. Marginalization cannot increase total variation. The cut may depend on the fixed layout. The argument requires disjoint consecutive four-port blocks in cyclic order and allows arbitrary matching edges between blocks.

## Two terms on thousands of squares

For the remaining examples put ρ = 1/d. The two terms again keep either every AC link or every BD link. The retained link has fair marginals and correlation τ = 2ρ/(1+ρ²). All other spins are independent and fair. Let S be the sum of the AC products and T the sum of the BD products. Write η = atanh ρ. Since τ = tanh(2η), dividing the two-term law Q by the true law P gives

    Q/P = (1+ρ²)^(−n) cosh(η(S−T)).

TV equals the expectation under P of the positive part of 1−Q/P. Under P the integer k = (S−T)/2 is a sum of n independent steps in {−1,0,1}. Its mass at k is coefficient n+k in

    (a+b x+a x²)^n / (4d²)^n,    a=d²−1,   b=2(d²+1).

The verifier uses the recurrence from differentiating this polynomial, starting with coefficient a^n. It sums from k=0 outward by symmetry, stopping when Q/P reaches one. The cosh is rational because exp(2η)=(d+1)/(d−1). An independent calculation counts the agreements on AC and BD separately for 36 small test cases.

### A lower bound for every fixed layout

Use the rank cut above. Write P for the projected target on n pairs (Xᵢ,Yᵢ), Q for the projected probability law of rank at most r, N=2^n and U for the law of independent uniform row and column indices. Let E be the event of at most k=floor((n−1)/2) agreements. Set

    u = U(E),     v = P(E),     z = binomial(n−1,k)/2^n,
    C = (1−v)/(1−u−z).

Here u and v are binomial lower tails with success probabilities 1/2 and (1+ρ)/2. For n≥2 the denominator is positive. The following bound suffices.

    TV(P,Q) ≥ u−v−(rC−1)z.

First scale down each row with mass above C/N to that cap. Then apply the same operation to the **resulting** column masses. Write Q' = h Q, where h(x,y) is the product of row and column multipliers in [0,1]. Its rank is still at most r. If the removed mass is ℓ, the sum of the mean row and mean column reductions in multiplier, each averaged uniformly, is at most ℓ/C. This follows separately at each step since a scaled row or column started that step above the cap.

Both row and column sums of NQ' are at most C, hence its operator norm is at most C and its nuclear norm is at most rC. Rotate by the orthonormal Walsh basis on each side. Its diagonal entries then equal the sums of Q'(x,y) times the characters χ_J(x)χ_J(y), where χ_J is the product of spins indexed by the subset J. Their absolute sum is bounded by the nuclear norm, by testing against a diagonal matrix of signs. The empty character alone contributes 1−ℓ.

Expand the indicator of E in characters of the products XᵢYᵢ. Its constant coefficient is u. Every other coefficient has magnitude at most z. Indeed condition on all coordinates except one indexed by the character. The two choices cancel unless exactly k of the other n−1 coordinates agree, and in that case the magnitude after averaging the one coordinate is 1/2. Consequently

    Q'(E) ≥ (1−ℓ)u − (rC−1+ℓ)z.

Use the test function 1−h+h·1_E in [0,1]. Its Q expectation is ℓ+Q'(E). Under P every row and column is uniform in its marginal and has conditional probability 1−v of the complement of E. The P expectation is therefore at most v+(1−v)ℓ/C, since 1−h is bounded by the sum of the two multiplier reductions. Subtract. The coefficient of ℓ vanishes by the choice of C. This proves the bound.

| Squares | Two switched terms, TV | Fixed terms ruled out at TV ≤ 3% | Fixed TV lower bound |
| ---: | ---: | ---: | ---: |
| 1,024 | 0.0296211 | 5 or fewer | > 0.0346 |
| 4,096 | 0.0296268 | 9 or fewer | > 0.0368 |

Run [finite.py](finite.py) once for both parts. Only the printed decimal summaries use floating point. The large examples have p very close to one half. Neither the number of terms nor the counting time measures the runtime of a general sampler.
