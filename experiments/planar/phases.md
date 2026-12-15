# Exact layout phases for two noisy crossed bits

This calculation uses the [one-block rate formula](noise.md) for arbitrary noncrossing partial matchings, including singleton factors. Both requested pairs have independent binary symmetric errors of probability p. Write ρ=1−2p for the correlation and assume 0<ρ<1. The rate for a one-block decomposition is the target entropy minus the mean component entropy. The formula applies to nonnegative mixtures and, through the separate many-block argument, to signed sums of subexponential total absolute mass. The support conclusions below refer to the optimizing nonnegative one-block mixtures.

## Result

Three types of one-block components suffice. The descriptions are up to exchanging requested links and independently flipping both endpoints of either requested link. These symmetry choices are incorporated in the mixture.

* **A** directly supplies one requested link as a pair of fair bits with correlation a. The two remaining bits are independent and fair.
* **B** directly supplies a requested link with correlation u. The two remaining bits are independent with equal spin biases of magnitude √v and the same sign.
* **P** supplies the two edges AB and CD, or AD and BC, as independent fair-marginal pairs with equal correlation magnitude z and the same sign. Neither requested link is directly supplied.

Let the entries in the table denote the types with strictly positive weights. At each of the four internal boundaries use the shorter neighboring list. Listed transition points are rounded, with exact definitions below.

| Correlation range | Required types in every optimum |
| --- | --- |
| 0 to 0.167531429880 | A and P |
| 0.167531429880 to 0.233838717090 | A, B and P |
| 0.233838717090 to 0.739088161006 | A and B |
| 0.739088161006 to 0.747377325215 | A, B and P |
| 0.747377325215 to 1 | B and P |

For example, ρ=0.1 (45% copying error) and ρ=0.9 (5% error) both require P. At ρ=0.5 (25% error) every optimum excludes it. The two side pairs can supply a four-spin correlation without supplying either requested two-spin link.

In particular an optimal mixture requires a positive fraction of components by **probability mass** with no requested link at either extreme of the noise range. It excludes them strictly inside the middle interval. This is a structural assertion about the one-block optimum. The rate theorem alone does not classify the individual terms of every near-optimal signed many-block construction.

## Exact equations

Use natural logarithms in this derivation. Define

    D(t) = [(1+t) ln(1+t) + (1−t) ln(1−t)]/2,
    F(K) = max over 0≤z≤1 of Kz² − 2D(z),
    g(v) = ln cosh(L+Kv) + Lv − 2D(√v),
    M(L,K) = max(F(K), max over 0≤v≤1 of g(v)).

The maximum defining F occurs at z=0 for K≤1. For K>1 it occurs at the unique positive z with atanh(z)/z=K. The rate in bits per square is

    max over 0≤L≤1/2, K≥0 of [2ρL+ρ²K−M(L,K)−2D(ρ)]/ln 2.

All optimizers are interior in L,K. In addition to being a two-variable convex optimization, this is an implicit exact curve specified by the following small systems. Denote a=tanh L, u=tanh(L+Kv), b=u+v, c=uv, w=z². On A+B and P+B choose v to be the unique interior maximizer of g, equivalently the root of g′=0 at which g′ crosses downward, checking g(v)≥g(0).

| Active vertices | Equations for L,K, in addition to the definitions | Other feasibility conditions |
| --- | --- | --- |
| A+P | ln cosh L=F(K), 2ρ/a+ρ²/w=1 | z≤z∗ |
| A+B | g(v)=ln cosh L, 2ρ=a+(b−a)ρ²/c | M=g(v), 0≤ρ²/c≤1 |
| B+P | g(v)=F(K), ρ²=w+(c−w)2ρ/b | K>1, M=g(v), 0≤2ρ/b≤1 |
| A+B+P | L=L∗, K=K∗ as specified below | The moments lie inside the stated triangle |

At the endpoints with perfect equality or independent requested pairs the rates are respectively 1 and 0 bit per square.

## Why these are the only branches

Let (s,t)=(E[AC]+E[BD], E[ABCD]), using spins. The target requires (s,t)=(2ρ,ρ²). Averaging the two independent endpoint flips and the exchange of requested links kills every other free moment, by expansion in the binary characters. It therefore suffices to match precisely these moments. For any term with natural entropy H, write its deficit as d=4 ln 2−H. We seek the minimum of E[d] at these moments, minus 2D(ρ), converted to bits.

The support function is the maximum over terms of Ls+Kt−d. A term containing a requested link has that pair and two singleton factors. If the correlations are u,v, it has t=uv and deficit at least D(u)+2D(√|v|). The first bound follows by conditioning on the pair parity. The second follows by arithmetic–geometric mean in the power series of D applied to the two singleton biases. For L,K≥0 the maximum can use u,v≥0. Maximizing first over u yields ln cosh(L+Kv) at u=tanh(L+Kv). This gives g(v), with the maximizer attained by the indicated branches.

A term with neither link is a product of two side-pair laws, completing a missing side by independent singletons. For one such pair with means x,y and parity mean z, its entropy deficit is at least

    D(z) + [(x+y)²/(1+z)+(x−y)²/(1−z)]/4
    ≥ D(z)+(x²+y²)/(2(1+|z|)).

Condition on parity and use D(t)≥t²/2, taking zero-weight conditional classes as zero. If the other pair has moments x′,y′,z′, the coefficients of s and t are products of the respective means and parity moments, with the x,y labels put in corresponding order. Apply twice-product ≤ sum of squares to each product. Since L≤1/2, the terms involving x,y and x′,y′ cannot increase the objective. The result is at most F(K), attained by P. For L<1/2 and K>1, equality requires zero means and equal signed parity moments of magnitude z. This proves the support function formula on the indicated strip.

The derivative

    g′(v)=K tanh(L+Kv)+L−atanh(√v)/√v

has the continuous right limit K tanh L+L−1 at zero and tends to negative infinity at one. It is strictly concave on (0,1), because tanh is concave on nonnegative inputs and atanh(√v)/√v has a positive-coefficient power series with strictly positive second derivative. Thus at most one interior local maximum of g is possible. The only active moment points are A=(a,0), B=(b,c) and P=(0,w). A pure B cannot give the target because u=v would imply atanh(v)=atanh(√v)/√v by its two stationarity equations, impossible at 0<v<1.

## The dual strip suffices

Minimize M−2ρL−ρ²K on 0≤L≤1/2, K≥0. Existence follows since F(K)≥K−2 ln 2 and ρ<1. The subdifferential of M is the convex hull of active moment vectors, since M is a maximum of affine functions over a compact set. At K=0 every active point has t=0, so increasing K improves the objective. At L=0 every active point has s=0. Indeed for v>0 one has ln cosh(Kv)<Kv when K>0, so the direct value is strictly below F by using z=√v. Thus increasing L improves the objective at that boundary.

At L=1/2, an optimum would require an active convex combination with t=ρ² and s≤2ρ. First exclude P. If the maximizing z²≥0.4, compare a direct branch u=1, v=z² to F. Its advantage is (1+z²)/2−ln 2>0. Otherwise F≤0.4²/(3(1−0.4))<0.09<ln cosh(1/2). Here at a parity optimum with K>1,

    F = −z atanh z − ln(1−z²)
      = Σ_{j≥2} [(j−1)/(j(2j−1))] z^(2j).

A single active B has s>2√t. If A and B coexist at L=1/2, then v<0.462<a. For the elementary check, at K=0.9722 one has g(0.462)−g(0)>0.000034, g′(0.4)>0.012 and g′(0.462)<−0.00016. Thus a tie requires K<0.9722 by monotonicity of g(v) in K for v>0. Strict concavity of g′ and the two derivative signs exclude all v≥0.462 at K=0.9722 and hence at smaller K. Along the segment AB, s=a+(b−a)t/c. Since a(b−a)−c=(u−a)(a−v)>0, its value exceeds 2√t throughout. This contradicts the required boundary conditions.

The optimum therefore occurs strictly inside the strip. Its active moment vectors average to (2ρ,ρ²), proving attainment by the branches in the rate formula. There must be at least two distinct active types with positive weight. Each optimal dual pair is unique. Any primal optimum has to saturate every optimal supporting plane. A positive-weight B pins L and K through atanh u=L+Kv and atanh(√v)/√v=L+Ku, since u≠v. In the absence of B, the P and A parameters z and a pin K and L respectively. Continuity of this pair on 0<ρ<1 follows from uniqueness and uniform coercivity on compact subintervals.

## Locating the two intervals with all three types

If A and P tie with positive score, write

    K(z)=atanh(z)/z,  T(z)=K(z)z²−2D(z),
    L(z)=acosh(exp T(z)).

Both K and L strictly increase with z, as T′(z)=K′(z)z²>0. At these multipliers the difference g(v)−g(0) strictly increases in z for each fixed v>0, by differentiating the log cosh difference. There is precisely one triple contact. It is specified by

    g(v∗)−g(0)=0,   g′(v∗)=0,   0<v∗<1,
    z∗ ≈ 0.702409874841500,   v∗ ≈ 0.669794811651091.

For existence, the interval checker encloses z∗ between 0.7024098748414999857928 and 0.7024098748414999857930. At both endpoints and throughout this bracket, g′ is positive at 0.669794811651091410 and negative at 0.669794811651091420. This traps the unique interior maximum in that interval. At the lower z the maximum difference is negative by a midpoint evaluation plus an upper bound on the derivative times the interval length. At the upper z the midpoint difference is positive. Continuity supplies equality and strict increase excludes a second contact. In particular L∗<1/2. For z<z∗ the only tied maximizers at these parameters are A and P, and for z>z∗ the A and P tie cannot be optimal because B has greater score.

At z∗,v∗ take the triangle with vertices A=(a,0), P=(0,w), B=(b,c). The boundary intersections with (2ρ,ρ²) occur at

    r0 = a/(1+√(1+a²/w))                       [AP]
    r1,r2 = (1 ∓ √(1−a(b−a)/c)) / ((b−a)/c)    [AB]
    r3 = (c−w)/b + √(((c−w)/b)²+w)             [PB].

Here 0<a<v∗<u<1, 0<w<c and 0<r0<r1<r2<r3<1, checked by intervals. The triangle inequalities in the target coordinates are 2ρ/a+ρ²/w≥1, 2ρ≤a+(b−a)ρ²/c, and ρ²≤w+2ρ(c−w)/b. Thus triple parameters are optimal precisely on [r0,r1] and [r2,r3]. The three positive weights in the interior of either interval are the unique barycentric coordinates. At each endpoint exactly one weight vanishes.

Below r0, the AP formula gives the entire interval by taking z from zero to z∗. Indeed ρ=a/(1+√(1+a²/z²)) increases continuously from zero to r0, since it is strictly increasing separately in a and z. No AP optimum can lie above r0. On each of the remaining two open intervals there are only the alternatives AB and BP. They cannot interchange away from triple equality. To see this, take a sequence of AB optima converging to an interior point of such an interval. A remains active by continuity, and B cannot disappear into v=0 because the target has ρ²>0. Thus the limit also has AB. Similarly any BP limit retains P, and losing B at v=0 would force AP or triple equality, excluded. These are disjoint relatively closed alternatives on a connected interval. At r1 the unique edge weights are AB, forcing AB immediately to its right and hence throughout (r1,r2). At r3 the unique edge weights are BP, forcing BP throughout (r3,1).

The proof isolates four transitions without fitting a grid of optimal decompositions. [Integer interval checker](phases.py) uses natural logarithms via the odd atanh series with a geometric remainder, exponentials via a Taylor upper tail, and exact integer square-root enclosure. Its floating-point display is for readability only. The branch classification relies on the preceding one-block formula. Priority of the layout-specific result remains unverified.

## An operational consequence for inter-block layouts

Let π be the unique barycentric weight of P, taking π=0 where it is absent. For any fixed ε>0 call a many-block term atypical if the fraction of its blocks that contain neither requested edge differs from π by at least ε. A product on global partial matchings determines a list of one-block marginals together with a discrete layout tag recording whether a requested edge occurs within each block. Normalize absolute values first for signed terms. A cross-block edge leaves just a singleton marginal on its endpoint at each block. The set of tagged distributions is a finite union of compact sets.

For any average of these tagged component laws equal to the target, attainment of the optimal entropy forces P-tag mass π. Optimizing with that tag mass constrained outside the open ε-interval around π therefore gives a strict entropy gap by compactness. This gap persists uniformly on a sufficiently small neighborhood of the target by taking convergent subsequences of convex combinations of the tagged law, entropy and tag indicator. It applies to each atypical branch whose mean block marginal lies in that neighborhood. For all other atypical branches the empirical target type has exponentially small probability. The original strong converse test now applied only to the atypical terms produces an event of target probability 1−exp(−Ω(n)) whose mass from the atypical terms is exponentially small at any rate sufficiently close to the optimum, including subexponential total absolute mass.

Consequently all near-optimal nonnegative codes with vanishing error assign probability mass tending to one to the branches inside the ε-interval. Every such signed code must have at least one branch in the interval, although canceling duplicate terms preclude the positive-mass conclusion in general. This also excludes restricting every term to too many or too few blocks without direct links by any fixed margin. In particular the nonzero P phases force a strict rate loss if every block in every term must use a requested edge.

The same argument excludes branches with total mutual information at their cross-block edges at least εn. Product factorization gives the exact identity H(B)=Σ H(B_i)−Σ I(edge endpoints), with the latter sum taken only over edges joining distinct blocks. For near-target mean marginals, this subtracts a strict entropy gap from the usual subadditivity bound. Thus cross-block edges can appear in an optimal positive code, but the average mutual information they carry per block vanishes on branches whose total mass tends to one.

## Exact layout budget at the unrestricted optimum

The [layout rate region](layout.md#rate-region) makes it possible to read off the least layout exponent α∗ attaining the full rate, for all 0<ρ<1. Let the three unique weights be λ_A, λ_B, π, with zeros for missing types. In this paragraph H is in bits. Write D₀ for the probability law on four spins with density relative to uniform

    1 + [(λ_A a + λ_B u) AC + λ_B v BD + λ_B uv ABCD]/(1−π).

Write P₀ for the law with density 1+w ABCD, omitting this term when π=0. For the true target X,

    α∗ = H(X) − (1−π) H(D₀) − π H(P₀).

Indeed one must minimize I(X;layout) over optimal decompositions. Average over simultaneous endpoint flips of the requested pairs and over their exchange, transforming the layout too. This preserves optimality and cannot increase the information, since H(X) is fixed and conditional entropy is concave in the joint distribution. A direct AC layout then has law D₀ by the type classification. BD exchanges the links. The side layouts each have law P₀ after averaging the flips. Their relative weights do not affect the expression. The active types have genuine pair dependence on their indicated edges, so none can be relabeled with a different matching to reduce this cost. Ignoring additional labels is already allowed. This gives equality.

As ρ decreases to zero, α∗ is asymptotic to ρ²/ln 2, half of the total term rate to leading order. In the AP phase the series for F gives L asymptotic to z²/√3. The AP equations give a asymptotic to 2ρ and π=ρ²/z²=O(ρ). Therefore D₀ has deficit asymptotic to 2ρ²/ln 2 and P₀ contributes only O(ρ³) after weighting. Subtract the target deficit, asymptotic to ρ²/ln 2. This expansion takes the large-block limit first. The [shrinking-signal analysis](weak.md) uses a different order of limits.
