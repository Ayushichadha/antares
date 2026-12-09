# Exact-quota sampling under observation noise

Choose a uniformly random subset of exactly six of twelve items. Each recorded inclusion bit is independently flipped with probability 1%. Every recorded pattern now has positive probability. Compare two flat models for the joint law. Both sum product Bernoulli laws with a common latent index. One requires nonnegative mixture weights, and the other allows signed weights but must still produce the correct nonnegative probability in every cell. Positive components can have arbitrary coordinate-specific Bernoulli probabilities.

| Result under 1% flips | Value |
| --- | ---: |
| Minimum number of nonnegative components for exact modeling | 924 |
| Verified sufficient signed components | 13 |
| Lower bound on total variation for any 13 nonnegative components | 0.3833844 |
| Sum of absolute weights in this signed certificate | 24,357.57 |

This is a representation benchmark for dependent binary observations. A count-aware sequential sampler draws from the same law in twelve decisions plus the noise draws. In particular, neither the component count nor its ratio measures sampling speed or minimum program size. The signed expansion has substantial cancellation, which matters for finite precision or sampling with signed weights. No training, likelihood fitting or runtime comparison is needed for these claims.

## Exact and approximate positive bounds

Write A for the quota layer. All its points have the same noisy probability a. A strong mode has higher probability than the sum of its single-bit neighbors' probabilities. For any positive product mixture, each strong mode must be strong in at least one component by linearity. A strong mode of a binary product law must maximize each coordinate's probability strictly, so each product can supply at most one. Direct averaging over true subsets gives a ratio of 1.181094965 between each quota point's probability and the sum of its twelve neighbors. This supplies 924 strong modes. The original hidden subset, followed by the independent flips, gives exactly 924 positive components. The strong-mode counting theorem is established prior work. [Montúfar and Morton](https://doi.org/10.1137/140957081)

For the approximation bound, choose a mode of each candidate product component and call their union U. For a single product with probabilities p_i, the difference between even and odd probabilities is the product of (1−2p_i). Its magnitude is at most the probability of a mode, since |1−2p_i| ≤ max(p_i,1−p_i). The parity of a selected mode is the more likely parity, except at a tie where both parity classes have probability one half. Thus in the quota parity class the probability remaining after removing the mode is at most the opposite-parity probability. If the selected mode lies outside A but has the same parity as A, its removal leaves A intact. Consequently Q(A outside U) ≤ Q(outside A) for the entire candidate mixture Q. The function equal to +1 on A outside U, −1 outside A and zero elsewhere has expectation at most zero under Q. Its expectation under the target is at least 2P(A)−1−r a. Its range has length two, yielding the tabulated total variation bound for r=13; P(A)=0.889642724.

## How the number of components scales

Fix a fraction 0<q<1. Sample k labels uniformly without replacement from d positions, with k/d→q. Independently record 1 with probability b at the selected positions and a elsewhere, where 0≤a<b≤1. The objects being approximated are the joint laws of all d **recorded** bits. Let R be the infimum exponential rate in bits per position for which positive mixtures of at most 2^(dR+o(d)) product laws can achieve vanishing total variation. Write h for binary entropy in bits. Put

    p = (1−q)a + qb
    v = (1−q)a(1−a) + qb(1−b)
    e = (1−sqrt(1−4v))/2
    q' = (p−e)/(1−2e).

For 0<v<1/4 the following two operational rates are

| Product components allowed | Infimum rate for vanishing total variation |
| --- | --- |
| Any coordinate-specific Bernoulli probabilities | h(p)−h(e) |
| The original detector on a selected k-subset | h(p)−[(1−q)h(a)+qh(b)] |

The second rate can be strictly larger. Replacing the detector in a *marginal simulator* can therefore save exponentially many latent components. The replacement need not preserve a physical sensor's calibration, conditional observations given a true selected subset, or the original subset itself. The sampler that knows the quota already has a simple sequential implementation.

## A different detector can need fewer mixture components

A thinning process selects 36% of the positions, then independently keeps each selected one with probability one half. Take (q,a,b)=(9/25,0,1/2). Then p=0.18 and v=0.09. A symmetric detector with 10% flips and a 10% quota has the same mean and count variance. The optimal latent-component exponent falls from **0.320077** with the original detector to **0.211081** when its parameters may change. The following are total variation distances between the two full, uncompressed output laws; they are exactly their count-law distances by exchangeability.

| Positions | 50 | 200 | 800 | 3,200 |
| --- | ---: | ---: | ---: | ---: |
| Distance | 0.039250 | 0.019116 | 0.009508 | 0.004748 |

At d=3,221, rounding the original and replacement quotas to 1,160 and 322 gives TV 0.010073. Finite errors can vary with rounding. As a full-support control, take (q,a,b)=(7/16,1/10,1/2) and (q',e)=(1/8,1/5). The rates are 0.147238 and 0.126620, with count TV 0.018571 at d=16 and 0.000968 at d=4,096. The component exponents are asymptotic and these distances do not measure a sampled finite codebook.

### A finite comparison at the same budget

Choose exactly seven of twenty items. Independently record each chosen item with probability one half, with no false positives. A model storing 190 possible seven-item subsets may choose its subsets and weights optimally. Its total variation error for the recorded bits is at least **0.18244485**. Instead take all 190 two-item subsets with equal weights and independently flip every bit with probability 0.1. This explicit model has error **0.05898989**. Thus a different interpretation of the same number of hidden templates reduces the error by more than a factor of three. Sampling a true seven-item subset afresh also generates the observations exactly, without a template library.

For the 50-item example above, a single product that records each bit independently with probability 0.18 has error 0.118956735. Even one million original 18-item templates have error at least 0.125256483. This simple product misses the dependence between items and has limited accuracy. The explicit five-item symmetric detector uses 2,118,760 templates to attain 0.039249898. Even ten million original templates have error at least 0.039842355.

The lower bounds follow because an original k-item template can cover at most binomial(k,w) recorded patterns of weight w. Given w, the target is uniform on binomial(d,w) patterns. Thus M original templates must miss at least the fraction max(0,1−M binomial(k,w)/binomial(d,w)) on that layer. Average over the target count law. The upper bounds are exact TV between explicit exchangeable models, computed with rational count probabilities in the verifier. These comparisons concern the marginal distribution of recorded bits. The replacement's hidden templates cannot be used to infer which items were originally selected. [Exact finite checks](readout.py)

## Proof of the rate formula

**Concentration and exchangeability.** Put p_d=a+(k/d)(b−a) and v_d=a(1−a)+(k/d)(b(1−b)−a(1−a)). The recorded count K is a sum of independent binomials with parameters (d−k,a) and (k,b), even after averaging over the selected positions. Its mean is dp_d and variance dv_d. Conditional on K, the output is uniform on that layer. For |K−dp_d|≤d^(2/3), each word therefore has probability at most 1/binom(d,K)=2^(−d(h(p)−o(1))) uniformly. The complement has probability o(1) by Chebyshev. Every product law with parameters tᵢ has entropy ∑h(tᵢ); self-information has variance O(d) uniformly because t(1−t)log²(t/(1−t)) is bounded with continuous endpoint limits. It admits a set of size at most 2^(∑h(tᵢ)+dη) holding probability 1−O(1/(dη²)) for every fixed η>0.

**Converse for the original detector.** Every allowed component has entropy d[(1−k/d)h(a)+(k/d)h(b)]. Take the union of the preceding high-mass sets over all components. Below the stated rate this union has vanishing target mass by the layer bound, while any allowed mixture places 1−o(1) on it. This gives TV→1 at rates strictly below the original-detector threshold.

**Converse for arbitrary parameters.** Let g(w)=h((1−√(1−4w))/2) on [0,1/4], an increasing concave function. Indeed g'(w)=2 atanh(s)/(s ln 2) for s=√(1−4w), and atanh(s)/s increases with s by its series. Fix R<h(p)−g(v). Choose positive δ and η with v+δ<1/4 and R+g(v+δ)+2η<h(p). For components whose total count variance is below d(v+δ), Jensen gives entropy at most d g(v+δ). Their typical-set union U has negligible target mass in any centered window W={|K−dp_d|≤c√d}, with c>0 fixed; each low-variance component assigns o(1) outside U. Every other component puts at most 2Φ(c/√(v+δ))−1+o(1) in W, uniformly in its mean. Berry–Esseen applies with standardized third absolute moments O(d^(−1/2)), since a centered Bernoulli has |third absolute moment| at most its variance, and a normal interval of fixed length has largest mass when centered. The target mass in W tends to 2Φ(c/√v)−1 by the same bound. Its excess on W outside U is bounded below by the strictly positive gap between the two limits. This proves failure of vanishing TV for unrestricted mixtures below threshold. The argument gives no strong converse for this class.

**Achievability for a prescribed detector and type.** Draw the desired number M of latent subsets independently from the uniform quota law, and average their conditional products. To bound expected TV, truncate each product cell to zero when its probability exceeds 2^(−d(H₀−η)), with H₀ the limiting conditional entropy per position. Also discard the output layers outside |K−dp_d|≤d^(2/3). Together these remove o(1) mass by the self-information variance bound and count concentration. There are at most 2^(d(h(p)+o(1))) remaining words. For the resulting empirical output law the sum of cell variances is at most 2^(−d(H₀−η))/M, by bounding each second moment by its truncation ceiling times its first moment. Cauchy–Schwarz over the retained words bounds expected TV by o(1) plus one half the square root of 2^(d(h(p)−H₀+η+o(1)))/M. Thus every rate strictly above h(p)−H₀ is achievable using normalized original products. This is a special case of constant-composition soft covering. [Yagli and Cuff, Theorem 2](https://arxiv.org/abs/1801.00714)

**Achievability with a replacement detector.** The identity p(1−p)−v=q(1−q)(b−a)²>0 implies e<p<1−e. Select k' as a nearest integer to d(p_d−e)/(1−2e); eventually it lies in [0,d], with k'/d→q'. Use a symmetric flip channel of error e. Its count has mean within one of dp_d and variance dv. Both output laws are exchangeable, so joint TV equals count TV. Their count TV tends to zero, as shown below. The replacement's conditional entropy is h(e) and its limiting recorded mean is p. Applying constant-composition soft covering to it and using the triangle inequality proves the unrestricted upper bound. Jensen's inequality shows g(v)≥(1−q)h(a)+qh(b), strictly if a(1−a) differs from b(1−b). Known rate statements for soft covering use the prescribed channel. The replacement realizes an optimum over heterogeneously parameterized nonnegative product mixtures; priority of the converse allowing arbitrary product components remains open.

**Why matching count moments is enough here.** For a sum of independent Bernoullis with parameters tᵢ, mean μ_d and total variance σ_d² satisfying σ_d²/d→v>0, Fourier inversion gives, uniformly in integer j,

    √d · Pr(K=j) = exp(−(j−μ_d)²/(2dv)) / √(2πv) + o(1).

For the centered characteristic function at u/√d, Taylor expansion of its logarithm on bounded u gives −σ_d² u²/(2d)+O(|u|³/√d), uniformly in the Bernoulli parameters. On the full inversion interval |u|≤π√d, each uncentered factor has modulus ≤exp(−2tᵢ(1−tᵢ)sin²(u/(2√d))). The product is dominated by exp(−c₀u²) for a constant c₀>0 and all large d, since σ_d²/d→v. Dominated convergence in Fourier inversion gives the uniform approximation above. The two count laws have mean difference O(1) and the same limiting v. Their local normal probabilities differ uniformly by o(1/√d). Summing over |j−dp_d|≤C√d gives o(1) for each fixed C, and the two tails have total mass O(1/C²) by Chebyshev. Let C tend to infinity after d. Exchangeability lifts this approximation to the entire joint law. For exactly matched count means and variances, the translated-Poisson bound gives a second route to the count-law limit. [Daskalakis and Papadimitriou, Theorem 6](https://arxiv.org/abs/1306.1265)

**Balanced quota control.** For a balanced quota with symmetric flips and a subexponential number of components, take the variance cutoff up to 1/4 in the converse. The fair independent-coin law attains the resulting limiting optimum. To see this, divide the target count probabilities by their fair-binomial counterparts. Their ratio is symmetric and log-concave by Newton's inequalities: the target probability generating polynomial is a product of real-rooted linear factors, and its binomial-normalized coefficients are log-concave. Consequently its maximizing TV event against fair coins is a centered count interval. Both normalized count distributions converge uniformly in their distribution functions to the centered normals with variances e(1−e) and 1/4, respectively (Berry–Esseen). Both joint laws are exchangeable, so their full TV equals their count TV. This matches the supremum of the converse over interval half-widths a. For the smaller class of mixtures whose coordinates have identical bias within each component, Wang already gives a general finite-size fair-coin optimality criterion that applies here. The subexponential converse above permits different biases at every site of each component. [Wang](https://doi.org/10.5281/zenodo.23930804)

## Signed construction and control

Use d+1 rational probabilities p_j=j/d. A signed mixture of the i.i.d. Bernoulli product laws with these probabilities can realize any exchangeable joint law. Indeed, it suffices to match the d+1 joint inclusion moments of orders 0 through d: ordinary inclusion-exclusion recovers every cell probability. For a quota k the inclusion moment at order t is binomial(k,t)/binomial(d,t). Lagrange interpolation at the p_j gives signed weights matching all these moments. The independent flip channel sends each product probability p to e+(1−2e)p, preserving those same weights. Finite signed representations of exchangeable laws are classical. The interpolation above provides explicit Bernoulli parameters for this example. [Kerns and Székely](https://doi.org/10.1007/s10959-006-0028-z)

Related polynomial and tensor decompositions for fixed-weight symmetric states are established. [Chen et al.](https://doi.org/10.1103/PhysRevLett.105.200501)

**Numerical cost of using signed i.i.d. components.** For an outcome of weight w use the statistic f(w)=(−1)^(d−w) binomial(2d,2w)/binomial(d,w). Under the product model with common success probability p, its expectation is the Chebyshev polynomial T_d(2p−1), of magnitude at most one. To check this identity set cos θ=√p and expand the real part of (cos θ+i sin θ)^(2d). Hence the magnitude of the statistic's expectation under the target lower-bounds the total absolute weight of every signed i.i.d. mixture representing it. At twelve bits and 1% flips this certified lower bound is **2,341.15**. The specific rational construction costs 24,357.57. The lower bound assumes equal coordinate probabilities within each component; heterogeneous signed components might cost less. This makes basis choice and conditioning important before interpreting low rank as practical.

The sequential control includes the next item with probability (remaining quota)/(remaining items) and flips the resulting bits independently. The verifier checks its clean probability at every outcome, checks the signed model against a separate direct noisy-subset formula, and verifies every mode inequality by rational arithmetic. Literature priority of the converse for arbitrary heterogeneous components remains open. This benchmark uses a different model and target from the planar rewiring experiment.

For balanced quotas at 1% flips the subexponential-component limiting TV is 0.648486254. The fair-coin TV at dimensions 64, 256 and 512 is respectively 0.647099765, 0.645199743 and 0.645043514 by exact count convolution. Lattice rounding makes convergence nonmonotone. Run `python quota.py` and `python readout.py` in this directory. The readout comparison is asymptotic and its finite numerical checks compare the full, uncompressed output laws. One CPU-only replay used 0.19 user CPU seconds. The verifier uses standard Python.
