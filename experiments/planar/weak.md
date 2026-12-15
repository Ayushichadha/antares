# When the signal in each square shrinks

Take the [noisy squares](noise.md), but now set the correlation ρ = 1−2p = c/√n for fixed c>0 and n sufficiently large. A single noisy link becomes nearly indistinguishable from independent bits. The sum of n link products, divided by √n, still shifts by c standard deviations. In this experiment **the target changes with n**. Substituting this noise level in a fixed-noise rate formula would not justify any of the following limits.

Count terms r, distinct global matchings M and cancellation cost (the sum of the absolute entrywise masses of the terms). The output is always a probability distribution. All logarithms here are natural. Write Φ for the standard normal distribution function.

| Allowed representation | Budget for vanishing total variation (TV) |
| --- | --- |
| One fixed layout, nonnegative terms | ln r = (c+o(1))√n is attainable and the leading coefficient is necessary. |
| One fixed layout, signed terms with bounded cancellation cost | Same leading coefficient, for every constant cost cap ≥1. |
| One fixed layout, signed terms with unrestricted cancellation | Every superpolynomial term budget suffices. No polynomial budget suffices. |
| Any bounded number of layouts | Same vanishing-error thresholds for nonnegative terms and for unrestricted signed terms, respectively. |
| Freely chosen layouts | Any number of terms tending to infinity suffices with nonnegative terms, using at most one layout per term. Bounded term count fails even with arbitrary signs. |

The table concerns budgets. For example, the signed fixed-layout condition means ln r / ln n → ∞. Upper bounds use the stated number of terms or fewer. The bounded-menu row makes no claim about the leading coefficient for signed terms with bounded cancellation and more than one layout.

Two sharper statements concern nonvanishing error. With one layout and nonnegative terms, if ln r / √n → a ≥ 0, the minimum TV converges to

    2Φ(max(c−a,0)/2) − 1.

With one layout, even unrestricted signs and r=o(n) terms give limiting optimum 2Φ(c/2)−1. At c=1/4 this is about 9.95%. Two switched terms get below 3% for all sufficiently large n, so a fixed layout requires Ω(n) terms at this tolerance. [Exact finite examples and rank cut](finite.md)

## Switching layouts with nonnegative terms

Independently for each block choose AC or BD by a fair coin. Give the chosen link fair marginals and correlation 2ρ and use fair singletons elsewhere. Average r independently drawn global layouts with equal weights. Write Q for this law, P for the full target. A direct second-moment calculation gives

    E χ²(Q ‖ P) = A^n/r + (1−1/r) B^n − 1,
    A = (1−ρ²)^(−2),      B = 1 + ρ⁴/(1−ρ²)².

Indeed the one-block densities relative to uniform are 1+2ρx or 1+2ρy, where x=AC, y=BD. Dividing the squared first density by the target density (1+ρx)(1+ρy) and averaging gives A. Squaring the mean density 1+ρ(x+y) in the same calculation gives B. Products across blocks and the diagonal and off-diagonal terms of the empirical second moment give the expression. Now A^n → exp(2c²), B^n → 1. By TV ≤ √χ²/2 some codebook achieves vanishing error whenever r diverges. Thus any diverging layout budget also suffices if the term budget diverges.

For a two-term example take the [complementary construction](finite.md#two-terms-on-thousands-of-squares) with τ=2ρ/(1+ρ²). Its TV converges by the central limit theorem and bounded convergence in distribution to

    E max(0, 1−exp(−c²) cosh(√2 c G)),      G standard normal.

At c=1/4 this is about 0.02963. It can be evaluated as 2Φ(t)−Φ(t−√2 c)−Φ(t+√2 c), where t=acosh(exp(c²))/(√2 c). For a direct upper bound put x=c² and use cosh y ≥ 1+y²/2. The integrand is bounded above by exp(−x) times

    x (1−G²)₊ + (exp(x)−1−x) · 1{|G| ≤ √((exp(x)−1)/x)}.

Here E(1−G²)₊=2φ(1), where φ is the standard normal density. At x=1/16, exp(−x)<0.94 and exp(x)−1−x<0.002 by the exponential series with a geometric tail. The cutoff is below 1.016, so the indicated probability is at most 2·1.016·φ(0)<0.813. Using φ(1)<0.2421 gives a bound of 0.94(0.125·0.2421+0.002·0.813)<0.03.

## One fixed layout with nonnegative terms

Select any missing requested link in each block. Let P be the projected target on n independent spin pairs Xᵢ,Yᵢ and U be uniform on these 2n bits. Every nonnegative term, normalized as a distribution B, is still a product over factors of at most two spins. Xᵢ and Yᵢ are in distinct factors even when actual layout edges go between blocks. For signed terms write the absolute value **after projection** as a nonnegative scalar times such a B, dropping zero terms. The scalars sum to at most the cancellation cost.

Set T=Σ XᵢYᵢ/√n. Suppose ln r ≤ b√n. Fix ε>0 and write D=D(B‖U). We use two uniform estimates.

**High-deficit branches, D>(b+ε)√n.** Under B the variance of ln(B/U) is at most a universal constant times D. Indeed both variance and divergence add across independent factors. On each alphabet of size two or four the ratio of variance to divergence is bounded by continuity away from uniform, since x ln²x tends to zero as x decreases to zero. Near uniform, Taylor expansion gives variance equal to twice the divergence to leading order. Thus by Chebyshev each high-deficit branch puts 1−o(1) on its set where ln(B/U)≥(b+ε/2)√n, uniformly because D/(D−(b+ε/2)√n)²=O(1/√n). This set has uniform probability at most exp(−(b+ε/2)√n). The union V over all high-deficit branches has U(V)≤exp(−ε√n/2) and P(V)=o(1) by Cauchy–Schwarz, since E_U[(P/U)²]=(1+ρ²)^n≤exp(c²).

**Other branches, D≤(b+ε)√n.** We have E_B T ≤ D/√n≤b+ε, since each pair expectation equals the product of its endpoint means, bounded above by half the sum of their squares. Each such half-square is bounded by the corresponding one-spin divergence to uniform by Pinsker, and summing these divergences gives at most D by subadditivity.

Uniformly over these branches, Var_B(T)→1. To see this, connect two score summands whenever they share an independent factor. This dependency graph has maximum degree two. Each summand and each adjacent pair of summands uses a bounded number of factors. Each factor occurs in a bounded number of these comparisons. The change in each variance or covariance from its value under uniform is at most a constant times the sum of the total variation distances to uniform of the involved factors, by telescoping products and boundedness. Over all factors this sum is O(√(nD)) by Pinsker and Cauchy–Schwarz. Division by n gives o(1).

For completeness the centered score converges uniformly in distribution to a standard normal. Partition each long path or cycle of the dependency graph into runs of at most L=floor(n^(1/4)) vertices by deleting O(n/L) vertices in total. Leave smaller components intact. The centered deleted sum divided by √n has variance O(1/L) by bounded degree. Different remaining runs involve disjoint factors and are independent. Their normalized centered sums are bounded by 2L/√n each, with total variance tending to one. The Berry–Esseen bound tends to zero, since their summed third absolute moments are at most 2L/√n times the summed variances. Restoring the negligible deleted sum proves the claim. These bounds are uniform over the allowed branches.

**Lower bounds.** For fixed t test {T>t} outside V. Under P this has probability tending to Φ(c−t). With cancellation cost at most C, its model probability is at most C Φ(b+ε−t)+o(1). When b+ε<c, sufficiently large fixed t gives a strictly positive gap for any fixed C, since the ratio of these normal tails diverges. This proves necessity of the leading coefficient c for bounded cancellation. For a nonnegative mixture take C=1 and t=(b+ε+c)/2. Let b decrease to a and ε to zero to obtain the claimed limiting error lower bound for a<c.

The leading coefficient c remains necessary for nonnegative mixtures with at most K layouts, K fixed. One layout carries weight at least 1/K. Use its missing pairs. The high-deficit branches of that layout have total weight o(1) if TV tends to zero, since their union V is negligible under P. Its low-deficit branches together give probability at least (1/K−o(1))Φ(t−b−ε)−o(1) to {T≤t}, by their upper mean bound and centered normal limit. For b+ε<c this exceeds Φ(t−c) for a sufficiently negative fixed t. All other contributions are nonnegative.

**Upper bound.** Keep AC directly, matching it exactly. For BD choose a smaller correlation ρ'=c'/√n with 0≤c'≤c. Choose an independent fair sign per block and generate the two spins independently with common mean equal to the sign times √ρ'. Averaging signs gives the desired reduced correlation. The information density of sign and observed pair is

    ln[(1+sign·√ρ' X)(1+sign·√ρ' Y)/(1+ρ'XY)].

Its absolute value is O(√ρ'). Its mean is ln 2 + b(ρ') − 2b(√ρ') = ρ'+O((ρ')²), where b is binary entropy in nats at the specified bias. The n-block sum has mean c'√n+O(1) and variance O(√n). With ceil(exp(c'√n+2n^(1/3))) independent sign words, the [truncated second-moment bound](noise.md#a-general-rate-formula) gives expected TV at most the probability of exceeding c'√n+n^(1/3) in information density plus exp(−n^(1/3)/2)/2. Both vanish.

The TV between the target and reduced-correlation laws tends to 2Φ((c−c')/2)−1. For c'<c, expanding the log likelihood ratio gives (c−c')T−(c²−c'²)/2+o(1) uniformly. The likelihood test and the two central limit theorems give the formula. Take c'<a approaching min(a,c) from below, or just use fair bits on BD when a=0. This proves the error curve, including the limiting case a=c. The bounded-cancellation upper bound uses only positive terms.

## What unrestricted signs change

Use the [rank cut](finite.md#a-rank-cut-retaining-one-noisy-pair-from-every-square) on n selected pairs. The target P is still the independent noisy-pair law. The projected model Q has matrix rank at most r. Define χ_J to be the product of spins in a subset J, and for a possibly unnormalized matrix B write

    F_B(z) = Σ_{x,y} B(x,y) ∏ⱼ(1+i z xⱼyⱼ/√n),

with i the imaginary unit. For the target F_P(z)=(1+i c z/n)^n. For any matrix B with row and column absolute sums at most C/2^n and rank at most r, expansion gives

    F_B(z) = Σ_J (i z/√n)^|J| β_J,    Σ_J |β_J| ≤ Cr.

Indeed β_J is the sum of B weighted by χ_J(x)χ_J(y). These are diagonal entries of the orthogonal Walsh transform of 2^n B. Its operator norm is at most C, so its nuclear norm is at most Cr. This is the same estimate used for the [majority test](finite.md#a-lower-bound-for-every-fixed-layout).

### Sublinear rank cannot reduce the limiting error

Suppose r=o(n). Choose C→∞ slowly enough that Cr=o(n). Delete rows and columns of Q of marginal mass above C/2^n. Each side deletes at most 2^n/C indices, so the target loses at most 2/C. The remaining subprobability B has rank at most r. Pass to a subsequence along which its mass tends to m. For each fixed real z, all terms of degree at least two in F_B(z) have absolute sum at most Cr z²/n=o(1). The linear coefficient is bounded by evaluating at z=1, since |F_B(1)|≤exp(1/2). Pass to a further subsequence with F_B(z)→m+iλz for a real λ.

For every cell the product defining F_B(z) equals exp(z²/2+i z T+O_z(1/√n)) uniformly, by Taylor expansion. Hence the characteristic functions of the T measures converge to (m+iλz)exp(−z²/2). The limit is a nonnegative measure, by the continuity theorem for characteristic functions (normalize if m>0, otherwise the measures vanish). Its inverse transform is (m+λt)φ(t), forcing λ=0 by nonnegativity on the whole line. Test {T>c/2} excluding the deleted rows and columns. The limiting gap is at least Φ(c/2)−mΦ(−c/2) ≥ 2Φ(c/2)−1. This applies to every subsequence. Keeping AC and using uniform bits on BD attains equality with a single term. The strict gap to the two-layout construction at c=1/4 rules out even a subsequence of sublinear ranks at TV ≤ 0.03.

### A finite difference test for all polynomial ranks

This version also works when the entire candidate matrix Q is real and need not be a probability. Write e=‖P−Q‖₁. Scale down absolute row sums above 2^(−n) to that cap, then do the same for absolute column sums. The total absolute loss is at most 2e by comparison with the uniform marginals of P. The scaled B has rank at most r and ‖P−B‖₁≤3e.

Choose integer d≥1, step h>0, a=dh/2≤√n and z_j=h(j−d/2), j=0,…,d. The weights λ_j=(−1)^(d−j) binomial(d,j)/2^d have absolute sum one and annihilate polynomials of degree below d. The remaining terms of F_B contribute at most r(a/√n)^d. Since the product in F has magnitude (1+z²/n)^(n/2),

    3e (1+a²/n)^(n/2) ≥ |Σ_j λ_j (1+i c z_j/n)^n| − r(a/√n)^d.

The target term tends to |sin(ch/2)|^d for fixed d,h. For r≤n^k choose d>2k and h giving a positive limit. This proves the polynomial obstruction even without a bound on cancellation or a positivity assumption on Q.

### A bounded menu of layouts still fails at every polynomial budget

Suppose K different matchings are used. Connect two blocks if any matching links them. The degree is at most 4K, so a greedy independent set has at least n/(4K+1) blocks. Split this set into K disjoint groups of size m=floor(n/[K(4K+1)]), discarding leftovers. In group j keep one missing link per block for matching j. All terms factor across groups on these retained coordinates, since no two selected blocks are linked in any matching.

Within group j, each term using matching j has a factor that is a product of singletons. Their span consists of matrices of rank ≤r on the cut across the retained pairs. The m-pair target is at positive ℓ₁ distance from this whole span for r≤n^k by the preceding test with effective signal c√(m/n), which has a positive limit for fixed K. By finite-dimensional norm duality there is a function bounded by one in absolute value that vanishes in pairing with this span and has expectation bounded below by a positive constant under the group target. Multiply the K functions. The product annihilates every model term but has target expectation bounded away from zero by independence. This proves the bounded-menu signed assertion. In particular, a bounded number of flexible terms cannot give vanishing error.

### Constructing accurate signed sums and quantifying the gap

Fix c,b>0 and let ρ=c/√n. Minimizing over choices of a single common layout, require TV at most n^(−b). With signed terms and a nonnegative final law, the minimum number r satisfies, in natural logs,

    (b−o(1)) (ln n)^2 / ln ln n ≤ ln r ≤ (2b+o(1)) (ln n)^2 / ln ln n.

The upper construction also has subexponential total entrywise absolute mass. For fixed b this sharpens the qualitative superpolynomial result to a growth order. The leading constants in the upper and lower estimates differ.

**Lower.** Here e≤2 TV after projection. Fix any 0<ε<2b and use d=floor((2b−ε) ln n / ln ln n) and h=1/(c√d) in the difference test. The signed difference of the target polynomial has absolute value

    (ch/2)^d · [∏_{j=0}^{d−1}(1−j/n)] · |E(1+i c Z/n)^(n−d)|,

where Z is the sum of d independent uniform variables on [−h/2,h/2]. This follows by writing each first difference as the integral of a derivative and iterating d times. The product tends to one. The real part of the final expectation is at least 1−exp(d/(8n))/24. Indeed E[Z²]=1/(12c²), the linear term has zero real part, and on |z|≤dh/2 the second derivative in absolute value is at most c² exp(d/(8n)). Taylor's inequality gives the bound.

Thus the target term is at least a fixed positive constant times (1/(2√d))^d = n^(−b+ε/2+o(1)). Meanwhile 6·TV(1+a²/n)^(n/2) ≤ 6 n^(−b) exp(d/(8c²)), which is negligible for fixed c. Hence r ≥ constant · (c√n/d)^d, giving the stated lower bound on letting ε tend to zero.

**Upper.** Retain AC directly and use only singleton functions on each missed BD pair. Its n-pair target density relative to the uniform law is proportional to exp(tS), where t=√n atanh(c/√n) and S=Σᵢ XᵢYᵢ/√n. In particular t remains bounded. Replace the exponential by its even-degree Taylor polynomial of degree d, and renormalize. The polynomial is strictly positive for every real argument. This follows from the positive coefficients for nonnegative arguments, and from the sign of the Taylor remainder for negative arguments. Under the uniform law, S satisfies E exp(sS) ≤ exp(s²/2). Therefore, with m=d+1, the expected absolute Taylor remainder is bounded by

    |t|^m/m! · (E exp(2|tS|))^(1/2) · (E |S|^(2m))^(1/2) ≤ (C/√m)^m

for a constant C depending on c. For instance, E exp(2|tS|)≤2 exp(2t²), and integrating the tail bound 2 exp(−x²/2) gives E|S|^(2m)≤2^(m+1)m!. Dividing by the expected target exponential, at least one by Jensen, and using the triangle inequality for normalization bounds TV by the same estimate. Take d an even integer at least (2b+ε) ln n / ln ln n, rounded up to the next even integer. Multilinearizing the polynomial on spins leaves at most Σ_{j≤d} binomial(n,j) characters of the products XᵢYᵢ. Each character factors into signed unary terms on the missed endpoints. The retained AC law is common to all terms. Each normalized Fourier coefficient is at most one in absolute value since the polynomial is nonnegative and normalized. Thus total absolute mass is at most the term count and the stated logarithmic upper bound follows as ε tends to zero.

For any prescribed superpolynomial budget one can instead choose an even d→∞ sufficiently slowly that Σ_{j≤d} binomial(n,j) fits the budget, for instance rounding min(ln n, ln r/(2 ln n)) down to even. The Taylor estimate still tends to zero. The construction has total absolute mass at most exp(O((ln n)²)). The bounded-cancellation lower bound shows why one cannot conclude the same with a constant mass cap.

## Joint threshold for term count and cancellation

Let r≥1 and W≥1 be upper budgets for the number of terms and the sum of their entrywise absolute masses in a single common layout. Write aₙ=ln r/√n. When aₙ has a limit, the following conditions are necessary and sufficient for vanishing TV.

| Limit of aₙ | Condition |
| --- | --- |
| ≥c, including infinity | Any W≥1 works. |
| Strictly between 0 and c | W must tend to infinity, however slowly. |
| 0 | Both ln r / ln n → ∞ and ln W / ln(1/aₙ) → ∞ are required. Evaluate the second condition only after the first holds. |

For example, if ln r grows like n^(1/4), W must grow faster than every polynomial in n. At ln r growing like √n/ln n, W need only grow faster than every fixed power of ln n. This makes the cancellation penalty quite different at the two budgets.

**Necessity.** The positive error curve settles the first row, including equality. The bounded-cost lower bound settles necessity in the second row and the finite difference rank test gives the term-count condition in the third. For that last row use the rank cut again. Write the projected density relative to uniform as

    Σⱼ wⱼ fⱼ(X) gⱼ(Y),   Σⱼ |wⱼ| ≤ W,   E|fⱼ|=E|gⱼ|=1

with expectations under uniform. Delete any row on which any |fⱼ| exceeds nr, and do the same for columns and |gⱼ|. Use the same two masks in all terms. By Markov and a union bound, the deleted rows and columns have uniform marginal mass at most 1/n each. The projected target has uniform marginals. If TV vanishes then the projected candidate, a probability law, also loses o(1) mass. The remaining factors have absolute expectations at most one and are bounded by nr.

Set s=1/ln(nr). By [Boolean hypercontractivity](https://arxiv.org/abs/2105.10386) (O’Donnell, Chapter 9, the (p,2) theorem), each masked factor satisfies

    Σ_J s^|J| f̂(J)² ≤ ‖f‖_(1+s)² ≤ (nr)^(2s/(1+s)) ≤ exp(2).

Apply the centered difference test of fixed order d above, with |z|≤A fixed and a nonzero target limit. The diagonal coefficients of a product are f̂(J)ĝ(J). By Cauchy–Schwarz the surviving terms of degree ≥d contribute at most

    W exp(2) (A/(s√n))^d,

as A/(s√n)→0. Since the retained model is o(1) away from the target in entrywise absolute distance, this bound must stay bounded away from zero. Now 1/(s√n) is asymptotic to aₙ by the term-count condition. This holds for every fixed d, giving the stated mass condition.

**Sufficiency for both lower-budget rows.** It is important that the final law be nonnegative. To ensure this, approximate its square root first. On the missed BD pairs write

    H(t) = ∏ᵢ(1+t XᵢYᵢ/√n),    x = c/(1+√(1−c²/n)).

Normalizing H(x)² gives the exact target density on those pairs, since 2x/(1+x²/n)=c. The retained AC law is appended at the end. Set b=min(c/4,aₙ/40)>0 for large n. At equally spaced nodes tⱼ=jb/d, j=0,…,d, take the Lagrange weights λⱼ for evaluation at x. They reproduce powers through degree d. Their absolute sum L satisfies

    L ≤ (xd/b)^d 2^d / d! ≤ (2 exp(1) c/b)^d,

by the products of node spacings. With L² norm relative to uniform, orthogonality of distinct products XᵢYᵢ gives

    ‖H(x)−Σⱼ λⱼ H(tⱼ)‖₂² ≤ Σ_{k>d} (x^k + L b^k)² / k!.

Indeed the coefficient at a size-k subset is its moment discrepancy divided by n^(k/2), and binomial(n,k)≤n^k/k!. For k>d the numerator is bounded exponentially in k by the displayed weight bound, uniformly even if b tends to zero. The tail thus tends to zero as d grows.

Approximate each H(tⱼ) by an average Aⱼ of m=floor(√r/(d+1)) nonnegative singleton products. Use independent sign words with common conditional spin biases ±√(tⱼ/√n) within a pair. Each sampled density has expectation H(tⱼ) and squared norm (1+tⱼ/√n)^(2n). A deterministic choice therefore has

    ‖Aⱼ−H(tⱼ)‖₂² ≤ exp(2b√n)/m ≤ r^(1/20)/m.

Choose d→∞ so slowly that d≤ln r and L=o(min(√W,r^(1/20))). This is possible because both ln W and ln r dominate ln(2 exp(1)c/b) by diverging factors under the stated hypotheses. The weighted approximation G=Σⱼ λⱼ Aⱼ then satisfies ‖G−H(x)‖₂→0. All node averages have bounded norms, since ‖H(t)‖₂²=(1+t²/n)^n≤exp(c²) at the nodes.

Use G²/‖G‖₂² as the output density for BD. By Cauchy–Schwarz it converges in TV to the normalized H(x)² because ‖H(x)‖₂≥1. Expanding the square gives at most ((d+1)m)²≤r singleton products. The sum of their absolute masses is bounded by

    ‖Σⱼ |λⱼ| Aⱼ‖₂² / ‖G‖₂² = O(L²) ≤ W

eventually, since all empirical products are nonnegative. Multiplying by the true AC law preserves these counts and masses. This proves sufficiency with one common matching.

## Scope

The Fourier tools have precedents. For example [Ada, Fawzi and Kulkarni, §§2 and 4](https://arxiv.org/abs/1704.03176) study symmetric XOR functions and approximate rank with a uniform per-entry criterion for Boolean matrices. Here the target is a real probability matrix and the error sums absolute differences over the cells. One cannot transfer a uniform Boolean approximation bound by simply identifying the two norms.

This is an approximation result in entrywise total variation for a specific changing family of tensors. It gives neither an arithmetic speedup nor a claim about unrestricted circuits. The rank obstruction applies after projection even to ordinary real matrix approximants. A rank decomposition alone need not give products of the allowed local factors. The upper bounds explicitly respect those factors. The factor of two in the log-count bounds for polynomially small error remains open, as does priority for these results.
