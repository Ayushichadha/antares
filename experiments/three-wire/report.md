# The asymptotic rank of three independent wires

Take one width-$N$ wire on AB, one on BC and one on CA. Form their **direct sum** $D(N)$, giving every branch its own local space at each of the three sites. The **product** of those wires represents square matrix multiplication. Viewed as a bilinear map, the direct sum computes one dot product and two scalar–vector products on separate inputs.

| Wire width | Rank of one copy | Asymptotic rank |
| --- | ---: | ---: |
| 1 | 3 | 3 |
| 2 | 6 | $3\cdot 2^{3/4}\approx5.04538$ |
| 3 | 9 | 7 |
| Integer $N\ge4$ | $3N$ | $2N+1$ |

Asymptotic rank is the limit of the $k$th root of the rank of the $k$th tensor power. The derivation uses the released square and rectangular exponent results over the chosen field. We checked the published statements and ran the certificates for this deduction. We have not independently rebuilt the upstream Lean proof. The rectangular formula used below appears in the combined formalization. Corollary 1.3 of the November square paper gives a weaker rectangular bound. [November square theorem and Corollaries 1.2–1.3](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf) · [Exact rectangular theorem and formal scope](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/107.md)

## Proof

For a normalized spectral point, the three wire values have the form $N^{a_i}$ with $0\le a_i\le1$. Indeed, powers of an $N$-wire can be squeezed between consecutive powers of a binary wire by projection. Additivity and Strassen’s characterization of asymptotic rank therefore give $\widetilde R(D(N))=\max_a\sum_i N^{a_i}$. A rectangle with dimension exponents $x,y,z$ bounds $xa_1+ya_2+za_3$ by its multiplication exponent $h(x,y,z)$ because the rectangle is the product of the three wires. This includes all permutations. Bilinearizing a division-free arithmetic circuit costs at most two rank-one terms per multiplication, a constant factor that disappears in the exponent. [Strassen’s spectrum and rectangular multiplication](https://doi.org/10.1090/bull/1880)

**One copy.** From a rank decomposition of $T\oplus S$, pick $s$ first-leg vectors whose projections form a basis of the first local space of $S$, assuming $S$ has full first-leg rank $s$. Project along their span onto the first local space of $T$, and project the other legs onto the blocks of $T$. The result is $T$ and at least $s$ terms vanish. Apply this argument to each wire at one of its two width-$N$ ends. The lower bound is $3N$, attained by the basis expansion.

**When the first finite saving occurs.** Distribute a tensor power over the three direct-sum branches. Each resulting word specifies which edge carries each of its independent labels. At power two, every word has a site incident to both labels. Its block has rank $N^2$, witnessed by that site's flattening. The projection argument above peels the nine blocks, giving **exact rank $9N^2$**. At power three the same argument peels 21 words of rank $N^3$. Each of the six remaining permutations uses all three edges and gives a square matrix multiplication tensor. Thus

$$R(D(N)^{\otimes3})=21N^3+R(M_N^{\oplus6}).$$

For $N=2$ the last six tensors multiply elements in the direct-product algebra $M_2(F)^6$. Its dimension is 24 and it has six maximal two-sided ideals. The Alder–Strassen bound gives at least $2(24)-6=42$ scalar products, attained by six copies of Strassen's seven-product formula. Hence the first three binary powers have **exact ranks 6, 36 and 210**, versus 216 for threefold expansion of the one-copy formula. The verifier expands all 64 coefficients of the seven-product identity over the integers and enumerates every branch word. Here scalar multiplications are counted in bilinear algorithms and linear maps are free. Tensor powers couple inputs across factors and differ from a batch of three independent calls. For any $N\ge2$, using Strassen on disjoint two-by-two-by-two index blocks inside each square product saves at least $6\lfloor N/2\rfloor^3$ products at power three. This finite conclusion uses classical results and is independent of the recent exponent claims. [Alder and Strassen](https://www.sciencedirect.com/science/article/pii/0304397581900700) · [Strassen’s construction](https://doi.org/10.1007/BF02165411)

## An analytic formula for equal widths

Zhou’s December 2 preprint characterizes the full three-site edge-weight region by a positive semidefinite matrix constraint in Theorem 4.20. That theorem already gives a finite-dimensional optimization for any direct sum of wires. Below we evaluate the exponential objective for these integer-width sums, working directly from the released rectangular exponent. [Zhou, Theorem 4.20](https://arxiv.org/html/2611.38525v2#S4)

For integer $N\ge1$, the answer is $\max(2N+1,3N^{3/4})$. The first term is a matrix flattening. For the second, choose a spectral point attaining the square multiplication tensor's asymptotic rank. Its wire exponents sum to $9/4$, so the arithmetic–geometric mean inequality gives a sum of at least $3N^{3/4}$.

To prove the reverse inequality, let $x\ge y\ge z>0$ denote rectangular dimension exponents. The released formula has an angular representation

$$
h(x,y,z)=x+y+\frac{[\max(0,(x+y)z-xy)]^2}{4xyz}
=\max_{A+B+C=\pi}\frac{x(1+\cos A)+y(1+\cos B)+z(1+\cos C)}{2},
$$

where the angles are nonnegative. To verify it, fix $A$ and maximize $y\cos B+z\cos C$ with $B+C=\pi-A$. The two sine and cosine coefficients give amplitude $\sqrt{y^2+z^2-2yz\cos A}$, attained on the allowed arc (the endpoint derivatives point inward). Maximize $xu+\sqrt{y^2+z^2-2yz u}$ for $-1\le u=\cos A\le1$. The concave function attains its maximum at $u=1$ if $yz/x\le y-z$, and otherwise where the square root equals $yz/x$. Substitution gives the displayed branches. Zero weights follow by continuity.

For probability weights $p$, write $H(p)=-\sum_i p_i\log p_i$. The log-sum-exp identity and $p\cdot a\le h(p)$ give, for $t=(\log N)/2$,

$$
\log\sum_i N^{a_i}\le \max_p\{H(p)+(\log N)h(p)\}
=\log\left(\sqrt N\max_{A+B+C=\pi}\sum_{\theta\in(A,B,C)}e^{t\cos\theta}\right).
$$

The equality interchanges two maxima over compact domains and uses the same entropy identity in reverse. For $t>0$ the boundary maximum is $2e^t+e^{-t}$, attained at $(0,0,\pi)$. At an interior stationary point the three values $\sin\theta\,e^{t\cos\theta}$ agree. This function increases and then decreases on $(0,\pi)$, since $\cos\theta-t\sin^2\theta$ changes sign once. At least two angles are equal.

Let $u$ be the cosine of a repeated angle, so $0<u<1$. Along these isosceles triples the objective is $2e^{tu}+e^{t(1-2u^2)}$. Its derivative has the sign of
$F(u)=t(2u-1)(u+1)-\log(2u)$. This is strictly convex, with $F(1/2)=0$ and $F'(1/2)=3t-2$. For $t\le2/3$, any additional root is a local minimum along the curve. For $t>2/3$, any additional root has $u<1/2$. Splitting the equal angles by opposite increments gives positive second variation since $t(1-u^2)>1/2>u$. Thus the only possible maxima are the boundary and the equilateral triple. Their values after the factor $\sqrt N$ are $2N+1$ and $3N^{3/4}$. For $N=1$ the formula is immediate. For integer widths the second term wins only at two. The first exceeds it at three, and their difference is increasing for $N\ge3$.

## Different widths

Let $D(x,y,z)$ be the direct sum of three wires with sorted positive integer widths $x\ge y\ge z$. Its one-copy rank is $x+y+z$ by the projection argument above. Its **asymptotic rank is $x+y+1$ for every triple except $(2,2,2)$**. This is the flattening at the common endpoint of the two largest wires. To prove the upper bound, it suffices to maximize $x^a+y^b+z^c$ on an outer bound with $1\ge a\ge b\ge c\ge0$. Pairing larger widths with larger exponents can only increase the objective, since $N^t-M^t$ increases with $t$ for $N\ge M\ge1$.

If $z=1$, the basis expansion attains the flattening. If $z\ge3$, start at $(z,z,z)$, where the equal-width formula gives $2z+1$. Increasing a width from $M$ to $N$ adds at most $N-M$ at any spectral point, since $0\le a_i\le1$. It remains to settle the base $(3,2,2)$ and increase either of its larger widths. The rectangular shapes $(28,21,12)$ and $(3,1,1)$ give

$$28a+21b+12c\le49,\qquad 3a+b+c\le49/12.$$

Together with the ordering, these inequalities define a polytope with seven vertices. At $(1,1,0)$ the objective $3^a+2^b+2^c$ is six. The other six vertices each give less than $5.997$, as the verifier checks by exact rational bounds. Convexity gives the desired upper bound over the whole polytope.

## What depends on the new release?

Five rectangular bounds already available in 2024 give $\widetilde R(D(4))=9$. Those bounds also give $\widetilde R(D(3,3,2))=7$. The verifier checks all 13 vertices of that older outer bound for each case. For $N\ge4$, the secant bound $s^{\log_4 N}\le1+(s-1)(N-1)/3$ on $1\le s\le4$ transfers the equal-width result. The two small widths are the interesting cases. For example, the ternary value 7 would itself imply $\omega\le3\log_3(7/3)\approx2.314$ by applying the balanced lower bound to three ternary wires. We have not established priority for these exact specializations. [Williams, Xu, Xu and Zhou, Table 1](https://arxiv.org/pdf/2307.07970#page=3)

There is a proof limitation specific to the binary value. At $a_0=(3/4,3/4,3/4)$ every normalized nonuniform rectangular direction $p$ has strict slack. On the flat branch $z\le1/5$ gives $h(p)\ge4/5$. On the active branch $xy/z+yz/x+zx/y\ge1$, with equality only at the balanced point, by pairwise arithmetic–geometric mean. Only the square direction is tight. Given any finite list of exact rectangular inequalities, $(3/4+\epsilon,3/4,3/4-\epsilon)$ still passes all of them for sufficiently small positive $\epsilon$, yet its binary objective exceeds the true value. This explains why sampling finitely many shapes can certify the ternary value and cannot certify the binary value by the same method.

## A finite problem left open

The fourth binary power needs **between 1,176 and 1,224** bilinear multiplications. Of 81 branch words, 45 have a common incident site and contribute exactly 720 by the projection argument. The remaining 36 products have format $\langle2,2,4\rangle$, twelve in each orientation. Two Strassen products per rectangle give 1,224 in total.

**Removing one rectangle costs at least twelve terms alongside any tensor $U$.** Write its entries as $a_{ij}b_{jk}c_{ki}$, with $i,j$ binary and $k$ taking four values. The halves $i=0$ and $i=1$ occupy the same eight $b$ coordinates and disjoint sets of $a$ and $c$ coordinates. In any decomposition of the direct sum with $U$, select four terms whose $c$ vectors project to a basis on the $i=1$ half. They exist because the four corresponding flattening rows have independent support. Project along their span onto the retained coordinates, then set the $i=1$ coordinates at $a$ to zero. This removes four terms and gives $U$ plus the $i=0$ half. The latter has eight terms and flattening rank eight on the $b$ leg, so the earlier substitution argument removes eight more. Thus $R(U\oplus\langle2,2,4\rangle)\ge R(U)+12$ in every orientation.

Keep twelve rectangles of one orientation and remove the other 24 at cost at least twelve each. The surviving rectangles can share the same $2\times2$ operand by local identification. Concatenating their independent column groups produces $\langle2,2,48\rangle$, of rank 168 by Shitov's stated arbitrary-field theorem $R(\langle2,2,m\rangle)=\lceil7m/2\rceil$. This yields $720+24(12)+168=1{,}176$. The same argument proves that $q$ same-orientation rectangles cost exactly $14q$. Improving the construction therefore requires sharing across orientations. Keeping just one rectangle of rank 14 gives a lower bound of 1,154 using pre-2026 results alone. The exact mixed rank and priority for this bound remain open in this study. [Alekseev and Smirnov, width four](https://www.mathnet.ru/eng/spm47) · [Shitov, Theorem 2](https://doi.org/10.13140/RG.2.2.29432.61441) · [Simultaneous matrix multiplication, §4.1](https://arxiv.org/html/2610.26563v2#S4.SS1)

Run `python experiments/three-wire/check.py` from the repository root. The calculation establishes asymptotic rank for this direct sum. Whether explicit decompositions approach the asymptotic rate at useful finite powers and improve runtime remains open here. [Exact verifier](check.py)
