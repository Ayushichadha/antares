# How many branches does it take to rewire four tensors?

At sites A, B, C and D, consider the three ways to pair the sites. Write H for AB and CD, V for AD and BC, and X for AC and BD. A wire of width $q$ is the tensor $\sum_{i=1}^q e_i\otimes e_i$. A matching is a product of two wires. Each branch of a direct sum has a separate local space at every site. The allowed operation is one arbitrary linear map at each site.

Start with $m$ horizontal branches of width two and one vertical branch of width $d$. The goal is one crossed matching of width $d$. The minimum branch counts are

| Target width | To pass every Euclidean placement | To construct the target |
| --- | ---: | ---: |
| 3 | 2 | 3 |
| 4 | 4 | 6 |
| 5 | 6 | 10 |
| Integer $d\ge3$ | $\lceil(d^2-1)/4\rceil$ | $d(d-1)/2$ |

Thus even optimizing the geometric test over every placement in every real Hilbert space can undercount the branches needed for this finite conversion by a factor approaching two. The construction below gives the actual maps. At width three the optimal asymptotic rate is one, although equal finite powers cannot convert even with a finite catalyst returned exactly. The section on tensor powers proves both statements. With nonnegative maps the rate drops to 0.883989… and the maximum widths for the first five powers are 1, 4, 11, 26 and 80.

## Exact construction cost over any field

More generally, if the vertical width is $k$, the minimum horizontal count is $d^2-s(s+1)/2$ for $s=\min(k,d)$. Zero vertical width means that branch is absent.

Flatten the target into a matrix with row index AB and column index CD. It becomes $I_{d^2}$. Project the vertical wires to their first $s$ coordinates. This gives the swap on the $s$-by-$s$ block. Within that block, identity minus swap is

$$\sum_{i<j} (e_i\otimes e_j-e_j\otimes e_i)(e_i\otimes e_j-e_j\otimes e_i)^T.$$

Each summand is one horizontal branch because its AB and CD vectors each have matrix rank two. For every ordered pair outside the block, one basis projector supplies the corresponding identity entry. This uses $\binom{s}{2}+d^2-s^2$ branches, including in characteristic two.

For the lower bound, any vertical branch acts on row and column coordinate spaces $U,W$ by $L(u\otimes w)=Bw\otimes Cu$ with $B:W\to U$ and $C:U\to W$ of ranks at most $k$. A horizontal branch has matrix rank at most one in this flattening, whatever its wire width. Thus $m\ge\operatorname{rank}(I-L)$.

A fixed vector of $L$ lies in the tensor product of the stable images of $BC$ and $CB$ since $L^2=BC\otimes CB$. These images, obtained after taking $d$ powers, have the same dimension $r\le s$. Indeed $B$ and $C$ carry each into the other and are injective there. Extend scalars to triangularize $M=BC$ on the first stable image, and take the images under $C$ of that basis on the second. In these coordinates a fixed vector is a matrix $Z=MZ^T$. Its upper triangle determines it. If this triangle vanishes, $Z$ is strictly lower triangular and $MZ^T$ is upper triangular, forcing $Z=0$. Consequently the fixed space has dimension at most $r(r+1)/2$. Scalar extension preserves rank, proving the bound over the original field. This uses classical transpose-Stein linear algebra. Priority for its application to this matching problem is unverified. [Chiang, Lemmas 2.1–2.2](https://arxiv.org/abs/1305.4243) · [Earlier dimension formula over the complex field](https://doi.org/10.1080/03081087.2012.750656)

## Rigidity and the exact cost of cancellation

Fix target width $d$, one vertical branch of width $k$ and $m$ horizontal branches, each of width at least two. Put $f=\max(0,d^2-m)$ and let $s$ be the least nonnegative integer with $s(s+1)/2\ge f$. The construction-cost theorem gives feasibility exactly when $s\le\min(d,k)$. For every feasible budget the optimal real costs are

| Quantity minimized over exact local maps | Minimum |
| --- | ---: |
| Negative mass outside target cells, counted in each branch before addition | $s(s-1)$ |
| Total absolute mass of fully expanded scalar terms across all branches and internal labels | $d^2+2s(s-1)$ |

The construction above attains both bounds. Truncate the vertical wires to $s$ labels, use the $\binom{s}{2}$ alternating corrections, and supply the remaining $d^2-s^2$ target cells separately. Each correction has two negative terms off target. When $s=0$ only positive scalar cells are needed. In particular, the elementary width-two and width-three factors used below have sharp absolute costs of **8 and 21**. [Construction verifier](capacity.py)

**Lower bound.** Write $N$ for the off-target negative mass. At each off-target cell the branch coefficients sum to zero, so its negative mass is at least the absolute vertical coefficient $|B_{a\ell}C_{jc}|$, with site indices $(a,j,c,\ell)$. Put $u_i=\sum_\ell|B_{i\ell}|$ and $v_i=\sum_j|C_{ji}|$. Keeping the cells with $a\ne c$ gives
$$N\ge\sum_{a\ne c}u_a v_c\ge2\sum_{i<j}\sqrt{u_i v_i u_j v_j}\ge2\sum_{i<j}\sqrt{|\lambda_i\lambda_j|},$$
where $\lambda_i$ are the complex eigenvalues of $CB$, with multiplicity.

For the last inequality, a rank-one expansion $T=\sum_i x_i y_i^*=XY$ satisfies $\sum_j\sqrt{|\lambda_j(T)|}\le\sum_i\sqrt{\|x_i\|_2\|y_i\|_2}$. Discard zero terms and rescale each pair to equal Euclidean norms. The block matrix with off-diagonal blocks $X,Y$ and zero diagonal blocks has nonzero eigenvalues $\pm\sqrt{\lambda_j(T)}$, by the block determinant formula. Their absolute sum is at most its nuclear norm. The rank-one triangle inequality bounds that norm by the sum of the column norms of $X$ and row norms of $Y$. Now take $T=\bigwedge^2(CB)$. By Cauchy–Binet its factors for $i<j$ are the wedge of columns $i,j$ of $C$ and the wedge of rows $i,j$ of $B$, of norms at most $v_i v_j$ and $u_i u_j$. Triangularization gives its eigenvalues $\lambda_i\lambda_j$. These are standard exterior-power and eigenvalue inequalities. [Weyl majorization and exterior powers](https://tropp.caltech.edu/notes/Tro22-Matrix-Analysis-LN.pdf#page=44)

Let $p$ count eigenvalues equal to one and $c$ count unordered pairs with product one. Then $f\le\dim\ker(I-L)\le p+c$. For the second inequality triangularize $BC$ on its stable image as above. Filter the tensor basis by the sum of its two indices. On successive quotients each fixed diagonal index requires $\lambda_i=1$. Each unordered pair gives a two-dimensional swapped block with fixed dimension one when $\lambda_i\lambda_j=1$ and zero otherwise. The original fixed dimension is at most the sum on these quotients. If $p\ge s$, the exterior eigenvalue sum is at least $\binom{s}{2}$. If $p<s$, then $f>\binom{s}{2}\ge p(p+1)/2$, so some reciprocal pair consists of two eigenvalues different from one. Each of the $c$ reciprocal pairs contributes one to the sum. Crossing the two selected eigenvalues with each of the $p$ unit eigenvalues adds at least two per unit eigenvalue, by arithmetic–geometric mean. The sum is then at least $c+2p\ge f+p>\binom{s}{2}$. This proves the lower bound on $N$. Expanding a branch can only increase its negative mass, and the signed total is $d^2$, proving the absolute-mass bound.

**Rigidity at the smallest feasible budgets.** For $\binom d2\le m<\binom{d+1}2$ every exact construction has $BC=I_d$ over any field. Otherwise the stable-image dimension is less than $d$, or $p<d$, or $BC$ is unipotent with a nontrivial Jordan block. The first case gives fixed dimension at most $d(d-1)/2$. In the second case $p+c\le p(p+1)/2+\binom{d-p}{2}\le d(d-1)/2$. In the third case, diagonal conjugation in Jordan form scales every off-diagonal Jordan entry except one by $t$. Setting $t=0$ can only increase fixed dimension by the minor criterion. For $J_2(1)\oplus I_{d-2}$ the equation $Z=MZ^T$ leaves one free entry on the two-dimensional block, $(d-2)(d-1)/2$ on the identity block, and $d-2$ between them, one fixed vector of $J_2(1)$ per cross-block column. These sum to $d(d-1)/2$. All three bounds contradict $d^2-m>d(d-1)/2$. The fixed-space argument uses classical transpose-Stein linear algebra. Priority for the branch-count versus cancellation formula is unverified. [Prior dimension formulas](https://doi.org/10.1080/03081087.2012.750656)

## Optimizing all Euclidean placements

For a nonconstant placement divide all distances by the mean width of the sites, normalized to assign a segment its length. Write $a,b,c$ for the sums of the two normalized distances in H, V, X. The source and target have spectral values $m2^a+d^b$ and $d^c$. This evaluates the specific geometric family in Theorem 1.1. Constant placements give zero log price to both nonzero tensors. [Euclidean geometry in the asymptotic spectrum of tensors, Theorem 1.1 and §5](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf)

**Claim.** The supremum of $(d^c-d^b)/2^a$ is exactly $(d^2-1)/4$ for all real $d\ge3$. Placing A with D and B with C at the other end of a segment gives $(a,b,c)=(2,0,2)$ and attains the value. The following bounds prove optimality.

Each normalized distance is at most one. Each triangle has half-perimeter at most one by monotonicity of mean width. The triangle inequalities and the sum of the four perimeter bounds give $c\le a+b$ and $a+b+c\le4$. If the two distances contributing to $c$ are $x,y$, then $c-1\le xy$. Ptolemy’s inequality and the arithmetic–geometric mean bound give $xy\le(a^2+b^2)/4$. These inequalities hold in every Hilbert space, with coincident sites allowed.

Put $u=2-c$ and let $s=2-a$ when $a\ge15/8$, or $s=2-b$ when $b\ge15/8$. The other matching sum is at most $u+s$. If $s>u$, Ptolemy gives $s-u\le[s^2+(s+u)^2]/4\le5s^2/4\le5s/32$. In either case $s\le32u/27$.

- When $a\ge15/8$, $2^s\le d^u$ since $2^{32/27}<3$. Hence $(d^c-d^b)2^s\le(d^{2-u}-1)2^s\le d^2-1$.
- When $b\ge15/8$, only $s>u$ can give a positive numerator. Write $L=\log d$. Then $(d^c-d^b)/d^2\le e^{-uL}(s-u)L\le5/27<2/9$. Since $2^a\ge1$ and $(1-d^{-2})/4\ge2/9$, the claimed bound follows.

On the remaining closed square $0\le a,b\le15/8$, put $v=2-b$ and $t=d^{-v}$. It suffices to prove $t^{u/v}-t\le (2/9)2^a$ uniformly for $0\le t\le1$. The linked verifier covers this square with 108 rational rectangles. On each it bounds $c$ above using the inequalities just derived and rounds $u/v$ down to $r=p/256$. For $0<r<1$, the maximum of $t^r-t$ is $(1-r)r^{r/(1-r)}$. Raising both sides to an integer power checks the comparison using fractions. The endpoint and nonpositive cases are handled directly. Thus a finite calculation proves the bound simultaneously for every placement and every $d\ge3$. A second implementation checked the middle region on 14,400 fixed rectangles with 256 intervals in $t$.

Run `python experiments/four-site/capacity.py` from the repository root. It also constructs all target entries over the integers through width 12 and exhausts the 262,144 binary matrix pairs at width three. [Verifier](capacity.py) · [Earlier example in which a square detects an obstruction](report.md)

## Width three under tensor powers

Let $S=H_2\oplus H_2\oplus V_3$ and $T=X_3$. Over every field, the supremum of achievable output copies per input copy is **one**, using exact local linear maps and allowing a sublinear loss of copies. For **every** positive integer $n$ and nonzero finite-dimensional auxiliary tensor $K$, the exact conversion $S^{\otimes n}\otimes K\to T^{\otimes n}\otimes K$ is impossible. Here a catalyst is returned exactly and uncorrelated with the output. These assertions concern algebraic restriction.

**Rate.** Fix an arbitrary normalized tensor spectral point. Its binary wire log-values are pseudodistances in $[0,1]$ since a shared binary label restricts to each wire. The framework's curvature theorem embeds the quotient metric in a CAT(0) space, where Ptolemy holds. Thus the preceding inequality $c\le\min(2,1+z)$ with $z=(a^2+b^2)/4$ applies to *every* spectral point. At these points the respective source and target values are $2\cdot2^a+3^b$ and $3^c$. The bounds

$$2\cdot2^a\ge2+\tfrac32a^2,\qquad 3^b\ge1+\tfrac32b^2$$

show that the source value is at least $3+6z$. For the first inequality, $(e^x-1)/x^2$ decreases on $(0,\log4]$. Its derivative has the sign of $e^x(x-2)+2$, which decreases then increases and is still negative at $\log4$. Use equality at $a=2$. For the second, the exponential series and $x+x^3/6\ge2x^2/\sqrt6$ give $e^x\ge1+(1/2+2/\sqrt6)x^2$ for $x\ge0$. Now $\log3=2\operatorname{artanh}(1/2)>13/12$. For $0\le z\le1$, convexity bounds $3^{1+z}$ by the chord $3+6z$. For $z\ge1$, $3^c\le9\le3+6z$. Hence every spectral point passes.

For each integer $k\ge2$ all spectral points strictly prefer $S^{\otimes k}$ to $T^{\otimes(k-1)}$, since the source value is at least three. Strict spectral comparison supplies a constant number of direct-sum copies of $S^{\otimes kn}$ sufficient for $T^{\otimes(k-1)n}$ for every $n$. A fixed number of extra source copies supplies that label by projecting each of its three branches to a scalar. Letting $k$ grow gives rate at least one. The $AD|CB$ cut has rank nine on both tensors and caps the rate at one. This existence proof accepts the upstream curvature and comparison theorems. It does not specify efficient maps or a finite convergence rate. [Geometry paper, Lemma 2.2 and Theorem 4.3](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf) · [Ptolemy in CAT(0) spaces](https://arxiv.org/abs/0705.1042)

**Finite deficit.** Suppose $S^{\otimes n}$ produces a crossed matching $X_b$. Across $AD|CB$ its target matrix is $I_{b^2}$. A word taking the first horizontal branch in all $n$ slots is $H_q$, with $q=2^n$. Its image $P$ is a twisted swap on this cut, exactly the operator analyzed above with the two side matchings interchanged. Its fixed space has dimension at most $q(q+1)/2$. All remaining words together have cut-rank budget $9^n-q^2$. Consequently

$$ b^2-q(q+1)/2\le\operatorname{rank}(I-P)\le9^n-q^2,\qquad b^2\le9^n-\binom{2^n}{2}.$$

At 20 copies the output wire width must fall at least 79 below $3^{20}$. Even a single copy admits a simpler obstruction in the target dimensions. On $AD$, each horizontal branch supplies a product of two subspaces of dimensions at most two. If both branches supply four dimensions, their products intersect, since two planes in three dimensions have a common line at each site. The vertical branch adds at most one dimension. The output flattening rank is therefore at most eight. Matrix minors also rule out a one-copy border restriction.

**An explicit two-copy construction.** Two source copies can already supply $X_6$. The product $(H_2\oplus V_2)\otimes(3H_2\oplus V_3)$ fits inside $S^{\otimes2}$. It uses three of the four horizontal–horizontal branches, all four mixed branches and the single vertical–vertical branch. Project the vertical labels down where necessary and permute local factors to align the matchings. The finite construction above converts the two factors to $X_2$ and $X_3$ respectively. The verifier expands all 1,296 entries of the resulting $X_6$ over the integers. Together with the deficit bound, this places the largest two-copy width between six and eight.

**Catalysts.** Write the $AD|CB$ matrix of $K$ as $LR$ of rank $r>0$ with inner dimension $r$, and choose $J$ with $KJK=K$. At exponent $n$ let $Z=I_{9^n}\otimes K$ be the target flattening and $G=I_{9^n}\otimes J$, so $ZGZ=Z$. Factor each restricted source branch through its original cut rank as $E_iD_i$. Concatenation gives $Z=ED$ with inner dimension exactly $9^n r=\operatorname{rank}Z$. Thus $E$ has full column rank and $D$ full row rank. Canceling in $EDGED=ED$ yields $DGE=I$ and in particular $D_iGE_i=I$ on every branch.

Choose the all-horizontal word above, and choose the same single catalyst bond index $\lambda$ at both ends of its factorization. The identity on this block pairs its open AB labels $i,i'$ and CD labels $j,j'$. Across $AC|BD$ its entries $\delta_{ii'}\delta_{jj'}$ have rank $q^2$ on row indices $(i,j')$ and column indices $(i',j)$. In the expression $D_iGE_i$, both wires of the target identity are internal to the sides of this cut, and every local map acts at just one site. Only the fixed catalyst tensors $L_\lambda$, $R_\lambda$ and $J$ cross. Expanding each across this cut therefore bounds the same rank by

$$\operatorname{rank}_{A|D}(L_\lambda)\operatorname{rank}_{C|B}(R_\lambda)\operatorname{rank}_{AC|BD}(J).$$

This bound is independent of $n$. If any finite $K$ worked for any positive $n$, the returned $K$ could be reused on successive groups of $n$ inputs. The required rank $4^{mn}$ would then exceed this fixed bound. This proves the obstruction.

Classical GHZ-to-W results already distinguish asymptotic rates from exact catalytic conversion. In this matching example, every singleton support drops from seven dimensions to three. One saturated two-versus-two cut forces an identity that fails on a second cut. Priority for this specific example remains unverified. [Vrana and Christandl](https://arxiv.org/abs/1310.3244)

Entrywise nonnegative maps have a smaller asymptotic rate. An explicit finite signed construction exceeds that ceiling, and the same separation persists under approximation. [Cancellation, finite constructions and exact error bounds](routing.md)

## Why the six-label construction does not extend to seven

Here $X_{u,v}$ asks for $u$ shared AC labels and $v$ independent BD labels. Consider the eight used words of the signed width-six construction. Keep the six output rows of their B and D maps. Allow **every map at A and C** to change and allow **all four maps on the spare horizontal–horizontal word** to change, including their old rows. Even with this freedom the source cannot produce $X_{7,6}$, and therefore cannot produce $X_7$ while preserving these rows. The statement is about extending these particular maps. The unrestricted optimum remains in $\{6,7,8\}$.

To see the obstruction, identify the six old labels with a binary label times a ternary one. Contract B on one old label $y=(s,t)$ and D with any old covector of product form $z=\beta\otimes\gamma$. On the binary factor the B row touches the vertical branch and one horizontal correction. On the ternary factor it touches the vertical branch and two corrections containing $t$. Thus at most six used words survive. Within each, both B and D covectors split across the two input slots. In a single matching, fixing the covectors at opposite sites leaves a product of one vector at A and one at C. Therefore the six surviving words together contribute an AC matrix of rank at most six, even after arbitrary maps at A and C.

The spare word is $H_4$, consisting of one width-four AB wire and one width-four CD wire. Its contribution is $u_y v(z)^T$, with $v$ linear in $z$, and the six $u_y$ lie in a common space of dimension at most four. But the target contraction is $z_y I_7$. If $z_y\ne0$, the rank bound on the used words and the rank-one determinant identity give
$$0=\det\big(z_y I_7-u_yv(z)^T\big)=z_y^6\big(z_y-v(z)^T u_y\big).$$
Thus $v(z)^T u_y=z_y$. For each $y$, product covectors with $z_y=1$ span all six coordinates over every field. In each factor take the designated unit vector and its sums with each of the other unit vectors, then tensor the two bases. By linearity the displayed equality holds for every $z$. The identity on six coordinates would then factor through the four-dimensional spare bond. Even five retained B coordinate rows already give a contradiction if the six D rows are retained. Interchanging the opposite pairs gives the same obstruction. Slot permutations in the original construction preserve the product-covector condition. [Construction and verifier](capacity.py)

**An unrestricted signed approximation.** A search allowing all four local maps to vary produced a seven-label output with squared Frobenius error **below 7.030** on the target of squared norm 49. Its squared overlap after normalizing both tensors exceeds **85.65%**. For comparison the optimum among nonnegative maps at this width is $21/49=3/7$. The signed maps are real with dyadic rational coefficients. The verifier evaluates all 2,401 output coefficients over the integers and checks both inequalities before rounding for display. The fit used alternating least squares initialized near the width-six witness, followed by rounding the final coefficients to multiples of $2^{-24}$. This certificate establishes an attainable approximation. The infimum of the unrestricted error, and whether zero error is attained, are open here. [Rational local maps](seven-label-maps.json) · [Exact verifier](capacity.py) · [Nonnegative overlap bound](routing.md#approximation-error-and-cancellation)
