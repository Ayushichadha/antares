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

**Ternary and larger.** Sort the exponents $a\ge b\ge c$. Two shapes from the release suffice. The square gives $a+b+c\le9/4$, and the rectangle $(28,21,12)$ gives $28a+21b+12c\le49$. With $1\ge a\ge b\ge c\ge0$, the resulting polytope has seven vertices. The convex function $3^a+3^b+3^c$ takes value 7 at $(1,1,0)$ and less than 6.979 at the other six. The verifier enumerates the vertices with fractions and bounds exponentials using rational Taylor remainders. A matrix flattening attains 7. For $N\ge3$, write $t_i=3^{a_i}$ and $p=\log_3 N\ge1$. Convexity on $[1,3]$ gives $t_i^p\le1+(t_i-1)(N-1)/2$. Summing gives $2N+1$, again attained by a flattening.

**Binary.** Write $H(p)=-\sum_i p_i\log p_i$ for a probability vector, with natural logarithms. The variational identity for log-sum-exp bounds $\log\widetilde R(D(2))$ above by the maximum of $H(p)+(\log2)h(p)$. For $x\ge y\ge z>0$ the rectangular formula is

$$h(x,y,z)=x+y+\frac{[\max(0,(x+y)z-xy)]^2}{4xyz}.$$

When the last term vanishes, the exponential objective is at most $2+2+1=5$. The balanced point $(1/3,1/3,1/3)$ gives $3\cdot2^{3/4}$. For the neighborhood $0.28\le p_i\le0.39$, put $v_i=p_i-1/3$ and $S=\sum v_i^2$. The branch is active there. The entropy Hessian gives $H(p)\le\log3-S/(2\cdot0.39)$. On this branch $h=1/2+(xy/z+yz/x+zx/y)/4$. Expanding each quotient at $1/3$ leaves terms $(v_i-v_k)(v_j-v_k)/p_k$. The numerators sum to $3S/2$, their absolute values sum to at most $3S$, and $|1/p_k-3|\le4/7$. Hence $h\le3/4+(9/2+12/7)S/4$. The entropy loss dominates the latter gain after multiplication by $\log2<0.7$.

On the rest of the simplex the verifier uses entropy tangents and coordinatewise monotonicity of the rectangular exponent to cover whole boxes. It bounds logarithms with rational series remainders. The recursion terminates at depth nine with 862 leaves, including 139 discarded boxes outside the sorted simplex and 40 covered by the balanced-neighborhood proof. For a matching **lower bound**, a spectral point attaining the square tensor’s asymptotic rank has three binary wire values with product $2^{9/4}$. Their sum is at least $3\cdot2^{3/4}$ by arithmetic–geometric mean.

## What depends on the new release?

Five rectangular bounds already available in 2024 give $\widetilde R(D(4))=9$. The verifier checks all 13 vertices of that older outer bound. The convexity argument then covers $N\ge4$. The two small widths are the interesting cases. For example, the ternary value 7 would itself imply $\omega\le3\log_3(7/3)\approx2.314$ by applying the balanced lower bound to three ternary wires. We have not established priority for these exact specializations. [Williams, Xu, Xu and Zhou, Table 1](https://arxiv.org/pdf/2307.07970#page=3)

There is a proof limitation specific to the binary value. At $a_0=(3/4,3/4,3/4)$ every normalized nonuniform rectangular direction $p$ has strict slack. On the flat branch $z\le1/5$ gives $h(p)\ge4/5$. On the active branch $xy/z+yz/x+zx/y\ge1$, with equality only at the balanced point, by pairwise arithmetic–geometric mean. Only the square direction is tight. Given any finite list of exact rectangular inequalities, $(3/4+\epsilon,3/4,3/4-\epsilon)$ still passes all of them for sufficiently small positive $\epsilon$, yet its binary objective exceeds the true value. This explains why sampling finitely many shapes can certify the ternary value and cannot certify the binary value by the same method.

Run `python experiments/three-wire/check.py` from the repository root. The calculation establishes asymptotic rank for this direct sum. Whether explicit decompositions approach the asymptotic rate at useful finite powers and improve runtime remains open here. [Exact verifier](check.py)
