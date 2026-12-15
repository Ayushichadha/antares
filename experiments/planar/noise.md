# When does changing the pairing help with noisy copies?

Each square has bits A, B, C, D in clockwise order. A and B are independent fair bits. C copies A and D copies B, each with independent error probability $p$. Put $n$ squares in consecutive groups around a circle. A model is a sum of products of arbitrary pair tables on noncrossing partial matchings and arbitrary single-bit factors on the remaining ports. Edges may span different squares. A **fixed layout** uses one global matching in every term, with unrestricted changes to the tables. A **variable layout** may choose a different matching in each term. Choices count toward the total number of terms.

The cost is $\log_2 r/n$ for $r$ terms. The required rate is the infimum asymptotic cost for total variation distance to the full target law to go to zero. Terms may be nonnegative or signed. For signed terms the final sum must be a probability law, and the sum of the terms’ entrywise absolute masses must grow subexponentially, $2^{o(n)}$. The rates below hold in either case. Fast growth of this absolute mass can make single-term sampling expensive. [Cost of cancellation](slicing.md)

**Result.** For every $0<p<1/2$, changing the layout strictly lowers the required rate. At $p=1/4$ the following intervals are certified by rational arithmetic.

| Layout | Required bits per four-port block |
| --- | ---: |
| One fixed matching | 0.609526 to 0.609527 |
| Matching may vary | 0.521233 to 0.521234 |

The difference is in the exponent of the number of mixture components. These are asymptotic bounds. Directly drawing the original two bits and the two errors is already easy. The operational question is how many components a flat, constrained probability model needs to approximate the joint law. The improvement uses positive probabilities throughout. Its source is the ability to vary which link is represented directly.

## What the rate means in a finite model

At 25% copying error on two squares, changing the wiring takes the minimum component count from three to two at 15% total variation. With weaker links there is a regime where two terms reach 3% error and every fixed layout needs at least linearly many terms. The two statements use different noise assumptions.

| Question | Evidence |
| --- | --- |
| Does the gap survive at finite size, including signed competitors? | [Exact counts at two squares and bounds at 1,024 and 4,096](finite.md) |
| What if each link weakens as the number of squares grows? | [Error curve, rank thresholds and cancellation costs](weak.md) |
| Which pairings are actually necessary? | [Five regimes and four certified transitions](phases.md) |
| How many layouts must be available? | [Layout budget, small libraries and a restricted switching control](layout.md) |

**Origin and scope.** The four corners come from the example in the introduction to [OpenAI’s geometry manuscript](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf). Section 4.1 traces the crossing construction to [Anthropic](https://github.com/anthropics/formal-math/blob/main/eth/paper.pdf). The noise, fixed port order, global mixture cost and approximation criterion are choices made here. This experiment does not improve a matrix multiplication exponent.

If the representation can compose local mixtures, it is easy to generate the law exactly with O(n) operations. Even in the given port order, a tensor train can store A, then (A,B), then B while emitting C, then reset after emitting D. Its maximum width is four. The AB versus CD matrix has rank four for p<1/2, so that width is optimal for this order. If crossing edges are allowed, a single product on the requested links suffices. These controls limit the interpretation of the savings to flat mixtures with the specified geometric constraint.

Mixtures with changing tree structure already appear in [Meilă and Jordan, §3](https://www.jmlr.org/papers/volume1/meila00a/meila00a.pdf). [Gonçalves and Zuidberg Dos Mártires, Theorem 5.2](https://arxiv.org/abs/2612.18359) give a different exact separation for structured and unstructured probabilistic circuits. [Yu and Tan, §7.2](https://arxiv.org/abs/2211.01788) discuss approximate nonnegative rank and common information for matrices. The narrower questions here concern a specific matching dictionary, cross-block edges and the amount of signed cancellation allowed.

## A general rate formula

For a fixed finite block and a target law $P$, let $\mathcal V$ be all one-block probability products on allowed noncrossing partial matchings. Include all singleton layouts. Write $H$ for entropy in bits and define

$$G(P)=\max\left\{\sum_i w_i H(V_i):\ w_i\ge0,\ \sum_i w_i=1,\ V_i\in\mathcal V,\ \sum_i w_iV_i=P\right\}.$$

The required variable-layout rate is $H(P)-G(P)$. The finite-dimensional convex hull of $(V,H(V))$ is compact. This gives attainment by a finite mixture and upper semicontinuity of $G$. Allowing edges between blocks does not lower this rate.

**Upper bound.** Draw $M$ sequences of $n$ component indices independently with per-block law $w$ and average their conditional product laws. Each sequence yields one valid planar product since the blocks occupy consecutive arcs. For a sequence $z$ call its conditional law $W_z$. Discard cells with $W_z(x)/P^n(x)>2^{n(I+\eta)}$, where $I=H(P)-G(P)$ and $\eta>0$. The expected discarded mass tends to zero by the law of large numbers for information density under the joint law. On retained cells, the second moment of the truncated weight is at most $2^{n(I+\eta)}P^n(x)^2$. Summing the per-cell standard deviations of the empirical mean bounds expected absolute error by $\sqrt{2^{n(I+\eta)}/M}$ plus twice the expected discarded mass. Use the original normalized laws after this estimate. This is classical channel resolvability. [Watanabe and Hayashi, Theorem 1](https://arxiv.org/abs/1404.5507) · [Cuff](https://arxiv.org/abs/1208.4415)

**Lower bound, including global edges and signed terms.** For each term of nonzero absolute mass, divide its entrywise absolute value by that mass and call the resulting product law $B$. Every block marginal $B_j$ belongs to $\mathcal V$ because external edges leave singleton factors. Write $\bar B=n^{-1}\sum_j B_j$. Subadditivity gives $H(B)\le\sum_j H(B_j)\le nG(\bar B)$.

Suppose the rate is bounded above by $R<H(P)-G(P)$. Choose a small $\eta>0$ with $R+G(P)+3\eta<H(P)$. On a fixed neighborhood of $P$ small enough, $G(\bar B)\le G(P)+\eta$. Each such branch has all but exponentially small mass on a set of at most $2^{n(G(P)+2\eta)}$ outcomes. Indeed the information content under $B$ is a sum of at most a constant times $n$ independent single-factor contributions. For a factor law $b$ on at most four cells, $\sum_x b(x)^{1-t}$ has uniformly bounded second derivative for $|t|\le1/2$, since $\sqrt z\log^2 z$ is bounded. Centering the log moment generating function and applying Chernoff therefore gives a uniform exponential upper tail at any fixed positive deviation per block, even with zero entries. Take the union $U$ of these small sets over the near branches.

For the other branches, the empirical frequencies of block outcomes are exponentially unlikely to be close to $P$. Their expectation is $\bar B$, outside the neighborhood. Changing one independent factor affects at most two blocks. Bounded differences on each frequency and a finite union bound give the claim uniformly. Now test the event that frequencies are sufficiently close to $P$, the outcome is outside $U$, and the target likelihood is at most $2^{-n(H(P)-\eta)}$. Its target probability tends to one exponentially by concentration and the size bound on $U$. Each normalized absolute branch assigns exponentially small probability. Even summing with the allowed $2^{o(n)}$ total absolute mass leaves exponentially small probability. Thus total variation tends to one below the threshold. The converse works for any compact one-block dictionary containing the normalized absolute branch marginals, with the entropy envelope evaluated on its convex hull. For the fixed-layout projection below only its converse is needed. [Classical strong converse for Wyner synthesis, Yu and Tan](https://arxiv.org/abs/1709.02168)

## The best common layout

Use spins $\pm1$ and correlation $\rho=1-2p$. Let $b(t)=h_2((1+t)/2)$, with $h_2$ binary entropy. One requested link in each block must be absent from a fixed planar layout. Project onto those $n$ missing links. Each block marginal of every normalized absolute term is a product of its two bits. The target is still $n$ independent fair noisy pairs. The preceding converse applies to this projection. Marginalizing a signed term cannot increase its absolute mass.

For a product pair with biases $x,y$, $b(x)+b(y)\le 2b(\sqrt{|xy|})$. Expand $1-b(x)$ as a positive power series in $x^2$ and apply arithmetic–geometric mean termwise. The right side as a function of $xy$ is concave, so a mixture averaging to correlation $\rho$ has mean conditional entropy at most $2b(\sqrt\rho)$. Equal biases $\pm\sqrt\rho$ with a common random sign attain the bound. The fixed layout can keep the other pair directly. Hence

$$R_{\mathrm{fixed}}=1+b(\rho)-2b(\sqrt\rho).$$

This is the classical doubly symmetric binary formula, here applied after a layout-dependent projection. [Wyner](https://doi.org/10.1109/TIT.1975.1055346)

## Why switching helps at every interior noise level

Consider a direct fair pair with disagreement probability $x$ and two independent equally biased singleton bits with disagreement probability $y$. Symmetrize by exchanging the two requested links and by flipping both endpoints of either requested link independently. Every symmetry choice is a separate latent component. Conditional entropy before averaging is $1+h_2(x)+f(y)$ with $f(y)=2b(\sqrt{1-2y})$. The symmetrized output is the target precisely when the mixture has $E[x+y]=2p$ and $E[xy]=p^2$. These give the joint law of the two disagreements, and the flips make the orientations uniform.

Set $A=1/2-p$ and take small $d>0$. Put $t=Ad/(A+2d)$. Use $(x,y)=(p-d,p+t)$ with weight $1/(1+dt/A^2)$, and use the uniform law for the remainder. The two moment equations follow from $d-t=2dt/A$. The uniform weight is of order $d^2$. The derivative of mean conditional entropy at zero is $f'(p)-h_2'(p)>0$, since for $s=\sqrt{1-2p}$ it equals $2(\operatorname{atanh}(s)/s-\operatorname{atanh}(s^2))/\ln 2$. Higher conditional entropy lowers the rate, giving strict improvement. The endpoints agree at one bit for perfect copying and zero for pure noise.

## Numerical certificate at one-quarter error

For a branch let $u=E[AC]$, $v=E[BD]$ and $w=E[ABCD]$. Symmetrizing as above leaves only the two correlations and the four-spin moment. At $p=1/4$ the target requires mean $u+v=1$ and mean $w=1/4$.

For the upper rate bound use direct and singleton correlations $u=371/500$, $v=117/250$ with weight $1/(4uv)$. Use $(a,0)$ for the rest, where $a=(4uv-u-v)/(4uv-1)$. For these terms $w=uv$. The checker verifies the probabilities of all sixteen outcomes and bounds the mean conditional entropy.

For the lower bound set $L=0.717073$ and $K=1.41169$. Bound $H(V)+L(u+v)+Kw$ for every one-block law.

* **Neither requested link present.** The law is a product on AB and CD, or AD and BC, filling unused positions with independent factors. Write $x,y,z$ for the two means and parity mean of one pair. The cross terms are products of moments of the two factors. The inequality $2ab\le a^2+b^2$ assigns at most $[L(x^2+y^2)+Kz^2]/2$ to each factor. Conditioning on its parity gives an entropy upper bound of $2-[z^2+(x^2+y^2)/(1+|z|)]/(2\ln 2)$. Indeed use $b(t)\le1-t^2/(2\ln 2)$ on the parity and on the conditional spin biases $(x\pm y)/(1\pm z)$, omitting zero-probability classes. Thus the objective is at most four whenever $0\le L\le1/(2\ln 2)$ and $0\le K\le1/\ln 2$.
* **One direct link.** By symmetry take it to be AC. Its entropy is at most $1+b(u)$ by conditioning on parity. The other endpoints are independent. Since $w=uv$, an upper bound on the objective is $1+b(u)+2b(\sqrt v)+L(u+v)+Kuv$ maximized over $0\le u,v\le1$, taking absolute values if needed.

The [rational verifier](noise.py) uses $1-b(\sqrt t)=\sum_{j\ge1}t^j/[2j(2j-1)\ln 2]$. Retaining 40 terms and rounding $1/\ln 2$ down gives a lower polynomial $D$. On each of 1,024 intervals for $v$, replace $D(v)$ by its midpoint tangent. The remaining upper bound at fixed $u$ is affine in $v$, so it suffices to test the endpoints. At each endpoint bound $D(u^2)$ below by its tangent plus the quadratic term from its uniform second derivative lower bound. Maximizing that quadratic bound over all real $u$ is rational. Floating point only proposes the tangent point. Geometric tails bound the entropy series for the explicit mixture. Both interval endpoints in the results table are checked by exact inequalities.

## A scaling difference near pure noise

As $\rho\downarrow0$ after the many-block limit, $R_{\rm fixed}\sim\rho/\ln 2$ and $R_{\rm variable}\sim 2\rho^2/\ln 2$. For an upper bound, with weight $\rho$ take independent fair pairs AB and CD each of correlation $\sqrt\rho$. They supply $u=v=0,w=\rho$. With weight $1-\rho$ use a direct pair of correlation $2\rho/(1-\rho)$ and two independent fair singletons. Symmetrize as before. The target moments match exactly. Using $b(t)=1-t^2/(2\ln 2)+O(t^4)$, the mean conditional entropy is $4-3\rho^2/\ln 2+O(\rho^3)$ while the target entropy is $4-\rho^2/\ln 2+O(\rho^4)$.

For the lower bound reuse the dual with $L=2\rho/\ln 2$, $K=1/\ln 2$, for $0<\rho\le1/8$. For a direct term, multiply the excess over four by $\ln 2$. The result is bounded by $-u^2/2-v+2\rho(u+v)+uv$. This is affine in $v$. Its maximum at $v=0$ is $2\rho^2$, and at $v=1$ it is $-1/2+4\rho\le0$. Subtracting the target moment contribution gives mean conditional entropy at most $4-3\rho^2/\ln 2$. This matches the leading term. Both rates tend to zero.

Run `python experiments/planar/noise.py`. The numerical certificate concerns the asymptotic variational problem. It supplies no finite-size performance guarantee for sampled codebooks. Priority of the variable-layout and signed extensions requires further literature review.
