# When do signs help after allowing ordinary index slicing?

A wire copies one bit between two ports. A target $T$ specifies $k$ independent wires at $2k$ cyclically ordered ports. The tensor $X$ is one when all requested pairs agree and zero elsewhere. A term is a product of arbitrary real two-by-two tables on **disjoint noncrossing pairs**, with arbitrary two-vectors at the remaining ports. We add terms, allowing repetitions and different layouts. The nonnegative class uses nonnegative factors throughout.

Unpaired ports matter. Fixing a wire to each possible value in turn and adding the results is standard index slicing. The earlier [perfect-matching model](README.md) required every port to have a partner. Its eight-port star needs 16 positive terms there. Here, fixing just the central wire leaves three nested wires. **Two positive terms suffice**. The earlier eight-term signed expansion loses that comparison. [Gray and Kourtis, §4.7.1](https://arxiv.org/pdf/2002.01935#page=16)

## A separation that survives this control

Consider four diameters, numbered clockwise from 0 through 7, demanding equalities 04, 15, 26, 37. The minimum is **eight nonnegative terms or four signed terms**. Even a limit of three signed terms has relative squared Frobenius error at least 1/4.

**Positive optimum.** Let $m$ be the largest number of requested links that do not cross one another. In an exact positive sum every term is supported inside the target. After normalizing a nonzero term, endpoints in different factors are independent, so they can agree almost surely only if both are fixed. At most $m$ bits can vary, giving at most $2^m$ of the $2^k$ valid strings. Keeping a largest noncrossing subset and fixing all other bits attains the lower bound $D=2^{k-m}$. Here $m=1$.

**Four signed terms.** Write $E_{ij}$ for equality and $J_{ij}$ for the alternating table with $J(0,1)=1$, $J(1,0)=-1$, zero otherwise. Use the binary determinant identity

$$E_{04} E_{26} = J_{02} J_{46} + E_{06} E_{24}.$$

Multiply by $E_{15} E_{37}$. In the first summand keep 37 and fix 15 to each of its two values. In the second keep 15 and fix 37 instead. Each resulting term has three planar edges and two singleton ports. The freedom to make a different slicing choice in the two summands is essential to this construction.

**Why three fail.** Flatten by choosing one endpoint of each diameter as a row index and its partner as the corresponding column index. Each of the eight choices modulo complementation turns $X$ into a 16-by-16 identity. On each split a term with $j$ separated edges has rank at most $2^j$. A singleton contributes a factor of one. The [integer checker](slicing.py) generates all 323 planar partial matchings by either leaving the first port free or pairing it and recursing on the two intervals. Adding edges can only raise these rank bounds. The 98 maximal matchings give 54 distinct eight-entry rank profiles. Across all 27,720 triples of profiles with repetition, the largest minimum coordinate of their sum is 12. Hence every candidate has a split with rank at most 12. On a four-dimensional kernel the error acts as the identity, giving squared error at least four out of sixteen. By continuity the bound holds for approximations by limits too. This is a finite computer-assisted proof over arbitrary real coefficients.

**A precise computational interpretation.** Suppose an unknown eight-index table can only be accessed by querying its inner product with one allowed signed term. Four queries compute its inner product with $X$ exactly. Even adaptive deterministic algorithms need four. Follow the transcript of zero answers. Any input orthogonal to those queries gives the same transcript, so correctness forces $X$ into their linear span. The separate positive bound concerns nonnegative linear decompositions. This oracle model fixes what a query costs.

## How much cancellation is necessary?

Put $N=2^k$ and $C=\sum_i\|B_i\|_1/N$ for $r$ signed terms $B_i$, taking entrywise absolute values before adding terms. Every exact sum satisfies

$$rC\ge D.$$

For one term, sum the square roots of its absolute entries over valid target strings. Identifying the ends of each requested link gives paths and cycles of square-root factor tables. A shared link contributes at most $\sqrt{2}$ times the matrix Frobenius norm by the diagonal trace bound. Every longer cycle contributes at most the product of the norms by matrix Cauchy–Schwarz. A path gives the same bound by multiplying matrices between its endpoint vectors. This includes two singletons on a requested link. Thus the sum for one term is at most $2^{m/2}\sqrt{\|B_i\|_1}$. The triangle inequality and Cauchy–Schwarz give $N\le 2^{m/2}\sqrt{rNC}$. If the output divided by $N$ is a probability law at total variation distance $\delta$ from the target, the left side is at least $N(1-\delta)$ by probability affinity. Thus $rC\ge D(1-\delta)^2$.

For the four diameters the construction has $r=4,C=2$, attaining equality. With $s$ disjoint blocks the positive minimum is $8^s$ even for layouts connecting the blocks, since at most one diameter per block can be kept. The signed construction uses $4^s$ terms and has the minimum possible overhead $2^s$ at that budget. The exact minimum signed count for general $s$ remains open here.

There is also a connected family. For $k$ mutually crossing diameters and $k\ge3\cdot2^t-2$, one can attain $r=2^{k-1-t}$ and $C=2^t$. At depth zero use the positive construction. Otherwise resolve diameters 0 and $\lfloor k/2\rfloor$. The other diameters form two consecutive groups of sizes $a,b$, both at least $3\cdot2^{t-1}-2$. In one resolution pin all $a$ bits and recurse on the $b$ diameters in the common remaining face. The other resolution reverses the roles. This costs $2^a 2^{b-t}+2^b 2^{a-t}=2^{k-1-t}$ terms. Each resolution has full absolute mass on the two resolved bits, so the normalized overhead doubles per level.

For one-term importance sampling of the normalized signed sum, a proposal $q(i,x)$ gives the estimate $f(x)B_i(x)/(Nq(i,x))$. For $|f|=1$ its second moment is at least $C^2$ by Cauchy–Schwarz. Sampling proportionally to absolute weight attains equality. A balanced bit observable has mean zero, so this cost can appear directly as variance. This result is specific to that estimator. [Quasiprobability simulation and absolute mass](https://arxiv.org/abs/1503.07525)

## Exhaustive comparison

The standard expansion resolves every crossing by the classical Plücker relation and collects identical planar bracket products. For each pair of crossing links it replaces the product of their oriented determinants by the sum of the two other determinant products. The orientation uses increasing port order. These are standard ways to expand a crossing. [Nakamigawa](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v23i1p7/pdf) · [Anthropic, §4 and Appendix H](https://github.com/anthropics/formal-math/blob/main/eth/paper.pdf)

The alternative recursion either slices one bracket into its two assignments or resolves one crossing and recurses separately in each child. It minimizes leaf count over such trees. The signed rank over arbitrary real factors can be smaller. The half-size column uses the more specific two-link construction above whenever both resolutions can each retain $m$ requested links. Its overhead is exactly two.

| Ports | Targets | Full expansion beats slicing | Mixed recursion beats slicing | Connected wins / connected cases | Half-size certificates, all targets |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 3 | 0 | 0 | 0 / 1 | 0 |
| 6 | 15 | 0 | 1 | 1 / 4 | 0 |
| 8 | 105 | 0 | 9 | 1 / 27 | 1 |
| 10 | 945 | 0 | 146 | 81 / 248 | 11 |
| 12 | 10,395 | 0 | 1,990 | 546 / 2,830 | 190 |

Connectedness refers to the graph whose vertices are requested links and whose edges are crossings. The catalogue is exhaustive over labeled matchings, including equivalent rotations. The signed checker expands every reported winning tree over the integers and compares every coefficient with the target. A fixed signed permutation at one end of each original link converts bracket products back to equality without changing support size or absolute mass. We developed this recursion after examining the catalogue. The counts measure constructions on these labeled instances, with no inference about application frequencies. [Classical planar basis](https://doi.org/10.1093/imrn/rnx164) · [Earlier crossing identity](https://github.com/anthropics/formal-math/blob/main/eth/paper.pdf)

**Larger-size check.** We froze the recursion and sampled 1,024 distinct labeled 14-port matchings uniformly without replacement with seed 20261215. It beat the positive cost on **240 of 1,024** cases, including 83 of 264 connected cases. All 240 constructions passed the integer comparison. This tests transfer to a larger size under the same mathematical distribution.

## Does this save arithmetic?

Contract the four diameters against the eight-port tensor $H(x)=\operatorname{tr}(A_0[x_0]\cdots A_7[x_7])$, with arbitrary dense square matrices of width eight. The table reports scalar multiplications under ordinary dense pairwise contraction. Signs and permutations cost zero. The counts exclude the final scalar additions. Each layout uses an optimal binary contraction tree. This is an operation-count comparison with no timings.

| Method | Independent slices | Reuse identical slice subproblems |
| --- | ---: | ---: |
| Positive slicing, best of keeping zero or one diameter | 33,280 | 23,040 |
| Four signed terms, two resolution families | 24,832 | 24,832 |
| Direct contraction allowing crossings | 22,656 | 22,656 |

The [tree optimizer](ring.py) considers every bipartition of a site subset. The cost of merging two children is the product of the dimensions of all indices in the union of their boundaries. A subtree may be cached over assignments to exactly the sliced bits incident on it. We use a common tree within each slice family, without caching across different layouts. The independent-slice saving disappears with this reuse control. Direct contraction is cheapest in this example. The model omits memory traffic, additions, hardware effects and optimizations beyond the specified trees.

Run `python experiments/planar/slicing.py` and `python experiments/planar/ring.py` from the repository root. The proofs and tests delimit the claims. Literature priority of the combined bounds remains open.
