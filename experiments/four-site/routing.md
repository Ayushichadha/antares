# What cancellation buys in four-site rewiring

At four sites in cyclic order, $H_q$ pairs AB and CD, $V_q$ pairs AD and BC, and $X_q$ pairs AC and BD, using two independent equal-label wires of width $q$. The source is the direct sum $S=H_2\oplus H_2\oplus V_3$. Each site can apply one linear map to its own share. The unrestricted asymptotic rate, in copies of $X_3$ per input, is one. [Definitions and unrestricted proof](capacity.md#width-three-under-tensor-powers)

## Nonnegative maps

Let $B_n$ be the largest crossed width obtainable from $S^{\otimes n}$ by real local maps whose entries are nonnegative in the displayed wire and branch bases. Put $L=\log_2 3$, $p=L/(1+L)$ and $H_2(t)=-t\log_2 t-(1-t)\log_2(1-t)$. Then
$$
\log_2 B_n=n\gamma-\tfrac14\log_2 n+O(1),
\qquad \gamma=p+\tfrac12[H_2(p)+p]=1.401090\ldots .
$$
This gives $\gamma/L=0.883989\ldots$ copies of $X_3$ per source copy. Arbitrary linear maps attain rate one. The exact widths already differ at two copies.

| Source copies $n$ | Upper bound on target cells $B_n^2$ | Attained nonnegative width $B_n$ |
| ---: | ---: | ---: |
| 1 | 3 | 1 |
| 2 | 21 | 4 |
| 3 | 141 | 11 |
| 4 | 721 | 26 |
| 5 | 6,553 | 80 |

**A two-cut upper bound.** Expand the source power into individual branch words. A word with $h$ horizontal slots has two opposite horizontal wires of dimension $2^h$ and two opposite vertical wires of dimension $3^{n-h}$. There are $N_h=\binom nh2^h$ such words. Every word image has nonnegative coefficients, so it can contribute only at target cells $(i,j,i,j)$. On each of the cuts $AB|CD$ and $AD|BC$ these cells have distinct rows and distinct columns. A word contributing to $k$ cells therefore has rank $k$ on both cuts, even when its positive coefficients differ. Its two input ranks are $9^{n-h}$ and $4^h$, respectively. Every target cell occurs, giving
$$
B_n^2\le A_n=\sum_{h=0}^n N_h\min(4^h,9^{n-h}).
$$
This upper bound allows arbitrary nonnegative local mixing and overlap between words.

**Matching the leading and logarithmic terms.** Keep just the words of one type $h$. Conditional local permutations identify their network tensors, leaving a shared $N_h$-valued branch label. Retain $\lfloor\sqrt{N_h}\rfloor^2$ labels and interpret each as an ordered pair. Sites A,C keep its first component and B,D its second. This produces two independent opposite wires of width $\lfloor\sqrt{N_h}\rfloor$. In the common network take $s=\lfloor\sqrt{\min(2^h,3^{n-h})}\rfloor$. Send one $s$-valued label along each of the two paths from A to C and one along each of the two paths from B to D. Every edge carries two labels and has room for $s^2$. At each intermediate vertex equate the two incident copies of the routed label. The pair of paths supplies width $s^2$ to each diagonal. Tensoring the two supplies gives at least a fixed positive constant times $\sqrt{N_h\min(4^h,9^{n-h})}$ in side width using zero-one maps.

To evaluate the sum, let $T_h=N_h\min(4^h,9^{n-h})$. The two powers cross at $h=np$. Below that point $T_{h-1}/T_h=h/[8(n-h+1)]\le L/8<1$. Above it $T_{h+1}/T_h=2(n-h)/[9(h+1)]\le2/(9L)<1$. Thus $A_n$ is within a constant factor of the larger of its two terms at $\lfloor np\rfloor,\lceil np\rceil$. Stirling’s formula gives $T_h=\Theta(2^{2n\gamma}/\sqrt n)$ at either index, since $h=np+O(1)$ and $0<p<1$. The single-type construction and the summed upper bound now give the claimed $-\tfrac14\log_2 n$ correction.

The leading-rate argument also applies to any finite list of square-network branches with horizontal and vertical wire widths $(u_j,v_j)$, listing repeated branches separately. For a frequency vector $t$ on that list, write $H(t)=-\sum_jt_j\log_2t_j$ with $0\log_2 0=0$. The nonnegative side bits per copy equal
$$
\max_t\left[\tfrac12 H(t)+\min\left(\sum_jt_j\log_2u_j,\sum_jt_j\log_2v_j\right)\right].
$$
Indeed each type contributes its multinomial count times the smaller squared edge product to the area bound. There are polynomially many types. The path construction attains a constant fraction of the square root of the largest type contribution, and multinomial entropy estimates give the displayed limit. The logarithmic correction above uses the two geometric tail bounds specific to $S$.

**The finite tilings.** A word can fill a rectangle of $w$ AC labels by $t$ BD labels. Give the paths ABC, ADC, BAD, BCD alphabet sizes $a,b,c,d$, respectively. It suffices that $ab\ge w$, $cd\ge t$, $\max(ac,bd)\le2^h$, and $\max(ad,bc)\le3^{n-h}$. Project surplus output pairs away. Disjoint rectangles assigned to distinct words then give every target coefficient exactly once. The following tilings attain $\lfloor\sqrt{A_n}\rfloor$ in the table. Coordinates start at zero, with rows indexed by the BD label.

- At one copy retain one scalar. At two copies use the four mixed words for four rows of length four.
- At three copies fill the first nine columns with eleven one-row strips of type $h=2$. Fill the remaining two columns with five $2\times2$ tiles and one $2\times1$ tile of type $h=1$.
- At four copies tile the lower-left $16\times24$ rectangle with $4\times4$ blocks of type $h=2$. Use type $h=3$ for columns 16 through 24 in all 26 rows, for strips of lengths 9 and 7 in columns 0 through 15 of the last two rows, and for two vertical strips of height 9 starting in column 25 at rows 0 and 9. Eight $h=1$ singleton cells finish that column.
- At five copies each of 80 rows starts with a length-64 strip of type $h=3$. Forty rows finish with one length-16 strip of type $h=2$. Each remaining row finishes with strips of lengths 9 and 7 of type $h=4$. These use exactly 80, 40 and 80 words of the respective types.

Run `python experiments/four-site/routing.py` from the repository root. The verifier checks each path capacity, the word counts, complete disjoint coverage and the integer upper bound. The support-counting argument is related to earlier support-cover and nonnegative restriction methods. Priority for this four-party rate remains unverified. [Tiling verifier](routing.py) · [Chee, Le and Ta](https://arxiv.org/abs/2308.07187) · [Fiorini et al.](https://www.sciencedirect.com/science/article/pii/S0012365X12004207)

## Approximation error and cancellation

How close can the output get if a small error is allowed? Use the sum of absolute errors over all tensor entries in the original bases. Each of the $b^2$ target cells has coefficient one, so $\|X_b\|_1=b^2$. If $Y=\sum_w Y_w$ is the sum of the restricted source words, define $N$ as the sum of the **negative mass off the target cells**, counted separately in each real word image before addition. Then

$$\|Y-X_b\|_1+2N\ \ge\ b^2-A_n.$$

For each word, flatten it on the cut with the smaller source rank $r_w$. Reorder its columns so the $b^2$ target cells are the diagonal of the square flattened matrix $M$. Mark diagonal positions satisfying $|M_{jj}|>\sum_{k\ne j}|M_{jk}|$. The principal matrix on these positions is strictly diagonally dominant, hence invertible. At most $r_w$ positions are marked by the word. The union over words marks at most $A_n$ cells. On the unmarked cells, the sum of absolute diagonal contributions is at most the total off-target absolute mass of all word images. The latter equals their off-target signed sum plus $2N$, and so is at most the final off-target error plus $2N$. Each unmarked target cell requires one unit when its final diagonal error is added to its absolute diagonal contribution. Summing proves the inequality.

For nonnegative maps $N=0$. If the target rate exceeds $0.883989\ldots$, then $A_n/b^2$ tends to zero exponentially. The smallest relative error consequently tends to one, since discarding the input already has relative error one. This conclusion concerns the specified entrywise norm and normalizations.

**Sharp at two copies.** The minimum nonnegative error for any width $b$ is $\max(0,b^2-21)$. Width four and its projections cover $b\le4$. For $b\ge5$, put the four mixed strips of length four in the first four rows and place the five pure-word singleton cells in a fifth row. This hits exactly 21 unit entries with zero off-target mass. Thus at width six the best nonnegative error is **15 out of 36**.

A sharper estimate quantifies cancellation for exact signed maps. Let $m=b^2$. In each word matrix, divide each nonzero row by its absolute row sum and change its sign to make the diagonal nonnegative. The resulting matrix has induced infinity norm at most one, so its trace is at most its rank (each nonzero eigenvalue has modulus at most one). Write $D_i$ for the sum of absolute diagonal contributions at target cell $i$ across words, and $O_i$ for their off-diagonal row masses in their respective cuts. Replacing each row denominator by the larger $D_i+O_i$ gives $A_n\ge\sum_i D_i/(D_i+O_i)$. Exactness gives $D_i\ge1$ and $\sum_i O_i=2N$. Cauchy–Schwarz now gives $A_n\ge\sum_i 1/(1+O_i)\ge m^2/(m+2N)$. In particular a width-six exact signed construction must cancel at least **$90/7$** units of negative off-target mass. The explicit construction uses 66, as verified by summing its word coefficients before combining them.

**Sharp at equal ternary powers.** At $b=3^n$ use one distinct row for each of the $3^n$ words. A type-$h$ word fills a strip of length $r_w=\min(2^h,3^{n-h})^2$ using the two paths on AC and fixing BD. The length fits in a row since $r_w\le 2^h3^{n-h}\le3^n$. These strips attain exactly $A_n$ unit target entries. The minimum relative nonnegative error for the one-for-one conversion is therefore exactly $1-A_n/9^n$.

**Squared error and overlap.** The same cell budget controls the Frobenius norm, which gives each tensor entry its usual squared error. For each word its overlap with $X_b$ is the trace on its chosen flattening. By the nuclear-norm bound,
$$
|\langle Y_w,X_b\rangle|\le\sqrt{r_w}\,\|Y_w\|_F .
$$
Nonnegative words have nonnegative pairwise inner products. Summation and Cauchy–Schwarz give $\langle Y,X_b\rangle\le\sqrt{A_n}\,(\sum_w\|Y_w\|_F^2)^{1/2}\le\sqrt{A_n}\|Y\|_F$. Thus the squared overlap after normalizing both tensors to unit length is at most $\min(1,A_n/b^2)$. Completing the square gives $\|Y-X_b\|_F^2\ge\max(0,b^2-A_n)$. The same zero-one constructions attain both bounds at two copies for every $b$, and for every $n$ at $b\ge3^n$. At two copies and width six the maximum squared overlap is **$7/12$**. At any ternary rate above $0.883989\ldots$, the maximum squared overlap tends to zero exponentially. This conclusion is invariant under a common scalar normalization of the output.

Signed and nonnegative tensor-network models already exhibit expressivity gaps in probabilistic modeling. Approximation can also erase rank separations under other normalizations and choices of network. Here the resource is a fixed direct sum of wire networks, the maps are defined in the wire bases, and overlap uses unit Frobenius norm. These choices specify the scope of the error bound. [Glasser et al., NeurIPS 2019](https://proceedings.neurips.cc/paper/2019/hash/b86e8d03fe992d1b0e19656875ee557c-Abstract.html) · [De las Cuevas, Klingler and Netzer](https://arxiv.org/abs/2004.10219)

**Probability distributions.** The normalized target is the law of $(I,J,I,J)$ for two independent uniform labels $I,J\in\{1,\ldots,b\}$. Treat any nonzero nonnegative output as an unnormalized joint distribution, and rescale it to total mass $m=b^2$. Write $d_i$ for its mass at the $i$th target cell. In the row-normalized trace argument $D_i=d_i$ and $\sum_i(d_i+O_i)=m$. Cauchy–Schwarz yields
$$
\left(\sum_i\sqrt{d_i}\right)^2\le\left(\sum_i\frac{d_i}{d_i+O_i}\right)\sum_i(d_i+O_i)\le A_n m,
$$
omitting zero denominators. The squared Bhattacharyya coefficient of the two probability laws (the square of the sum of the pointwise geometric means) is thus at most $\min(1,A_n/m)$. Renormalizing the zero-one tilings attains this bound whenever they cover $\min(m,A_n)$ cells. For the width-six example the optimum is exactly $7/12$. Total variation distance is at least $1-\min(1,\sqrt{A_n/m})$, since the overlap mass $\sum\min(P,Q)$ is bounded by $\sum\sqrt{PQ}$. Above the nonnegative rate the output law therefore approaches the maximum possible distance of one from the target. The statement fixes the network resources and allows every nonnegative local map and a final normalization.

**Packing near the threshold.** Let $M_n=\max_w r_w\le 2^{2np}$, with $p$ as in the rate formula. A word can supply any strip of length at most $r_w$. Fill rows of a $b$-by-$b$ square in order, trimming the last strip in each row. Less than $M_n$ capacity is discarded per completed row. Therefore $A_n\ge b^2+bM_n$ suffices for exact nonnegative conversion. Conversely, when $b\ge M_n$ and $A_n\le b(b-M_n)$, place whole strips row-by-row, opening the next row whenever the next strip does not fit. Every closed row then contains more than $b-M_n$ cells, so all strips fit and attain the overlap bound. Since $2p<\gamma$, $M_n/\sqrt{A_n}$ decays exponentially. In particular $B_n/\sqrt{A_n}\to1$, including the binomial rounding fluctuations in $A_n$.

The optimal normalized probability errors at width six are exactly $5/18$ in total variation and $5/6$ bit per draw in excess log loss. [Proofs and finite constructions](probability.md)

## Exact two-copy signed width with two coordinate sites

Suppose that at A and C each word sends its surviving input basis labels injectively to scalar multiples of vectors in a fixed output basis at that site. The two sites may use different bases. B and D may use arbitrary linear maps. **The optimal two-copy width is six over every field** under these conditions.

Contract A and C with pairs from the duals of their two chosen output bases. The AC wire of $X_b$ gives an invertible matrix of pairings, so its determinant expansion supplies a permutation with all $b$ matched entries nonzero. Each matched contraction leaves a nonzero multiple of the width-$b$ wire on BD. Its rank is $b$, giving total rank $b^2$ across the $b$ tests.

Within a word, one A covector and one C covector select at most one input basis label each. Those opposite vertices together see all horizontal and vertical wire indices. Fixing their labels either gives zero or leaves a product vector at B,D, of matrix rank at most one after the remaining maps. In each horizontal–horizontal word at most four matched tests can contribute, since A has four input labels. The corresponding limits are six per mixed word and $b$ for the vertical–vertical word. Summing matrix-rank subadditivity over the tests gives
$$
b^2\le4\cdot4+4\cdot6+b=40+b.
$$
This excludes every $b\ge7$. The [width-six construction](capacity.md#width-three-under-tensor-powers) uses only slot permutations, coordinate truncations and tensor products of signed injections at each site in each retained word, so it attains six within this class. For unrestricted linear maps the two-copy interval remains six through eight.

The same upper bound also allows collisions at A if every input basis label still maps to zero or to a multiple of one common-basis vector. At C it suffices that each matched covector pulled back to a mixed word has matrix rank at most one when reshaped by horizontal and vertical index. To see this, fix one word and one matched pair. Before the B,D maps its contraction is a Kronecker product of the two pulled-back covector matrices, up to row and column order and transposition of a factor. Its rank is the product of their ranks. For a pure word both ranks are at most one automatically. For a mixed word, disjoint coordinate supports of the A pullbacks bound the sum of their ranks by six, and the C ranks are at most one by hypothesis. The same count $40+b$ follows. This form allows arbitrary maps at C in the five pure words.

## A finite signed conversion above the nonnegative rate

A block of **26 source copies produces 23 ternary crossed matchings** by signed integer maps. Repeating this block attains $23/26=0.884615\ldots$ over every field. The proof gives a compressed description of the local maps and uses no asymptotic comparison theorem.

Write $X_3=V_3+P$ using the three alternating corrections in the [one-copy identity](capacity.md#exact-construction-cost-over-any-field). Their sum $P$ is a sum of three products of AB and CD vectors. Thus two horizontal width-three wires and one vertical width-three wire can supply $P$. The vertical wire shares the correction index between the two ends, one on each horizontal edge. At that end apply the alternating matrix selected by the index to the horizontal wire. The other end of the horizontal wire keeps its label. Either vertical edge works.

Expand $X_3^{\otimes13}=(V_3+P)^{\otimes13}$ and set $W=3^{10}$. Each term with $i$ correction factors can use two horizontal wires of width $a=3^i$. Alternating its bridge between the vertical edges gives vertical widths $b_1=3^{13-i+\lceil i/2\rceil}$ and $b_2=3^{13-i+\lfloor i/2\rfloor}$. The desired full output is this expansion times $X_W$. For each term and each fixed BD label of $X_W$ we supply one row of $W$ AC labels. Distinct rows and terms add in the output basis.

Type-$h$ source words have horizontal width $x=2^h$ and vertical width $y=3^{26-h}$. Put $u=\lceil a/x\rceil$ and $v_j=\lceil b_j/y\rceil$. A group of $u^2v_1v_2$ such words has a common label that can be split to add independent wire factors $u,u,v_1,v_2$ to its four edges. After reserving the term's wires, each horizontal edge retains width $f=\lfloor xu/a\rfloor$ and vertical edge $j$ retains $g_j=\lfloor yv_j/b_j\rfloor$. Routing AC on its two disjoint paths supplies a strip of $s=\min(f,g_1)\min(f,g_2)$ labels. Concatenating $\lceil W/s\rceil$ strips and projecting the surplus completes a row.

The verifier gives an integer allocation of source words to all $W\binom{13}{i}$ rows for each $i$. It recomputes the cost of every row and checks the supply $\binom{26}{h}2^h$ separately at every $h$. This proves the 26-to-23 restriction without expanding exponential-size matrices. For an exact comparison with the nonnegative rate, use $\min(U,V)\le U^{7/13}V^{6/13}$ in the area bound. It gives $A_n\le(2\cdot4^{7/13}+9^{6/13})^n$. The base is below $6.977$, whereas $3^{23/13}>6.98$; both comparisons follow by integer powers. [Allocation and verifier](routing.py)
