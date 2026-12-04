# How many branches does it take to rewire four tensors?

At sites A, B, C and D, consider the three ways to pair the sites. Write H for AB and CD, V for AD and BC, and X for AC and BD. A wire of width $q$ is the tensor $\sum_{i=1}^q e_i\otimes e_i$. A matching is a product of two wires. Each branch of a direct sum has a separate local space at every site. The allowed operation is one arbitrary linear map at each site.

Start with $m$ horizontal branches of width two and one vertical branch of width $d$. The goal is one crossed matching of width $d$. The minimum branch counts are

| Target width | To pass every Euclidean placement | To construct the target |
| --- | ---: | ---: |
| 3 | 2 | 3 |
| 4 | 4 | 6 |
| 5 | 6 | 10 |
| Integer $d\ge3$ | $\lceil(d^2-1)/4\rceil$ | $d(d-1)/2$ |

Thus even optimizing the geometric test over every placement in every real Hilbert space can undercount the branches needed for this finite conversion by a factor approaching two. The construction below gives the actual maps. Whether the width-three example admits an asymptotic restriction is open in this study.

## Exact construction cost over any field

More generally, if the vertical width is $k$, the minimum horizontal count is $d^2-s(s+1)/2$ for $s=\min(k,d)$. Zero vertical width means that branch is absent.

Flatten the target into a matrix with row index AB and column index CD. It becomes $I_{d^2}$. Project the vertical wires to their first $s$ coordinates. This gives the swap on the $s$-by-$s$ block. Within that block, identity minus swap is

$$\sum_{i<j} (e_i\otimes e_j-e_j\otimes e_i)(e_i\otimes e_j-e_j\otimes e_i)^T.$$

Each summand is one horizontal branch because its AB and CD vectors each have matrix rank two. For every ordered pair outside the block, one basis projector supplies the corresponding identity entry. This uses $\binom{s}{2}+d^2-s^2$ branches, including in characteristic two.

For the lower bound, any vertical branch acts on row and column coordinate spaces $U,W$ by $L(u\otimes w)=Bw\otimes Cu$ with $B:W\to U$ and $C:U\to W$ of ranks at most $k$. A horizontal branch has matrix rank at most one in this flattening, whatever its wire width. Thus $m\ge\operatorname{rank}(I-L)$.

A fixed vector of $L$ lies in the tensor product of the stable images of $BC$ and $CB$ since $L^2=BC\otimes CB$. These images, obtained after taking $d$ powers, have the same dimension $r\le s$. Indeed $B$ and $C$ carry each into the other and are injective there. Extend scalars to triangularize $M=BC$ on the first stable image, and take the images under $C$ of that basis on the second. In these coordinates a fixed vector is a matrix $Z=MZ^T$. Its upper triangle determines it. If this triangle vanishes, $Z$ is strictly lower triangular and $MZ^T$ is upper triangular, forcing $Z=0$. Consequently the fixed space has dimension at most $r(r+1)/2$. Scalar extension preserves rank, proving the bound over the original field. This uses classical transpose-Stein linear algebra. Priority for its application to this matching problem is unverified. [Chiang, Lemmas 2.1–2.2](https://arxiv.org/abs/1305.4243) · [Earlier dimension formula over the complex field](https://doi.org/10.1080/03081087.2012.750656)

## Optimizing all Euclidean placements

For a nonconstant placement divide all distances by the mean width of the sites, normalized to assign a segment its length. Write $a,b,c$ for the sums of the two normalized distances in H, V, X. The source and target have spectral values $m2^a+d^b$ and $d^c$. This evaluates the specific geometric family in Theorem 1.1. Constant placements give zero log price to both nonzero tensors. [Euclidean geometry in the asymptotic spectrum of tensors, Theorem 1.1 and §5](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf)

**Claim.** The supremum of $(d^c-d^b)/2^a$ is exactly $(d^2-1)/4$ for all real $d\ge3$. Placing A with D and B with C at the other end of a segment gives $(a,b,c)=(2,0,2)$ and attains the value. The following bounds prove optimality.

Each normalized distance is at most one. Each triangle has half-perimeter at most one by monotonicity of mean width. The triangle inequalities and the sum of the four perimeter bounds give $c\le a+b$ and $a+b+c\le4$. If the two distances contributing to $c$ are $x,y$, then $c-1\le xy$. Ptolemy’s inequality and the arithmetic–geometric mean bound give $xy\le(a^2+b^2)/4$. These inequalities hold in every Hilbert space, with coincident sites allowed.

Put $u=2-c$ and let $s=2-a$ when $a\ge15/8$, or $s=2-b$ when $b\ge15/8$. The other matching sum is at most $u+s$. If $s>u$, Ptolemy gives $s-u\le[s^2+(s+u)^2]/4\le5s^2/4\le5s/32$. In either case $s\le32u/27$.

- When $a\ge15/8$, $2^s\le d^u$ since $2^{32/27}<3$. Hence $(d^c-d^b)2^s\le(d^{2-u}-1)2^s\le d^2-1$.
- When $b\ge15/8$, only $s>u$ can give a positive numerator. Write $L=\log d$. Then $(d^c-d^b)/d^2\le e^{-uL}(s-u)L\le5/27<2/9$. Since $2^a\ge1$ and $(1-d^{-2})/4\ge2/9$, the claimed bound follows.

On the remaining closed square $0\le a,b\le15/8$, put $v=2-b$ and $t=d^{-v}$. It suffices to prove $t^{u/v}-t\le (2/9)2^a$ uniformly for $0\le t\le1$. The linked verifier covers this square with 108 rational rectangles. On each it bounds $c$ above using the inequalities just derived and rounds $u/v$ down to $r=p/256$. For $0<r<1$, the maximum of $t^r-t$ is $(1-r)r^{r/(1-r)}$. Raising both sides to an integer power checks the comparison using fractions. The endpoint and nonpositive cases are handled directly. Thus a finite calculation proves the bound simultaneously for every placement and every $d\ge3$. A second implementation checked the middle region on 14,400 fixed rectangles with 256 intervals in $t$.

Run `python experiments/four-site/capacity.py` from the repository root. It also constructs all target entries over the integers through width 12 and exhausts the 262,144 binary matrix pairs at width three. [Verifier](capacity.py) · [Earlier example in which a square detects an obstruction](report.md)
