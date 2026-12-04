# Where extra Euclidean placements cannot improve pruning

Consider exact restriction by one linear map per site, over any field. The source S is a single tensor product of shared-index tensors on arbitrary subsets of the sites. A shared-index tensor of dimension q has nonzero entries only where its incident indices all agree. The target T is an explicit block direct sum of products of such tensors. Each block is disjoint at every party. In this class, demanding the Euclidean price inequalities for *every* placement is equivalent to demanding every bipartition matrix-rank inequality. This includes testing a diagonal rank budget against a target in this class. It leaves arbitrary residuals and multi-block sources open.

For nonconstant placements let p_U be the normalized measure of hyperplane cuts giving the labelled bipartition U. Take one-dimensional projections, integrate thresholds between the extreme projected sites, then normalize by total projected width integrated over directions. The probability a cut separates a subset E is exactly its normalized mean width W(E)/W(all). For any single hypergraph product B the crossing-edge rank formula and the shared-index price rule therefore give

    F(B) = product over cuts U of rank_U(B) ^ p_U.

Cuts grouping collocated sites simply exclude partitions that would split them. Nonzero test objects have positive ranks. If S passes every cut test, write r(b,U) = rank_U(target block b) / rank_U(S). Matrix rank adds on these block sums, so sum_b r(b,U) ≤ 1 for every U. By direct-sum additivity of the spectral point and weighted AM–GM,

    F(T)/F(S) = sum_b product_U r(b,U)^p_U ≤ sum_U p_U sum_b r(b,U) ≤ 1.

Conversely, placing the two sides of any cut at two distinct locations produces the matrix-rank comparison on that partition. Locally grouping original legs may introduce unused ambient coordinates, which inclusion and projection remove. The forward argument requires the single-product source. It is precisely the step that fails for a multi-block source.

The cut-integral calculation for shared-index products already appears in Huanyi Zhou's December 2 revision; the block-target extension above is an elementary consequence. We use it to exclude redundant work. It neither asserts equality with cut functionals on arbitrary tensors nor proves the 9/4 exponent via a Euclidean triangle. [OpenAI manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex) · [Zhou, section 4](https://arxiv.org/pdf/2611.38525v2#page=69)

The finite check uses the four corners of a 3-by-4 rectangle. Every intersite distance is an integer. For the seven unordered nontrivial cuts, masks 1 through 7 (modulo complementation), the cut weights have numerators (1,1,2,1,0,1,1) and common denominator 7. The code verifies them against half-perimeter widths for every support. It checks the AM–GM implication on 5,000 deterministic constructed cases. Every label dimension is a power of 128, so evaluating the spectral values needs only integer arithmetic. This last convenience makes these compressed instances mathematical controls, not hardware workloads.
