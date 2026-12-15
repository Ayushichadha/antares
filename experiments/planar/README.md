# How many planar pairings reproduce crossed binary links?

**Scope.** The result here requires a perfect matching in each term. Allowing fixed single ports reduces the star’s positive cost from sixteen to two. The [slicing comparison](slicing.md) proves a different four-versus-eight separation under that broader rule and checks actual arithmetic costs. The [noisy model](noise.md) studies how the choice of layout affects approximation.

Put an even number of ports around a circle. A requested link gives its two endpoints the same fair bit, independent of all other requested links. A branch may use any noncrossing perfect matching of the ports. Each edge supplies a two-dimensional equality tensor, and each endpoint applies its own real linear map. Add the branches, allowing repeated matchings. Cost counts branches. With nonnegative maps, a normalized output is a mixture of products over edges. Each edge can generate any nonnegative two-by-two table by transforming one endpoint of its equality tensor. The signed version allows negative intermediate coefficients and requires the same final target.

For four requested links on eight ports, a connected crossing pattern costs **16 nonnegative branches**. **Eight signed branches suffice**. With only eight nonnegative branches, the optimal excess expected log loss is **one bit per observation**. Both models can choose from every planar perfect matching. The statements below give families of arbitrary size.

## Exact positive cost, for any requested matching

For a target with k links, let m be the maximum number shared by any one allowed planar matching. The positive cost is exactly **2^(k−m)**. Every branch of an exact positive sum has support inside the target. Under that branch, endpoints in different edges are independent. If a requested link is split between edges, its two bits can be equal almost surely only if both are fixed. A branch therefore covers at most 2^m of the 2^k target strings. Conversely use a matching sharing m links, copy its shared bits fairly, and fix the other k−m bits by the branch index. This also gives an exact stochastic construction after normalization.

## Why signs give a saving at every even k

Number the ports from 0 to 2k−1. Request (0,k) and all (i,2k−i) for 1 ≤ i < k. The central link crosses each other link once. The others are nested. For even k every requested link joins ports of the same parity. Every edge of a planar perfect matching must enclose an even number of ports, so its endpoints have opposite parity. Hence m=0 and the positive cost is 2^k.

Replace equality on each requested link by the oriented binary determinant, denoted [ab]. A signed permutation on one endpoint per requested link exchanges this tensor with equality. For a < b < c < d, the classical Plücker relation gives

    [ac][bd] = [ab][cd] + [ad][bc].

Each resolution removes at least one crossing. To see this, cut the circle at the endpoints of a third chord. If it crossed neither original chord, all four endpoints of the intersecting pair were on the same side. If it crossed one, the split is one against three and the number stays one. If it crossed two, the new number is at most two. After at most k−1 successive resolutions along any branch of the expansion, every term is planar. Thus **at most 2^(k−1) signed branches suffice**. Applying the same sitewise inverse maps to every term recovers the original equality target. This is an upper bound on signed cost. The identity and the planar basis are classical. [Russell and Tymoczko](https://doi.org/10.1093/imrn/rnx164) · [Fomin and Pylyavskyy](https://doi.org/10.1016/j.aim.2016.03.030)

## What the gap costs a probability model

Suppose no allowed matching shares a requested edge. Let P be the target and Q a mixture of r edge-product distributions. Its squared probability affinity, the square of the sum of pointwise geometric means of P and Q, is at most r/2^k. To prove this, take the entrywise square root of each edge probability table in one normalized branch. Each table has Frobenius norm one. Summing the branch's square roots over the target strings contracts these matrices around cycles obtained by identifying the two ends of each requested link. Every cycle has length at least two. Its trace in absolute value is at most the product of the Frobenius norms, by matrix Cauchy–Schwarz and submultiplicativity. This works also for two parallel edges. The resulting sum is at most one. For weights w of the branches, subadditivity of square root and Cauchy–Schwarz give affinity at most 2^(−k/2) times the sum of sqrt(w), hence the bound.

Jensen's inequality gives forward divergence in bits at least minus the base-two log of squared affinity. For r=2^h, 0 ≤ h ≤ k, the resulting **k−h extra bits per draw** are sharp. In each branch, fix h requested bits and draw the two endpoints of each other requested bit independently and fairly. Mix uniformly over the fixed bits. All target strings receive probability 2^(−2k+h). Thus the lower bound holds even after optimizing the positive model for likelihood.

A repeated-task control has k/2 disjoint four-port swaps. All requested links again have equal-parity endpoints. The signed construction now takes at most 2^(k/2) branches, and a positive model with that budget incurs exactly k/2 extra bits per observation. This bound allows positive branches to wire across blocks. For this explicit repeated construction, the sum of absolute entry masses of the individual signed branches is 2^(k/2) times the final absolute mass. Each four-port block has two terms of absolute mass four and target mass four, and these ratios multiply. Direct sampling by absolute weights suffers from this cancellation. The connected family above separately demonstrates a saving when the demands do not decompose into independent crossing groups.

**Independent readout errors.** Flip the second endpoint of each requested bit with probability p, independently. The signed construction remains exact by composing with the local noise channels. Conditional on each fixed pattern of flips, the target is uniform on shifted equality strings. Permuting the bit at a flipped endpoint preserves the planar mixture class. The previous affinity argument therefore gives conditional divergence at least k−log₂ r against any one candidate mixture Q. The conditional laws have disjoint supports, since the two endpoints determine the flip. Averaging these divergences gives the divergence of the noisy target against Q plus the entropy k h₂(p) of the flip pattern. Consequently the noisy excess log loss is at least k−log₂ r−k h₂(p) bits per observation, or zero if that bound is negative. For the repeated-task family at the signed budget and 5% flips, every outcome has positive probability and the nonnegative penalty is at least **0.2136 bits per requested link**. This is a lower bound. An achievable positive approximation encodes half the requested bits, generates their noisy partners and draws the remaining endpoints independently, giving 0.3568 extra bits per link.

## Exhaustive control

Every target in the table received the same comparison. A certified gain means the number of distinct planar terms in the collected determinant expansion is less than the exact positive cost. Connected means that any two requested links are linked by a chain of crossings. Absence of a certificate leaves other signed constructions open. The rule and 12-site evaluation were recorded before running the catalogue.

| Ports | All targets | Certified gains | Connected targets | Connected gains |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 3 | 1 | 1 | 1 |
| 6 | 15 | 6 | 4 | 0 |
| 8 | 105 | 37 | 27 | 5 |
| 10 | 945 | 255 | 248 | 0 |
| 12 | 10,395 | 2,048 | 2,830 | 91 |

The verifier expands integer tensors independently of the crossing-count proof for all targets through eight ports and for the two stated families through sixteen ports. It also checks the probabilities of the matching log-loss construction. Run `python experiments/planar/check.py` from the repository root. These are costs of a specified representation. A generator with direct access to the requested links just draws k bits and copies them. Priority of the combined branch-cost and likelihood statements remains open. [CPU verifier](check.py)
