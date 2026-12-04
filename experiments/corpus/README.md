# Three-term completion screening on two published schemes

One classical exterior (Koszul) flattening certified 20 additional impossible residuals on each scheme. All incremental certificates came from a deliberately constructed within-span perturbation. Neither method rejected any of the 40 residuals with a planted three-term completion.

| Cases per scheme | 4×4×4 mode | 4×4×4 exterior | Held-out 3×4×7 mode | Held-out 3×4×7 exterior |
|---|---:|---:|---:|---:|
| Delete three (20) | 0 | 0 | 0 | 0 |
| Delete four, budget three (20) | 20 | 20 | 20 | 20 |
| Double one retained term after deleting three (20) | 20 | 20 | 20 | 20 |
| Append product of three factor sums after deleting three (20) | 0 | 20 | 0 | 20 |

Entries count rejections. Each trial reused one draw for its four paired cases. The last two rows alter a partial decomposition. Their infeasibility follows from the measured bounds. The same applies to the four-deletion row, since four terms alone provide only an upper bound. The rank budget was fixed even when the partial length changed. The within-span construction uses the deleted vectors and deliberately defeats mode rank by keeping each of the three mode spaces at dimension at most three. Its frequency is a design choice. Natural search prefixes were never sampled.

## Certificate

Both pinned inputs use coefficients scaled by two in each factor. Their sum therefore gives eight times the multiplication tensor, verified here after mapping the Gaussian integer i to 10 modulo 101. A modular nonzero minor lifts to a nonzero Gaussian-integer minor. This proves the same rank lower bound over the complex numbers, even allowing completion factors with arbitrary complex coefficients. For a mode matrix each simple tensor contributes rank at most one. After projecting mode zero to dimension three, the exterior matrix of a simple tensor is a Kronecker product of a three-by-three skew-symmetric matrix with a rank-one matrix, hence has rank at most two. A modular exterior rank greater than six therefore rules out every three-term completion. A failure to reject would leave feasibility open. The script and saved term indices reconstruct each witness.

## Compute and scope

| Scheme | All 80 mode tests, CPU ms | All 80 exterior tests, CPU ms | Mode completed / rejected under shared cap | Exterior completed / rejected under shared cap |
|---|---:|---:|---:|---:|
| Development | 117.25 | 26.49 | 19 / 10 | 80 / 60 |
| Held-out transfer | 168.82 | 40.42 | 19 / 10 | 80 / 60 |

One process, one pass in fixed order. The cap is the faster method's full measured CPU time. Timings exclude fixture construction. The generic elimination routine computes full ranks and scans even wide zero tails in the mode matrices. These implementation timings do not establish superiority over optimized or early-terminating ordinary rank tests. The equal-case comparison measures certificate strength independently of timings. The experiment examines 160 residuals across both schemes and does no exhaustive search over prefixes or completion dictionaries. No downstream search-time reduction was measured.

## Replay

Run `OPENBLAS_NUM_THREADS=1 python screen.py` from this directory. The script checks the input pins and multiplication tensors and writes per-case ranks, timings and term indices in results.json. The sampling and evaluation design in protocol.md was written before evaluating either scheme (SHA-256 7b2b528f2f0671af27dfb79f37a48f673b0d20eb9168b4d1465a3dee76b97fa4). The frozen design uses seed 19417 on each scheme and one fixed projection per input dimension. These are public examples previously analyzed for other questions, with the second held out specifically from selection in this screen.
