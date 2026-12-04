# Exact matrix-multiplication search pilot

A complete two-product repair of Strassen’s algorithm over the two-element field has a cheap exact baseline. On 21 repairs it found every completion in 0.041 seconds including setup. Adding three certified geometric cut tests to the same search took 0.469 seconds. The tests excluded every dead prefix. Their arithmetic cost outweighed the dictionary lookups they saved. This is a small finite search with a dictionary that fits in memory.

## Reproduce the measurements

Run `python pilot.py` from this directory with a standard Python installation. The seven 4-bit triples encode Strassen’s coefficient vectors, with bit 0 denoting the top-left matrix entry, in row-major order. In characteristic two all signs coincide. The script independently builds the schoolbook tensor and checks the XOR of the seven products against it. Enumerating all pairs of erased products leaves 21 disjointly indexed repair tasks. Each of the 3,375 nonzero rank-one tensors is a possible first product, and every nonzero outer product occurs exactly once over this field. XOR leaves a suffix whose membership in the same dictionary is necessary and sufficient. This directly solves the coefficient-matching equations for the two open slots. Five summands stay fixed. [Strassen, Gaussian elimination is not optimal](https://doi.org/10.1007/BF02165411) · [AlphaTensor search by successive rank-one subtraction](https://doi.org/10.1038/s41586-022-05172-4)

| Filter before dictionary | Prefixes rejected | Lookups | Ordered completions | Median search (s) | Including setup (s) |
|---|---:|---:|---:|---:|---:|
| None | 0 | 70,875 | 42 | 0.018 | 0.041 |
| First mode cut | 70,791 | 84 | 42 | 0.461 | 0.485 |
| All mode cuts, early exit | 70,833 | 42 | 42 | 0.446 | 0.469 |

The degenerate placements used in this benchmark recover log flattening rank via the two-site Schmidt decomposition. With one slot left, rank greater than one in any mode certifies rejection. Each repair has two completions exchanging the original two products. The script verifies that count per case. These 21 cases share one target and are positive by construction. Three timed runs per method followed common atom and target setup. The last column adds common setup time to each median. Process startup is excluded. The serial, fixed-order timings are descriptive. Python implementation details affect the ratio. The exact rejection counts and equivalence result do not depend on timing. [Reproducer](pilot.py)
