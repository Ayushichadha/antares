# Antares

Antares investigates whether geometric invariants can rule out impossible exact tensor constructions cheaply enough to help algorithms that search for them. The starting point is OpenAI’s November 2026 manuscript on Euclidean geometry in the asymptotic spectrum of tensors. All experiments run on a CPU and use exact correctness checks. [Primary manuscript](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex)

## Results

| Experiment | Result |
| --- | --- |
| [Scope of geometric pruning](experiments/cut-boundary/README.md) | When the source is a single product of shared-index tensors and the target a block sum of such products, all Euclidean placements impose exactly the bipartition rank tests. This follows from the published cut formula via weighted AM–GM. |
| [Three-site obstruction](experiments/obstructions/README.md) | A finite family passes several exact rank tests but fails a triangle price test. Existing support functionals and a matrix-pencil test also exclude it. |
| [Four-site obstruction](experiments/four-site/report.md) | A planar placement excludes a conversion that passes every collinear placement, every bipartition and the tested maximum product-contraction ranks. A codimension-one substitution argument independently excludes it. |
| [Measured rank-completion search](experiments/search/README.md) | On 21 two-term repairs of a 2×2 multiplication over the two-element field, all 70,833 dead prefixes could be excluded. Direct dictionary lookup was faster than adding three cut checks. |
| [Published coefficient corpus](experiments/corpus/README.md) | A classical exterior rank bound rejected 20 additional within-span perturbations on each of two published schemes. These cases are changes of basis and padding of the same three-term pattern; they test robustness to representation. No natural-prefix speedup was measured. |
| [Small worked example](experiments/intro-example/README.md) | A shared five-valued label cannot be obtained from the specified direct sum of three binary wires. Both price and slice rank certify the obstruction. |

[Independent review and prior-art checks](experiments/review/README.md)

**Research decision.** Keep planar, multi-branch constructions as the main tensor lead. For a useful finite search filter it must save total time against existing contraction and substitution tests on independently motivated cases. The current evidence demonstrates separations between specified tests. It provides no measured search speedup attributable to a new geometric invariant and no faster matrix multiplication kernel.

## Reproduction

Use Python 3.12 with NumPy and SymPy. From a fresh checkout run:

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The replay uses a temporary working copy so new timing measurements leave the checked-in records intact. It includes the original search, corpus data checks, and an independently implemented finite-field verification. Timings depend on the machine. The corpus protocol and input attribution are available in the repository. [Protocol](experiments/corpus/protocol.md) · [Data provenance](data/README.md)
