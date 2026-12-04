# Antares

Can tensor geometry tell when one tensor construction is impossible, and can that information make an exact search faster? Antares tests these questions on a CPU. The geometric tests come from OpenAI’s work on Euclidean geometry in the asymptotic spectrum of tensors. [Manuscript](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026)

- **Four-site tensor conversion.** Putting four sites on a square rules out a conversion that passes every straight-line placement and every bipartition rank check. An elementary substitution proof reaches the same conclusion. [Proof and controls](experiments/four-site/report.md)
- **Exact matrix multiplication search.** In 21 repairs of Strassen’s formula over the two-element field, rank checks rejected all 70,833 dead ends. Direct lookup still finished faster. [Experiment and results](experiments/search/README.md)

Run both checks from the repository root with standard Python 3.

```sh
python experiments/four-site/check.py
python experiments/search/pilot.py
```
