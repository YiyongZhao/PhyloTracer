# Recalculating ordinary Hybrid_Tracer screen frequencies

Run `python benchmarks/accuracy/summarize.py` from the project root. The input
`replicates.tsv` contains one row per simulated data set per design. This
reproduces the reported proportions from indicator variables. It does not
simulate alignments or repeat tree inference.

| Design | Species in the focal clade | Scenarios | Replicates per scenario |
|---|---:|---:|---:|
| base | 6 | 5 without and 2 with allopolyploid origin | 10 |
| D6 | 6 | 6 without and 3 with allopolyploid origin | 20 |
| D3 | 3 | 6 without and 3 with allopolyploid origin | 20 |

These counts describe the specified simulation designs and do not estimate
performance of the default five event batches.

The base panel uses the 1,000-family simulation and records both run-wide
Benjamini–Hochberg and per-matrix Bonferroni decisions at 0.05. D6 and D3
use the ordinary screen with two shared species and a depth difference of
at most one. The designs share replicate identifiers. Do not pool them as
independent observations.

- `origin` is 1 for simulated allopolyploid origin and 0 for comparison scenarios,
  including introgression. A zero does not guarantee absence of gene flow.
- `focal` records a retained target combination with the designated H and
  relatives. `matrix_bonferroni` records this endpoint for the base correction.
- `any_signal` records any retained row. `wrong_h` records at least one
  alternative H in a positive replicate. `NA` denotes an unreported endpoint.
- `both` is the intersection of `focal` and `wrong_h`. Multiple directions can
  pass in one replicate. Each replicate contributes at most once per endpoint.

The denominator is all replicates for the specified design and origin.
The base intervals use the two-sided exact binomial method at 95%.
These frequencies do not evaluate the grouped focal workflow.
