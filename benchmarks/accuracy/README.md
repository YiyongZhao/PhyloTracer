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

## Ordinary screen results

In the base design (1,000 families, base condition), seven scenarios each
contributed ten replicates. The comparison group included autopolyploidy,
ancestral whole-genome duplication and introgression. A positive result
in this group need not be a false detection of gene flow.

| Correction on the same raw tests | Focal signal without allopolyploid origin | Focal signal with allopolyploid origin |
|---|---:|---:|
| Run-wide Benjamini–Hochberg | 17/50 | 17/20 |
| Per-matrix Bonferroni | 22/50 = 0.44 (95 % interval 0.300-0.587) | 17/20 = 0.85 (0.621-0.968) |

The pre-registered per-matrix analysis used exact Clopper–Pearson intervals.
The ordinary command applies Benjamini–Hochberg across the entire run.

The D6 and D3 designs used `--dup_species_num 2 --deepvar 1`.
The six scenarios without allopolyploid origin included introgression
into a diploid or a retained copy after whole-genome duplication.

| Design | Any signal without allopolyploid origin | Focal combination with allopolyploid origin | Alternative H with allopolyploid origin | Both H calls in the same positive replicate |
|---|---:|---:|---:|---:|
| D6 | 68/120 | 35/60 | 32/60 | 31/60 |
| D3 | 70/120 | 38/60 | 5/60 | 5/60 |

The last two types of hybrid assignment can coincide. Count each replicate
once per endpoint. These numbers cannot estimate a false-positive rate
under complete isolation.

### Sensitivity to duplication thresholds

A separate simulation used the same seven scenario types as the base design
with ten new replicates per scenario and a run-wide Benjamini–Hochberg filter.
Each pair of settings used the same gene trees. These additional counts are
reported separately because `replicates.tsv` covers only base, D6 and D3.

| Focal species | Shared species required | Maximum depth difference | With allopolyploid origin | Without allopolyploid origin |
|---|---:|---:|---:|---:|
| 6 | 1 | 100 | 19/20 | 20/50 |
| 6 | 2 | 1 | 15/20 | 17/50 |
| 3 | 1 | 100 | 19/20 | 21/50 |
| 3 | 2 | 1 | 19/20 | 19/50 |

More permissive thresholds can increase calls under both histories.
A HyDe signal is not evidence of hybrid origin on its own.
