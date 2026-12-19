# PhyloTracer

![Version](https://img.shields.io/badge/Version-1.1.1-146B74)
![Python](https://img.shields.io/badge/Python-3.12-316998)
[![License](https://img.shields.io/badge/License-MIT-465873)](LICENSE)

PhyloTracer is a command-line toolkit for evolutionary analyses of gene families.
Its 18 commands let you root and compare gene trees, retrieve candidate orthologs,
map duplication and loss, and trace relationships between polyploids and their
relatives. Each command runs independently. Keep family and gene identifiers
consistent to follow a signal from a summary table back to the source tree.

[Quick start](#quick-start) · [Workflows](docs/workflows.rst) · [Command reference](docs/analyze.rst) · [Examples](example_data/) · [Limitations](docs/limitations.rst) · [Citation](#citation)

## Quick start

Use **Python 3.12**. From the root of the [GitHub source archive](https://github.com/YiyongZhao/PhyloTracer/releases) or repository,
create an environment and install the package with its tree drawing tools.
Use the complete GitHub archive for the bundled examples.

```bash
conda create -n phylotracer python=3.12 -y
conda activate phylotracer
python -m pip install ".[viz]"
PhyloTracer --version
```

For analysis without Qt tree plots, use `python -m pip install .`.
On a Linux server without a display, set `export QT_QPA_PLATFORM=offscreen`
before plotting. See [installation](docs/installation.rst) for Docker and troubleshooting.

**Root the 100 bundled gene trees** using the reference species tree.

```bash
ex=example_data/01_Phylo_Rooter
PhyloTracer Phylo_Rooter \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --output_dir demo_roots
head -n 4 demo_roots/root_basis.tsv
```

Look in `demo_roots/` for the rooted Newick trees. The table `root_basis.tsv`
reports how each root was chosen. For this example, expect 100 family rows and
only a header in `skipped_trees.tsv`. Use a fresh output directory for every run.

## Choose a workflow

| Research question | Where to start |
|---|---|
| How does each family relate to the species tree? | [Root and compare trees](#tree-preparation-and-comparison) |
| Which sequences require closer inspection? | [Filter long branches and taxonomic outliers](#filtering-and-orthology) |
| Which single-copy subtrees can I recover? | [Ortho_Retriever](#ortho_retriever) |
| Where do gene copies diverge or disappear? | [Map duplications and losses](#gene-duplication-and-loss) |
| What evidence supports a proposed polyploid origin? | [Assess candidate histories](#polyploid-evolution) |
| How do parental affinities vary along chromosomes? | [HaploFinder](#haplofinder) |

## Prepare the inputs

Use tab-separated text files without headers. Preserve case and use the same
identifiers across files. See the [input guide](docs/input_files.rst) for examples.

| Argument | File contents |
|---|---|
| `--input_GF_list` | One family ID and one Newick tree path per row. Relative paths start at the list file's directory. |
| `--input_imap` | One gene ID and its species per row. Include every gene in the listed trees. |
| `--input_sps_tree` | A Newick species tree. Reconciliation needs a rooted, fully bifurcating tree. |
| `--input_Seq_GF_list` | Family IDs matched to nucleotide alignments for HyDe. |
| `--input_gene_length` | Gene IDs and lengths for choosing among copies. |

Root gene trees before analyses that use the direction of evolution.
A root with more than two children is treated as unrooted by commands requiring
a rooted tree. Review support labels and branch lengths before filtering.

## Command guide

Run `PhyloTracer COMMAND --help` for syntax and defaults. Each command accepts
`--output_dir`. Commands with `--threads` can use multiple worker processes.
The [manual](docs/analyze.rst) covers file formats, output columns and tested limits.

## Tree preparation and comparison

### Phylo_Rooter

Root each family using outgroup relationships and, when enough families are
available, a learned reconciliation and clock score. Run related families together
because the training set depends on the input collection. Keep the family IDs stable.

- **Required** · `--input_GF_list` `--input_imap` `--input_sps_tree`
- **Options** · `--outgroup` `--threads` `--output_dir`

### Tree_Comparator

Compare pairs of gene trees (mode `1`) or each gene tree with a species tree
(mode `2`, requires `--input_sps_tree`). The default `species_rf` compares rooted
species clusters. Use `mulrf` for RF or multi-labelled RF distances on gene copies.
Only `mulrf` uses `--rooted`. Check shared species counts before comparing distances.

- **Required** · `--mode` `--input_GF_list` `--input_imap`
- **Options** · `--input_sps_tree` `--metric` `--rooted` `--threads` `--output_dir`

### PhyloTree_CollapseExpand

Collapse internal branches below a support threshold. The `--revert` flag gives
polytomies an arbitrary binary resolution. It cannot recover the original splits.

- **Required** · `--input_GF_list`
- **Options** · `--support_value` `--revert` `--threads` `--output_dir`

### PhyloSupport_Scaler

Convert support values to a scale of `1` or `100`. Inspect trees with mixed scales before conversion.

- **Required** · `--input_GF_list` `--scale_to`
- **Options** · `--threads` `--output_dir`

### BranchLength_NumericConverter

Write branch lengths at a specified decimal precision. Choose enough places to preserve short branches.

- **Required** · `--input_GF_list`
- **Options** · `--decimal_place` `--threads` `--output_dir`

### TreeTopology_Summarizer

Count absolute topologies in single-copy trees. Relative groups use a greedy
assignment for incomplete sampling, so their sizes depend on the assignment rule.

- **Required** · `--input_GF_list` `--input_imap`
- **Options** · `--visual_top` `--output_dir`

### Tree_Visualizer

Draw annotated trees, optionally adding a heat map or duplication marks.
Choose rectangular (`r`) or circular (`c`) layout and whether to keep branch lengths (`1` or `0`).

- **Required** · `--input_GF_list` `--input_imap`
- **Options** · `--gene_categories` `--keep_branch` `--tree_style` `--input_sps_tree` `--heatmap_matrix` `--visual_gd` `--gd_support` `--subclade_support` `--dup_species_proportion` `--dup_species_num` `--deepvar` `--threads` `--output_dir`

## Filtering and orthology

### OrthoFilter_LB

Flag unusually long terminal branches. Combine the root-relative and sister-relative
criteria with `or` or `and`. Inspect the per-family removal reports alongside retained tip counts.

- **Required** · `--input_GF_list` `--input_imap`
- **Options** · `--rrbr_cutoff` `--srbr_cutoff` `--lb_mode` `--visual` `--threads` `--output_dir`

### OrthoFilter_Mono

The default `nested` rule checks a gene's sister and aunt lineages against its
taxonomic assignment. The alternative `purity` rule is sensitive to lineage size.
Real gene-tree discordance can also produce these patterns.

- **Required** · `--input_GF_list` `--input_taxa` `--input_imap` `--input_sps_tree`
- **Options** · `--method` `--support_cutoff` `--remove_clusters` `--purity_cutoff` `--max_remove_fraction` `--visual` `--threads` `--output_dir`

### Ortho_Retriever

Extract candidate single-copy subtrees and optionally check synteny.
Use `ortholog_trees.tsv` to trace each set to its family. A single copy per
species can remain after reciprocal losses of different paralogs.

- **Required** · `--input_GF_list` `--input_imap` `--input_gene_length`
- **Options** · `--input_synteny_blocks` `--synteny_threshold` `--add_outgroup` `--output_dir`

## Gene duplication and loss

### GD_Detector

Map candidate duplication events to the species tree. Choose `relaxed` for
overlap-based classification or `strict` to add depth constraints. Complementary loss
can erase all species overlap. Use `single_copy_lineage` to identify the lineage
behind AXBB or AABX, whose labels depend on the order of the species-tree children.

Count events by family and duplication node. One event can yield several gene-pair
rows. `GD_ratio` gives events per `NUM` mapped clades as a percentage and can
exceed 100 %. For the fraction of clades containing a duplication, use `GD_clade_ratio`
based on `GD_clades`.

- **Required** · `--input_GF_list` `--input_sps_tree` `--input_imap`
- **Options** · `--gd_support` `--subclade_support` `--dup_species_proportion` `--dup_species_num` `--deepvar` `--gdtype_mode` `--ils_check` `--threads` `--output_dir`

### GD_Visualizer

Plot duplication counts and types using the numbered species tree from the same detector run.

- **Required** · `--input_sps_tree` `--gd_result` `--input_imap`
- **Options** · `--output_dir` `--output`

### GD_Loss_Tracker

Trace retention and loss of duplicate copies. The `parsimony` and `accumulate` modes
count transitions differently. Specify how to treat unobserved species when genomes
or transcriptomes are incomplete. See the [loss guide](docs/gd_loss_tracker.rst).

- **Required** · `--input_GF_list` `--input_sps_tree` `--input_imap`
- **Options** · `--target_species` `--gd_node` `--include_unobserved_species` `--no-include_unobserved_species` `--node_count_mode` `--parsimony_min_support_species` `--gd_support` `--subclade_support` `--dup_species_proportion` `--dup_species_num` `--deepvar` `--threads` `--output_dir`

### GD_Loss_Visualizer

Plot the loss reconstruction using `gd_loss.csv` and its matching numbered species tree.

- **Required** · `--gd_loss_result` `--input_sps_tree`
- **Options** · `--output_dir` `--output`

## Polyploid evolution

### Hybrid_Tracer

Screen duplication-derived nucleotide alignments for admixture-compatible site
patterns. Benjamini-Hochberg correction covers all tests of the run, including
groups requested with `--split_groups`. A signal is not evidence of hybrid origin on its own.
Check the underlying families, outgroup and alternatives such as ancient duplication and loss.

- **Required** · `--input_GF_list` `--input_Seq_GF_list` `--input_sps_tree` `--input_imap`
- **Options** · `--mrca_node` `--outgroup_species` `--gd_support` `--subclade_support` `--dup_species_proportion` `--dup_species_num` `--deepvar` `--split_groups` `--output_dir`

<details>
<summary>How often did screening produce a signal in simulations?</summary>

In a pre-registered simulation (1,000 families, base condition), applying the
current correction to the raw tests yielded signals in 17/50 replicates without
allopolyploid origin and 17/20 with it. The pre-registered Bonferroni analysis
of those data yielded 22/50 = 0.44 (95 % interval 0.300-0.587) and
17/20 = 0.85 (0.621-0.968), respectively. The first group included introgression.
See the [tested limits](docs/limitations.rst) before interpreting an individual result.

</details>

### Hybrid_Event

Compare alternative origin models for a proposed polyploid and **two supplied
parental candidates**. Review the support set, eligible family count and sampling
assumptions. Calls based on fewer than about 20 families can be unreliable.

- **Required** · `--input_GF_list` `--input_imap` `--hybrid` `--parents` `--outgroup_species`
- **Options** · `--root_species` `--subgenome_labels` `--gene_blocks` `--max_copies` `--n_boot` `--seed` `--threads` `--output_dir`

### Hybrid_Visualizer

Plot HyDe summaries for focal species or monophyletic groups. Check the input
tests before interpreting a colour difference as an ancestry signal.

- **Required** · `--hyde_out` `--input_sps_tree`
- **Options** · `--node` `--output_dir`

### HaploFinder

Project gene-tree relationships onto chromosomes. Inspect `haplofinder_output.tsv`
and `haplofinder_pairs_dotplot.pdf`, then examine candidate regions with
microsynteny or independent data. For subgenome assignments, labels follow sorted
species names, not the order in which they are given in `--parental_sps`.
Local discordance alone cannot establish gene conversion.

- **Required** · `--input_GF_list` `--input_imap` `--input_sps_tree` `--species_a` `--species_b` `--species_a_gff` `--species_b_gff` `--species_a_lens` `--species_b_lens`
- **Options** · `--visual_chr_a` `--visual_chr_b` `--gd_support` `--pair_support` `--size` `--hyb_sps` `--parental_sps` `--input_fasta` `--min_shared_pairs` `--min_conv_pairs` `--min_conv_run`
- **Microsynteny** · `--micro_region` `--micro_parent_region` `--micro_synteny` `--micro_parent2` `--micro_parent2_gff` `--micro_scale` (`bp` or `gene`) `--micro_parent2_region` `--output_dir`

## Check every run

Keep `run_info.json` with the outputs. It records the command, version,
input checksums and run status. For gene-tree lists, inspect `skipped_trees.tsv`
before choosing denominators. An unmapped gene normally stops a run. Use
`--skip_trees_with_unmapped_genes` only if excluding entire families is appropriate.

**Exit codes** · `0` means the run finished, possibly with skips. `1` indicates a
failure, no usable trees or an unexpected processing error. `2` indicates an input
or option error. See [run behaviour](docs/run_behaviour.rst) for details.

<details>
<summary>Skip categories and recovery</summary>

| Problem | Recorded categories |
|---|---|
| File or syntax | `tree_file_missing`, `tree_file_empty`, `not_newick`, `unnamed_leaf` |
| Identifiers | `duplicate_gene`, `unmapped_gene`, `species_not_in_species_tree` |
| Tree structure | `unrooted_gene_tree`, `polytomy_in_gene_tree`, `unary_node_in_gene_tree`, `no_branch_lengths` |
| Sampling | `not_single_copy`, `single_species`, `no_root_species_gene`, `root_species_not_monophyletic` |
| Processing | `unexpected_error` |

Review the cause before accepting partial results. Give `--skip_trees_with_errors`
only when you intend to accept unexpected per-tree errors with exit code 0.
The option exists for the commands `PhyloTree_CollapseExpand`, `PhyloSupport_Scaler`,
`BranchLength_NumericConverter`, `Phylo_Rooter`, `Tree_Comparator`, `OrthoFilter_LB`,
`OrthoFilter_Mono`, `GD_Detector` and `GD_Loss_Tracker`.

</details>

## Citation

Cite the exact version used in your analysis. The [citation file](CITATION.cff)
contains the software authors and version. If you use a versioned archive,
cite its corresponding DOI and keep the input lists and run records.

[Release notes](CHANGELOG.md) · [Report an issue](https://github.com/YiyongZhao/PhyloTracer/issues) · [Contributing](CONTRIBUTING.md) · [MIT license](LICENSE)
