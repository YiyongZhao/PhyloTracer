# Changelog

## 1.1.0

Output formats change in this release: `gd_result_*.txt` gains the columns
`gd_node` and `single_copy_lineage` (appended after `comment`), `gd_loss.csv`
gains `GD node`, `Lost copy`, `Retained copy path` and `GD loss pattern by copy`,
and GD_Loss_Tracker writes the new file `gd_loss_events.tsv`. Existing columns
keep their names and order except where inserted as noted below. Several
modules give different (corrected) results; see Changed and Fixed.

### Added
- **`Tree_Comparator --metric mulrf`**: distances on gene copies. RF for two single-copy trees, MulRF
  (Chaudhary et al. 2013) for a multi-copy tree against a single-copy tree or the species tree (mode 2), and
  the edge-side multiset distance (a polynomial lower bound of the multi-labelled-tree RF) for two multi-copy
  trees; unrooted by default, `--rooted` for clusters. Mode 2 reports `species_level_rf` and
  `copy_structure_term` (MulRF = RF of the species tree against the gene tree reduced to one leaf per species + a term that depends on the gene tree only; neither is comparable between families with different copy numbers;
  a duplication without conflict gives MulRF > 0). Genes of species absent from the species tree are pruned
  (`pruned_gene_count`). Checked against MulRFScorer (153 cases), ete3 RF, an explicit MulRF construction and
  brute-force MUL-tree RF.
- **GD_Detector `GD_clades` and `GD_clade_ratio`** in `gd_type_<mode>.tsv` (after `GD_ratio`): the
  number and share of mapped gene-tree clades that hold at least one duplication (at most 100 %; the
  measure used to place WGDs, e.g. MAPS). `GD_ratio` keeps its meaning (GD events per clade). Example 10:
  only the two new columns change (S13: GD_ratio 26.89 %, GD_clade_ratio 16.39 %).
- **Phylo_Rooter `--root_mode outgroup_first`**: a tree with a branch that separates exactly the
  genes of the outgroup species is rooted on it; only the other trees are scored. `root_basis.tsv`
  records the basis of every root. The default (`score`) is unchanged. README section "Outgroup-first
  mode" documents why: on the paper's 30-species data the score departed from an available outgroup
  root in 3,635 of 8,829 trees, always at a higher duplication + loss cost.
- **GD_Loss_Tracker copy-resolved outputs**: `gd_loss.csv` gains `Lost copy`,
  `Retained copy path` and `GD loss pattern by copy` (inserted after
  `Species final loss type`; the final `GD loss path` column is unchanged; see
  also `GD node`, inserted after `GD support`, under Changed). New `gd_loss_events.tsv` lists one row
  per loss event with the lost copy (A/B/AB), the retained copy, affected
  species, affected species absent from the family, and the retained copy's
  genes. A/B are the `GD subclade A/B genes` of the same GD and are local to it.
- **`--threads N` for more per-tree commands**: PhyloTree_CollapseExpand, PhyloSupport_Scaler,
  BranchLength_NumericConverter, OrthoFilter_LB, OrthoFilter_Mono, GD_Loss_Tracker and Tree_Visualizer
  (default 1), with the worker helper of Phylo_Rooter / GD_Detector. Every output file is byte-identical for
  any `N` (GD_Loss_Tracker numbers GDs per tree in the workers and continues the numbering in input order;
  a failed tree is listed in `skipped_trees.tsv` as in one process). Figures (Tree_Visualizer,
  OrthoFilter_* `--visual`) draw the same pages; PDF bytes differ between any two runs (creation time).
  Tree_Visualizer starts its workers with "spawn" because Qt cannot be used in a forked copy of a process
  that has drawn already. TreeTopology_Summarizer stays single-process: its cost is the all-against-all
  grouping and the PDF merge, not the per-tree reading. GD_Loss_Tracker warnings now name the GD by its
  gene-tree node (`gd node=N12`) instead of the run-wide GD number.

### Removed
- **Phylo_Rooter six-criterion composite score: `--root_mode composite` / `score` and `--weights`**
  (2026-12-12, 5_revision/41, pre-registered held-out test). On 1,600 new simulated families (SimPhy and an
  independent duplication-loss simulator; two species trees; low/high duplication and ILS; with and without
  branch lengths and outgroup genes) outgroup rooting recovered 0.759 of true roots against 0.619 for the
  composite score with the default weights and 0.701 with weights re-fitted on the benchmark training set
  (cross-validated; oracle weights fitted on the test trees: 0.702); the score was better in no
  pre-registered class. As the fallback for trees without an outgroup-rule candidate (every tree forced through
  it, outgroup not used) the score recovered 0.382 (re-fitted 0.421) against 0.75 for the fewest
  duplications x 2 + losses (the new fallback). Both options now stop with an error that says so; `--root_mode outgroup_first`
  is still accepted (warning) and changes nothing. Removed with it: the TipDev, MinVar and duplication-node
  candidates, the six criteria and their helpers (`calculate_tree_statistics`, `normalize_and_score`,
  `calculate_species_cluster_rf` / `calculate_mulrf_rf_distance`, `numbered_species_tree`, ...) and the
  no-branch-length warning (branch lengths are no longer used). `Phylo_Rooter.py` 1,950 -> 955 lines.
- **Output changes** (trees with a clean outgroup branch or an outgroup-rule root: rooted trees and
  `root_basis.tsv` rows byte-identical to the previous `outgroup_first` default; example 01: all 100 trees):
  `stat_matrix.csv` loses `score` and the six criterion columns (`deep`, `var`, `GD`, `species_overlap`,
  `gd_consistency`, `RF`); `root_method` `composite_fallback` / `composite` / `no_candidate` are replaced by
  `duplication_loss`; `root_basis` `score` is replaced by `duplication_loss`; `score_gap` of a
  `duplication_loss` tree is the second-lowest minus the lowest 2D+L; `root_basis.tsv` now also lists
  skipped trees as `skipped` in every run.

### Changed
- **GD_Visualizer and GD_Loss_Visualizer take `--output_dir`** like every other command (default
  `gd_visualizer/` and `gd_loss_visualizer/`; fixed file names `gd_visualizer.pdf` and
  `gd_loss_visualizer.pdf`; `run_info.json` inside the folder). Before, the figure went to the working
  directory as `<gd_result_basename>.pdf` and `gd_loss_pie_visualizer.PDF`. `--output FILE` still works as a
  deprecated alias (warning; side files `<FILE>.run_info.json` as before); giving both options is an error.
- **Stricter checks of user label and mapping files** (exit code 2, file and line named, before any output):
  a line with more than two columns in `--input_imap`, `--input_GF_list`, `--input_Seq_GF_list` or
  `--input_taxa` is refused (before, extra columns were dropped silently; a line without a tab is split at white
  space, so `gene Homo sapiens` would have mapped the gene to `Homo`; a trailing tab is still accepted).
  Tree_Visualizer `--gene_categories`: empty file, empty category, wrong column count and a gene with two
  different categories are refused (before, short lines were skipped and the last category won);
  `--heatmap_matrix`: no data rows, a row whose number of fields differs from the header (before: short
  rows filled with missing values, long rows a traceback) or a gene with two rows are refused, before anything
  is drawn.
  Ortho_Retriever `--input_gene_length`: wrong column count, non-numeric length (now with the line) and a gene
  with two different lengths are refused. Phylo_Rooter `--outgroup`: an empty file or a line with a tab is
  refused (one species per line; names may contain spaces).
- **Phylo_Rooter composite scoring about 8-10 times faster, same output** (2026-12-12). Species sets of
  gene-tree nodes come from one post-order pass and species-tree lookups are memoized (`annotate_gene_tree`,
  `find_dup_node`, optional `lookup=SpeciesTreeLookup(species_tree)`); outgroup-pair MRCAs by bisection;
  TipDev/MinVar scores, candidate de-duplication, BLV and RF without a tree copy per candidate; a light tree
  copy per candidate root. All outputs are byte-identical to the previous code on 200 simulated trees of
  100-2,000 genes (`composite`, `outgroup_first` and the `composite_fallback` path, `--threads` 1 and 8),
  and the six criteria of 12,160 candidate roots are identical. Per tree (one process): `composite` 500 genes
  55 -> 8 s, 1,000 genes 108 -> 10 s, 2,000 genes 2,459 -> 323 s (median of 3); `composite_fallback`
  2,000 genes 389 -> 33 s. A tree with many outgroup genes still scores every outgroup candidate (number of
  candidates x tree size).
- **Ortho_Retriever is 3-59 times faster, with the same output** (byte-identical on 400 simulated trees of
  100-2000 tips, with and without `--add_outgroup` / `--input_synteny_blocks`, and on example 14). Each gene tree
  is read and rooted once (it was re-read from disk for every ortholog group and every paralog subtree); a group
  is cut from that tree by copying only the nodes ete3's `prune` keeps, with ete3's branch-length additions
  replayed in the same order; the species-overlap duplication scan builds the species sets once from the leaves
  up. 200 trees of 100-2000 tips: 23-31 min -> 42-48 s (with `--add_outgroup`, which also re-read the tree per
  group: 41-53 min -> 48-54 s); 10 trees of 2000 tips: 199 s -> 7.6 s; 10 trees of 500 tips:
  12.6 s -> 3.7 s (including ~2 s start-up). Peak memory unchanged.
- **`SpeciesCluster_Distance` renamed `Tree_Comparator`** (the old name is removed: "invalid choice"; module
  `phylotracer.Tree_Comparator`, example folder `02_Tree_Comparator`). The algorithm is chosen with `--metric`;
  the default `species_rf` gives the same numbers. Output: `--output FILE` is replaced by `--output_dir DIR`
  (default `tree_comparator/`) with the files `tree_comparator_mode1.tsv` / `tree_comparator_mode2.tsv`;
  `skipped_trees.tsv` and `run_info.json` go into that directory. Columns: one core schema for every metric
  (`metric`, `rooted`, leaf/species counts, `shared_species_count` (now also in mode 2), `distance`,
  `maximum_distance`, `normalized_distance`), then metric-specific columns; `species_cluster_distance`,
  `maximum_possible_species_cluster_distance` and `normalized_species_cluster_distance` are now `distance`,
  `maximum_distance`, `normalized_distance`. New `--threads` (byte-identical output). NA rule: every pair gets a
  row; no shared species gives NA; a maximum of 0 now gives a normalized distance of NA (was 0.0); one shared
  species gives distance 0 and maximum 0 (was NA).
- **README: rooting section describes the outgroup-first flow as the default; the six-criterion score is the
  optional `composite` mode** (rooter step 8, 2026-12-12), with the SimPhy benchmark of this version (1,600
  families with known roots): all trees 0.544 (`composite`) -> 0.691 (`outgroup_first` before step 4) -> 0.730
  (this version; OrthoFinder 2.3.8: 0.728); `composite` gives the same roots as before on all 4,436 benchmark
  trees.
- **Hybrid_Tracer: `get_dynamic_basal_set_for_gd` calls `Phylo_Rooter.get_outgroup_layers`** (rooter step 7,
  2026-12-12) instead of keeping its own copy of the walk; same result on every species subset of four test
  species trees. No module calls the function at present.
- **Phylo_Rooter: `stat_matrix.csv` has one row per input tree and records how each root was chosen** (rooter
  step 5, 2026-12-12). New columns `root_method`, `outgroup_type`, `outgroup_species`, `outgroup_layer`,
  `outgroup_conflict`, `score_gap`, `ambiguous` (1 = tied best score) in both modes; they replace the `root_basis`
  column of `stat_matrix.csv` (`root_basis.tsv` is unchanged). Trees that were midpoint-rooted without scoring,
  written without a candidate, or skipped (also by the input check) now have a row; `root_basis.tsv` now also lists
  trees removed by the input check (`skipped`). No ambiguity threshold option: only exact ties are flagged (in the
  SimPhy benchmark no `score_gap` threshold separated wrong from right roots at <= 2 % error). Rooted trees unchanged
  (example 01: 100/100; 2 of its trees are `ambiguous`).
- **Phylo_Rooter: OrthoFinder outgroup rule for trees without a clean outgroup branch** (rooter step 4,
  2026-12-12). Under `outgroup_first` the earlier outgroup candidates (every outgroup gene, every pair MRCA, the full
  MRCA, ranked by the six-criterion score) are replaced by `outgroup_rule_root`: S_IO/S_AD (Emms & Kelly 2019) on
  the candidate branches of OrthoFinder 2.3.8, applied regardless of the input orientation, ties by 2D+L, then leaf
  names; re-implemented from a description, no OrthoFinder (GPL-3) code. `root_basis` = `outgroup_rule`. SimPhy
  benchmark (known roots): trees with an outgroup duplication older than the outgroup split 0.37 -> 0.72 correct.
  Same root and tie count as the benchmark prototype on all 887 benchmark trees without a clean branch. Example 01:
  the 7 trees without a clean outgroup branch get a new root, with lower (6) or equal (1) 2D+L cost. `composite`
  keeps the earlier candidates.
- **Phylo_Rooter: outgroup layers, `--outgroup FILE` and a second-layer check** (rooter step 3, 2026-12-12).
  `get_outgroup_layers` returns the outgroup layers of a family, outermost first; `get_dynamic_basal_set` is its
  first layer (identical to before on every species subset of four test species trees). `--outgroup FILE` roots
  families that contain the listed species on them; other families fall back to their first layer. `root_basis.tsv`
  gains `outgroup_layer`, `outgroup_source` and `outgroup_conflict` (1 when the second layer does not split off from
  the remaining genes). Rooted trees are unchanged (example 01: 100/100 identical; 61 of its trees have
  `outgroup_conflict` = 1, mostly a duplicate copy without the single second-layer species). The example no longer
  ships `run_info.json` and `skipped_trees.tsv`, which the previous commit added by mistake.
- **Phylo_Rooter: `--root_mode {outgroup_first, composite}`; trees without a clean outgroup branch are rooted
  without duplication-node and statistical candidates** (rooter step 2, 2026-12-12). `composite` is the six-criterion score over outgroup,
  duplication-node and statistical candidates (the earlier behaviour); `score` is still accepted as its former name,
  with a warning. Under `outgroup_first` (default) a tree with no branch separating exactly the outgroup genes is now
  rooted on an outgroup candidate (step 4 replaced the candidate enumeration by the outgroup rule); duplication-node
  and statistical candidates are used only when a tree has no outgroup candidate.
- **Phylo_Rooter: TipDev instead of MAD** (rooter step 1, 2026-12-12). The statistical candidate
  ranked by the mean absolute deviation of root-to-tip distances from their median was labelled
  MAD, but it is not the minimal ancestor deviation rooting of Tria et al. 2017; helper and label
  are renamed (`_tip_distance_meandev`, `TipDev`). `root_main` no longer computes a species-tree
  basal set that was only logged. Rooted trees are unchanged.
- **HaploFinder conversion-zone scan corrected; `Gene_conversion_zone` and `Gene_conversion_signal_run` in
  `haplofinder_output.tsv` change.** Zones are reported as candidate conversion-like zones, not independently
  validated. (1) Runs are scanned inside chains collinear on both genomes (consecutive pairs at most 50 genes apart
  on each), not along species_a order only, where one zone could join species_b genes 81 Mb apart. (2) Run length is
  counted in genes, min(distinct species_a genes, distinct species_b genes), not in pairs, so one gene with three
  partners is no longer a run of three; `Gene_conversion_signal_run` now holds this gene count. (3) The minimum run
  is the new option `--min_conv_run` (default 5 genes; previously a fixed 3 pairs). (4) A run at a chromosome end
  needs background on the inner side only. (5) The logged zone numbers now match the table, and the logged total
  pair count is no longer doubled. Peanut, against tracts from A/B diagnostic SNPs: 62 zones with zone precision
  0.34 before, 13 zones with precision 1.00 (13/13) after; tracts of at least 10 genes found 6/10 before and after.
  The default of 5 genes, the 50-gene gap and the chromosome-end rule were chosen on this same peanut data.
  Example 17 has no zone before or after; only the header comment of `Gene_conversion_signal_run` changes.
- **`MulRF_Distance` removed** (command, module `phylotracer.MulRF_Distance` and the old column names). It was a
  deprecated alias of `SpeciesCluster_Distance`: the value is a rooted species-cluster distance, not the MulRF
  distance. Use `PhyloTracer SpeciesCluster_Distance`; the numbers are the same, the columns are
  `species_cluster_distance`, `maximum_possible_species_cluster_distance`, `normalized_species_cluster_distance`.
- **OrthoFilter_Mono `--method purity` now logs a warning** that it is the earlier, clade-size-dependent rule
  and that `--method nested` (default) is recommended.
- **HaploFinder: `--cluster_file`, `--n_permutations` and `--p_threshold` removed.** They were hidden from
  `--help` and had no effect on any result (accepted with a deprecation warning); a command line that still
  uses them now stops with "unrecognized arguments". The unused p-value helpers `_binomial_p_value` and
  `_permutation_p_value` were removed with them.
- **Phylo_Rooter roots on the outgroup branch by default** (`--root_mode outgroup_first`; was `score`). In simulation
  the score lost 12-14 % of identifiable roots when the outgroup species was absent from a family; `outgroup_first`
  recovered 0.999-1.000 in every tested case (5_revision/15_module_truth_smoke). `--root_mode score` gives the old result.
  Results of Phylo_Rooter change.
- **GD_Loss_Tracker classifies species absent from the whole family by default** (`--include_unobserved_species`
  now on; `--no-include_unobserved_species` gives the old NA). With the option off, 27.5 % of true losses in cleanly
  resolved simulated families were not reported. `gd_loss.csv` gains the column `Species in family` (yes/no, after
  `GD loss pattern by copy`) so that losses inferred from absence can be filtered. Results of GD_Loss_Tracker change.
- **GD_Loss_Tracker `--parsimony_min_support_ratio` removed** (design choice 2026-12-12). The
  parsimony clade cover selects only clades whose species are all affected, so the affected
  fraction was always 1 and the option changed nothing; passing it is now an error (exit 2).
  `--parsimony_min_support_species` (default 2, rejected clades skipped) is kept: on simulated
  one-WGD families a gate of 3 lowered event-level recall from 0.93 to 0.58, and re-expanding
  rejected clades lowered precision from 0.98 to 0.47. Outputs are unchanged.
- **Phylo_Rooter on trees without branch lengths** (design choice 2026-12-12). For such a tree BLV
  is left out of the score (the other weights are renormalized, whatever `--weights` gives BLV)
  and no MAD/MinVar candidate roots are added, because with ete3's unit lengths they measure node
  counts. Simulated S4 cladograms (1,800 per case, true and IQ-TREE topologies): recovery of the
  true root 0.64 -> 0.99 with the outgroup gene present (with lengths 0.99), 0.68 -> 0.80 without
  it, 0.72 -> 0.80 with the outgroup species also absent from the species tree. Trees with
  branch lengths are rooted as before; example outputs are unchanged.
- **Hybrid_Tracer significance filter: Benjamini-Hochberg over the whole run** (design choice
  2026-12-12). `hyde_filtered_out.txt` keeps the tests rejected at FDR 0.05 over all tests of the run
  (every GD node, `--split_groups` batch and outgroup species), with the same |Z| and gamma checks;
  before, P < 0.05 / triples of the same HyDe run, so the filter depended on `--split_groups`. On
  the raw outputs of the 70-replicate simulation test: calls in 17/50 replicates without and
  17/20 with an allopolyploid origin (per-run Bonferroni 22/50 and 17/20). `hyde_summary.txt`
  gains a `hyde_filter` row naming the filter. Example 15: the filtered table is unchanged.
- **OrthoFilter_Mono decides per gene by default** (`--method nested`). The purity rule examined a lineage
  only at purity >= 0.9 and stopped at `--purity_cutoff` 0.95, so one misplaced gene was removed only when
  its host lineage had 9-18 genes (injection test: 0 of 4,500 in small simulated lineages, 53 % on the example).
  Now a gene whose sister and aunt subtrees both belong to one other lineage is removed when the nesting split
  has support >= `--support_cutoff` (default 70) and the species tree does not place its lineage inside the
  host (97-99 % found, whatever the host size). Nested clades are reported (`removed_flag` 0) and removed only
  with `--remove_clusters`. `delete_gene/*.tsv` has new columns for this rule. The old rule is
  `--method purity` and gives the same output as before. Results of OrthoFilter_Mono change.
- **Python 3.12 only** (was 3.9–3.12). 3.13 and later cannot import ete3 (the `cgi` module was removed);
  3.9 and 3.10 have reached end of life. One supported version keeps testing and support simple; the
  conda environment and Docker image provide it.
- **PyQt5 is optional** (`pip install "PhyloTracer[viz]"`). The commands that draw trees
  (Tree_Visualizer, GD_Visualizer, GD_Loss_Visualizer, Hybrid_Visualizer, OrthoFilter_LB/Mono `--visual`)
  now stop at once with installation advice when PyQt5 is missing. Before, a pip installation (which never
  installed PyQt5) failed with `TypeError: 'NoneType' object is not callable`, and OrthoFilter_LB `--visual`
  skipped every tree as an unexpected error.
- **Docker image**: base image pinned to `continuumio/miniconda3:26.7.1-1`; packages pinned in the new
  `environment.lock.yml` (the versions the tests ran with); `libgl1-mesa-glx`, which current Debian no
  longer has, replaced by `libgl1`.
- **install_packages.sh**: one copy (the stale copy inside the package, which installed `pypdf4` and no
  HyDe, was removed); it now checks for Python 3.12 and installs this checkout with `.[viz]`.
- **Output options documented**: `--output FILE` for the three commands that write one file,
  `--output_dir DIR` for all others (README, "Input checks ..."). A test now checks that every option
  used in README, docs and example scripts exists.
- **example_data/run_command.ipynb / .html removed**: the notebook used seven options that no longer
  exist and pre-1.0 paths; `example_data/run_all_examples.sh` is the maintained example runner.
- **Running a module directly** (`python -m phylotracer.<Module>` or `python phylotracer/<Module>.py`) is now
  the same as `PhyloTracer <Module>`: the 14 modules' own argument parsers are gone, so a direct run gets the
  input checks, `skipped_trees.tsv`, `run_info.json` and exit codes, and takes the documented options.
- **No silent drops**: Hybrid_Tracer logs duplication nodes it cannot type (left out of the HyDe gene
  sets), GD_Loss_Visualizer logs GD events whose node is not in the species tree, and
  SpeciesCluster_Distance mode 1 logs the number of failed tree pairs (their rows hold NA).
- **HaploFinder example**: the species tree used `ARH`/`ARD`/`ARI` while the map and `--species_a/b`
  use `arh`/`ard`/`ari`; the tree now uses the same case (output unchanged, input warning gone).
- **SpeciesCluster_Distance columns** `*_bipartition_count` are now `*_species_cluster_count`
  (they count rooted species clusters, not bipartitions); the deprecated `MulRF_Distance` keeps the
  old names. Example folder `02_MulRF_Distance` renamed to `02_SpeciesCluster_Distance`.
- **README**: limitation notes for Phylo_Rooter, HaploFinder (accuracy against SNP truth in peanut),
  GD_Detector placement, the filters and Ortho_Retriever; CONTRIBUTING.md and CODE_OF_CONDUCT.md added.
- **Species-cluster distance** (`MulRF_Distance`, Phylo_Rooter's RF criterion):
  clusters formed by copies of one species (e.g. `(A_1,A_2)`) are no longer counted
  as conflict. Previously a multi-copy tree in full agreement with the species tree
  had a non-zero distance, and removing redundant copies lowered the distance
  regardless of topology. Single-copy results are unchanged. Help and docs now
  describe the metric as a normalized species-cluster (Robinson-Foulds type)
  distance; it is not the MulRF supertree distance of Chaudhary et al. (2013).
- **GD types** (`GD_Detector`): the classes stay AABB / AXBB / AABX / Complex,
  as in Tree2GD. A and B are the two children of the mapped species-tree node in
  the order they are written in the species-tree Newick, so AXBB and AABX swap
  when the species tree is written the other way round (this was always the
  case and matches Tree2GD). The new column `single_copy_lineage` names the
  species-tree lineage that kept only one copy and does not depend on that
  order; `gd_node` gives the gene-tree node of each GD. Legacy labels
  ABAB/ABB/AAB are still read.
- **GD_Loss_Tracker** accepts the GD detection thresholds of GD_Detector
  (`--gd_support`, `--subclade_support`, `--dup_species_proportion`,
  `--dup_species_num`, `--deepvar`; the defaults equal GD_Detector's) and writes `GD node`
  to `gd_loss.csv` and `gd_loss_events.tsv`. With the same thresholds both
  modules report identical events (25,341-tree 22-species dataset: 5,692 = 5,692).

### Fixed
- **External review, release candidate (5_revision/52_external_review_fixes).**
  OrthoFilter_Mono: lineage labels are kept in a table instead of the leaf names, so a label with `_`
  (`Clade_X`) is no longer cut to `Clade` and a gene missing from `--input_taxa` is no longer read as a
  lineage of its own (it is never removed and keeps its name); a run whose trees have no support values
  warns that `--support_cutoff` cannot be applied to them. In a tree with support values, an internal node
  without a label has an unknown support that fails every cutoff (it was ete3's 1.0 = 100 % on a 0-1 scale;
  the root edge uses the labelled side), and PhyloSupport_Scaler no longer writes 100 for it.
  Ortho_Retriever: a gene without a length stops the run (it counted as 0); exact ties no longer depend on
  the child order of the Newick file. Tree_Comparator `species_rf` (and `mulrf --rooted`) skips gene trees
  with an unrooted root (`unrooted_gene_tree`); example 02 now uses the rooted trees of example 01. The
  gene-to-species map is read by one parser (fields stripped, byte-order mark removed) in the checks and in
  every command. Species of the species tree without any gene in `--input_imap` are named in a warning.
  Example 14: `gene2length.imap` lists all 11,513 genes (the 1,246 missing Arachis genes added with their CDS length).
- **Phylo_Rooter counted only duplications at the species-tree root** (2026-12-12). GD detection
  stores the mapped species-tree node by name and looks it up by name; Phylo_Rooter passed the species
  tree as read, so every internal node was named "" and every lookup returned the root. A duplication
  mapped two or more levels below the root failed the depth test and was not counted (200-tip simulated
  trees: 1-10 GDs instead of 19-29). Phylo_Rooter now names the internal nodes of a copy of the species
  tree S0, S1, ... as GD_Detector does (`num_sptree`); names given in the species tree are not changed
  (they appear in no Phylo_Rooter output). Affected: the GD, SO and GD_consistency criteria and the GD
  candidate roots, i.e. the root in `--root_mode composite` and on the `composite_fallback` path, and the
  `GD`, `species_overlap` and `gd_consistency` columns of `stat_matrix.csv` in every mode. Roots chosen
  on the outgroup branch or by the outgroup rule do not change (example 01: 100 rooted trees identical;
  `stat_matrix.csv` GD total 12 -> 242). SimPhy benchmark (4,436 trees, correct root): default
  `outgroup_first` unchanged on every tree; `composite` 0.544 -> 0.528 (L input), 0.693 -> 0.662 (K),
  0.557 -> 0.580 (LO1); scoring with no outgroup (`composite_fallback`) 0.316 -> 0.298 (L), 0.216 ->
  0.181 (K), 0.295 -> 0.312 (LO1). GD_Detector, GD_Loss_Tracker, Hybrid_Tracer and Tree_Visualizer number
  the species tree before GD detection; HaploFinder does not use the mapped node; they are unchanged.
- **TreeTopology_Summarizer lists multi-copy and one-species trees in `skipped_trees.tsv`** (smoke test
  2026-12-12). A multi-copy tree gave only a log warning and a tree with one species was dropped without
  any message, so `skipped_trees.tsv` did not account for all trees left out of the counts. They are now
  listed with the new expected categories `not_single_copy` and `single_species` (with a reason and the
  usual warning). The summaries themselves do not change.
- **BranchLength_NumericConverter: README corrected; warning for lengths written as 0** (smoke test
  2026-12-12). The README said the converter preserved the input notation (decimal or scientific); it
  always writes fixed-point decimals with `--decimal_place` digits, and scientific notation is
  converted. The README now says so. The numbers are unchanged, but a non-zero length that becomes 0 at
  the chosen precision (`1e-05` with 4 decimals -> `0.0000`) now gives a warning naming the tree and
  the number of such branches.
- **Format tools no longer invent support values** (smoke test 2026-12-12). For a tree without any
  support value, ete3 holds its default support 1.0 on every internal node; `PhyloSupport_Scaler` wrote
  it as `100`, and `BranchLength_NumericConverter` and `PhyloTree_CollapseExpand` as `1`. The absence of
  supports is now decided from the input Newick text (no numeric internal label, including fields of
  `SH/UFBoot` labels; new helpers `source_has_no_supports` and `newick_format_for_source`), and such
  trees are written without supports, with a warning from the Scaler and CollapseExpand. Trees that
  have supports are written exactly as before.
- **Support equal to a cutoff now passes it** (smoke test 2026-12-12, `5_revision/24_untested_modules_smoke`).
  A 0-1 support was converted to percent by a floating-point multiplication (0.29 * 100 =
  28.999999999999996), so it was read as below the equal integer cutoff: `PhyloTree_CollapseExpand
  --support_value 29` collapsed nodes with support 0.29 (5 of 200 random trees at 29, 6 of 200 at 57), and
  the same comparison is used by `GD_Detector --gd_support/--subclade_support`, GD_Loss_Tracker,
  Phylo_Rooter, OrthoFilter_Mono, HaploFinder and Tree_Visualizer. `get_node_support_percent` and
  `normalize_support_threshold` now round both sides to 9 decimals. Only 0-1 supports exactly equal to
  a cutoff change; the bundled examples do not change.
- OrthoFilter_Mono refuses a `--input_taxa` file with empty lineage labels and lists them. Before, all such
  genes became one pseudo-lineage ("nan"): on the OneKP data 82 species without an order label formed one
  "lineage" that held 55 % of the tips removed in the published Fig. 3e run.
- GD_Loss_Tracker: `Affected species absent from family` in `gd_loss_events.tsv` was always empty when
  `--include_unobserved_species` was set (it matched only the label used when the option is off).
- **Mapping files are read as text** (single-agent audit, 2026-12-11). `read_and_return_dict`
  let pandas guess types, so numeric IDs broke matching: gene IDs such as `001` became `1.0`,
  species given as taxon IDs (`3702`) became integers, family IDs lost leading zeros (`007` ->
  `7`) and `NA` became missing. With numeric species or gene IDs every tree was skipped as an
  unexpected error (`Node not found`, exit 1). Ortho_Retriever converts gene lengths to numbers
  itself and stops with an input error on a non-numeric length.
- **Trees without branch lengths stay without branch lengths** (single-agent audit). ete3 gives
  missing lengths the value 1, so PhyloTree_CollapseExpand, PhyloSupport_Scaler,
  BranchLength_NumericConverter, Phylo_Rooter and OrthoFilter_LB wrote `:1` on every branch of a
  cladogram. Inputs with lengths, including zero lengths, are written as before.
- **GD_Loss_Tracker parsimony gates are checked** (single-agent audit).
  `--parsimony_min_support_ratio` (since removed, see above) had to lie in [0, 1] and
  `--parsimony_min_support_species` must be at least 1; before, a ratio of 1.5 silently removed every loss assigned to an internal clade.
- **GD_Loss_Visualizer warns when it cannot show terminal losses** (single-agent audit). Without
  `gd_loss_node_summary.tsv` next to `gd_loss.csv`, parsimony counts come from `GD loss pattern`,
  which lists internal nodes only; losses on terminal branches were dropped without notice.
- **Docs** (single-agent audit): `--dup_species_proportion` is the number of shared species
  divided by the number of species under the mapped species-tree node (not the union of the two
  children); Tree_Visualizer's default is 0, not 0.2; an invalid `--gd_node` pair stops
  GD_Loss_Tracker with exit 2 (it is not skipped).
- **Readers**: after the format-1 fallback, plain numeric labels are read as
  supports and `x/y` labels use the first available value (also `/95`).
  GD_Loss_Tracker, OrthoFilter_LB, OrthoFilter_Mono and MulRF_Distance now read
  gene trees with the same readers as the other modules (they aborted on
  `88.5/95` or named internal nodes).
- **Hybrid_Visualizer** node mode placed pooled cells by sorted parent names but
  masked the upper triangle in species-tree order, so cells could be hidden and an
  empty figure written; cells are now placed in the drawn triangle with gamma as
  the share of the row parent, and a placeholder is written when no pair remains
  after masking.
- **Phylo_Rooter** selection tolerates NaN scores.
- **HaploFinder**: only duplication nodes with the smallest leaf count in each
  tree were used, so larger independent duplications gave no paralogous pairs
  (example data: 388 -> 490 pairs, all previous pairs kept); nested duplications
  still use the innermost node. The chromosome projection is now decided by
  speciation (red) anchors, so a clean allotetraploid is no longer judged
  ambiguous; all anchors still count for support. Zone scanning takes its expected
  background from the inferred projection instead of chromosome numbers (false
  zones when the B parent was species_a), and the exchange-direction column
  compares the raw pair colour with that expectation (it was computed from the
  chromosome-uniform re-coloured pair and could not mark local departures). The
  log line "Subgenome assigned" no longer counts unresolved genes.
- **Ortho_Retriever**: a family with an internal polytomy is skipped with a
  warning instead of aborting the whole run; genes missing from `--input_imap`
  are reported; single-species groups are no longer written as single-copy trees.
- **OrthoFilter_LB** logged genes as deleted even when pruning was skipped.
- **Hybrid_Tracer** lost all events of gene families whose IDs contain `-`.
- **GD_Loss_Visualizer** fallback (without `gd_loss_node_summary.tsv`) counted
  `2_0` losses as `1_0`.
- **CLI**: GD_Detector thresholds and OrthoFilter_LB cutoffs are optional with their
  documented defaults (they were required); species trees with internal labels
  (e.g. `numed_sptree.nwk`) are accepted by all modules and by MulRF_Distance
  mode 2; `example_data/run_all_examples.sh` no longer passes the non-existent
  `--mode` flag to HaploFinder (that step failed).
- **Docs**: `--input_taxa` is keyed by gene ID; `--dup_species_proportion` default
  is 0 and its denominator is the species of the mapped node; HaploFinder GFF and
  lens inputs are WGDI-style tables; removed the non-existent
  `--weight-strategy`, `--min_gd_count` and `--min_asymmetric_ratio` options.
- **OrthoFilter_Mono** ranked non-target candidates by a product of min-max
  normalised factors that was 0 for every candidate at the minimum of either
  factor, so among those the removed tip depended on child order (example data:
  4/100 trees changed when children were reversed, now 0/100). The factors are now
  scaled to (0, 1] and ties are broken by leaf name; the delete log reports
  `removal_rank`. A strictly lexicographic ranking (as worded in the manuscript)
  was tested and rejected: filtered trees agreed less with the species tree
  (worse in 32 vs better in 19 of 100 example trees); the scaled product keeps the
  original quality (mean species-cluster distance 0.4041 vs 0.4044). The pass-1
  rule keeping one tip of each non-target clade is now applied cumulatively.
- **Hybrid_Tracer** wrote matrix rows in order of first appearance in a batch, so
  HyDe tested the same parent pair as (P1,H,P2) in one batch and (P2,H,P1) in
  another (gamma vs 1 - gamma). Rows are now in species-tree order. A missing gene
  was padded with gaps as long as the longest sequence of the batch, shifting the
  species' later genes; it is now padded to its own alignment length.
- **Hybrid_Visualizer**: both orientations of a parent pair are pooled (gamma
  flipped to the sorted-first parent) instead of one hiding the other; records
  with HyDe's sentinel Z (99999.9) or a missing P value are skipped; node mode no
  longer crashes on pandas 3 and pools raw records per cell instead of averaging
  per-hybrid tables with untested cells as 0. Reading `hyde_out.txt` (unfiltered)
  logs a warning; the README example now uses `hyde_filtered_out.txt`.
- **Branch-length precision in written trees** (Phylo_Rooter, PhyloSupport_Scaler,
  PhyloTree_CollapseExpand, OrthoFilter_LB, OrthoFilter_Mono, Ortho_Retriever):
  output copied the input's notation, so one token such as `1e-06` switched the
  whole tree to `%.0e` (0.345678 -> 3e-01), and midpoint rooting rounded through
  `copy("newick")` to 6 significant digits. Lengths are now written with 15
  significant digits; modules that do not change lengths reproduce the input
  exactly (example data: previously off by up to 5e-4).
- **Internal labels with several values** (e.g. IQ-TREE `88.5/95`) or names were
  read as node names and every support became ete3's default 1.0. Multi-value
  labels now give the first value as support, named nodes are kept as names, and
  both cases are logged as warnings.
- **Ortho_Retriever** pruned subtrees without preserving branch length, shortening
  85 % of within-subtree tip distances on the example data; lengths of collapsed
  paths are now summed. Subtree membership and topology are unchanged.
- **PhyloTree_CollapseExpand** added a collapsed branch to its parent, lengthening
  sister lineages; it is now added to each child so root-to-tip distances are kept.
  Supports are compared on each tree's own scale and `--support_value` accepts
  fractions (0.5); previously 0-1 supports collapsed every node at the default 50
  and fractional cutoffs were rejected. A support label on the trivial split next
  to a leaf child of the root no longer collapses the root.
- **Phylo_Rooter scored candidates with stale reconciliation labels**: every
  candidate root is a copy of the starting tree and kept its `is_gd`/`map`
  labels, so duplication count, species overlap and duplication consistency
  (half of the default weight) were not computed for the candidate being
  scored. Each candidate is now reconciled before scoring; duplication
  detection inside Phylo_Rooter also uses the per-tree support scale.
- **Phylo_Rooter depended on how the input was rooted**: an input already
  rooted on some edge was used as the starting tree, and candidate sets and
  tie-breaks followed that root. Inputs are now unrooted (keeping the root-edge
  length) and midpoint-rooted first. Exact score ties, previously decided by
  floating-point noise (22 of 602 eight-species single-copy trees), now follow
  the documented candidate order (outgroup, duplication node, MAD, MinVar) and
  then leaf names. Same tree rooted vs unrooted: roots differed in 92/602 real
  single-copy trees, now 0. When both root sides have the same number of tips,
  the depth criterion now uses the larger of their depths (it used whichever
  side was written second). Agreement of the chosen root with the species tree
  on those trees: 229/602 -> 343/602; known-root simulations are equal or
  better in all scenarios. Results change for 12 of 68 OrthoBench trees.
- **Strict GD typing** compared depths only and never checked which species each
  copy contains: a copy that had lost a whole child lineage was typed AABB, and
  the type changed when gene-tree children were swapped. Strict mode now starts
  from the relaxed coverage and marks a covered lineage as missing only when the
  covered species lie more than `--deepvar` nodes below the lineage. Without
  gene loss strict equals relaxed; strict never reports more coverage than
  relaxed. 22-species dataset (5,692 GDs): strict AABB / AXBB / AABX / Complex
  changed from 4,744 / 343 / 447 / 158 to 3,236 / 946 / 1,475 / 35 (relaxed:
  3,469 / 941 / 1,282 / 0, unchanged).

- **GD support scale** (`GD_Detector`, `GD_Loss_Tracker`, `Tree_Visualizer --visual_gd`):
  support values are no longer converted to percent one value at a time. The
  scale (0-100 or 0-1) is decided once per gene tree, so a real 1 % bootstrap is
  no longer read as 100 %. The support of a GD at the root is now the rooted
  edge's support instead of ete3's default root value 1.0, and is reported in the
  `gd_support` / `GD support` columns. Cut-offs strictly between 0 and 1 are read
  as fractions; a cut-off of 1 now means 1 %. On the bundled 30-species example
  the detected GD set is unchanged; three root GDs now report 83, 98 and 100
  instead of 1.0. Phylo_Rooter, `HaploFinder` (duplication and speciation
  pair nodes), `Hybrid_Tracer` and `calculate_gd_num` use the same rule;
  `find_dup_node` defaults to it (`support_scale_mode="auto"`; `"legacy"`
  reproduces version 1.0 for comparisons). Both children of a bifurcating
  root define the root edge and both get its support (the larger of their two
  labels), so a root labelled on one side only no longer fails a child-clade
  cut-off. HaploFinder never accepts nodes that ete3 inserts when resolving
  polytomies (e.g. at the root of an unrooted input) as duplication or
  speciation nodes.
  The root's support is the larger of its two children's values, because rooting
  tools often label only one side of the root edge. An internal node without a
  label in a tree on the 0-100 scale holds ete3's default 1.0 and is now read as
  1 % (previously 100 %); IQ-TREE leaves such labels off near-zero-length
  branches. Trees without any support labels are still treated as fully
  supported. `--gd_support` and `--subclade_support` accept fractions on the
  command line (GD_Detector, GD_Loss_Tracker, Tree_Visualizer).
- **GD_Loss_Tracker parsimony mode**: clade covers are now built per transition
  type *and* per lost GD copy (A, B, or both). Previously two species that lost
  different copies could be merged into one ancestral loss at a node that still
  carried both copies. Output columns and accumulate mode are unchanged. On the
  bundled 30-species example 4 of 243 GD events change: four ancestral `2_1`
  assignments move to the nodes where each copy was actually lost (`P2_1` total
  295 -> 299); `P2_0`, `P1_0` and all accumulate counts are unchanged.
- **HaploFinder writes every speciation ortholog pair** (audit round 2). Red pairs were
  de-duplicated by the species_b gene alone, so of several species_a paralogs only the first in
  tree order kept its ortholog, and swapping `--species_a`/`--species_b` changed the output.
  Bundled example 17: 490 -> 501 pairs (11 red ortholog pairs added, other rows unchanged).
- **OrthoFilter_Mono `--method purity`: `--max_remove_fraction` caps the whole tree** (audit
  round 2). The cap was recomputed in every pruning round and for every target clade and lineage,
  so a tree could lose more tips than the fraction allows (33 tips, fraction 0.05: 2 removed, cap 1).
  At most max(int(fraction x tips), 1) tips are now removed per tree over all rounds; the
  per-lineage cap is kept. Purity pruning can only remove fewer tips than before; where the cap
  binds it no longer equals the 1.0 code. The default `--method nested` and example 07 are unchanged.
- **GD_Detector `gd_type_<mode>.tsv` columns documented** (audit round 2). `GD_ratio` is GD / NUM,
  GD events per mapped gene-tree clade (nested clades with the same mapping count once), not the
  share of clades with a duplication; it exceeds 100 % when duplications are nested at one node.
  The values are unchanged.
- **Hybrid_Tracer `--outgroup_species` requires `--mrca_node`** (audit round 2). Without
  `--mrca_node` the option was ignored (logged at INFO only); it now stops with exit 2. The option
  is now documented.
- **Hybrid_Tracer significance filter documented** (audit round 2). `hyde_filtered_out.txt` uses
  P < 0.05 / m with m the triples of the same HyDe run (one GD node, `--split_groups` batch and
  outgroup species), so the Bonferroni correction is per run and depends on `--split_groups`; the
  filter itself is unchanged.
- **OrthoFilter_LB skips trees without branch lengths** (audit round 2). ete3 reads missing
  lengths as 1, so RRBR and SRBR measured node depth and could remove the deepest tips of a
  cladogram. Such trees are now listed in `skipped_trees.tsv` with the new expected category
  `no_branch_lengths`; trees with lengths are filtered as before.
- **Phylo_Rooter warns about cladograms and polytomies** (audit round 2). For trees without
  branch lengths BLV and the MAD/MinVar candidates used node counts (now left out, see above); polytomies are resolved
  arbitrarily for scoring and in the written trees (inserted splits: support 0, length 0). The run
  now logs how many trees are affected, and README/docs describe both cases. Rooting is unchanged.
- **PhyloTree_CollapseExpand `--revert` documented as it behaves** (audit round 2). It resolves
  each polytomy after collapsing into an arbitrary binary order (inserted branches: length 0,
  support 0) and does not restore the input tree; help, README and docs said "revert"/"back to
  binary form". Behaviour unchanged.
- **GD_Loss_Visualizer reads `gd_loss_events.tsv` when the node summary is missing** (audit
  round 2). Counts are rebuilt from the events table of the same Tracker run (parsimony: one loss
  per tree, GD, node and type; accumulate: affected species), terminal branches included; on the
  bundled example they equal `gd_loss_node_summary.tsv` in both modes. The `GD loss pattern`
  fallback (internal nodes only, with a warning) is used only when both files are missing.
- **PhyloSupport_Scaler infers the input scale like every other command** (audit round 2). It used
  the maximum support over all nodes, root included, so a 0-1 tree whose root carries a label
  above 1 was taken as 0-100 and not scaled; it now uses `infer_support_scale` (non-root internal
  nodes only). Other trees are scaled as before.
- **Warning for internal nodes with non-numeric names corrected** (audit round 2). It said their
  supports are "treated as missing"; they keep ete3's default 1.0 and count as fully supported,
  so support cutoffs keep them. Wording only.
- **Species named `S<number>` are refused by the reconciling commands** (audit round 2). These
  commands name the species tree's internal nodes `S0`, `S1`, ... and look them up by name: with
  species `S1`-`S4`, GD_Detector skipped the tree ('Node not found') and GD_Loss_Tracker reported
  one of two GD events. Phylo_Rooter, OrthoFilter_Mono, GD_Detector, GD_Loss_Tracker,
  Hybrid_Tracer, HaploFinder and Tree_Visualizer now stop with exit 2 and name the species.
- **Hand-checked tests for HaploFinder conversion zones** (audit round 2). Eight colour
  sequences pin the scanner rule (island of at least three pairs flanked on both sides; a shared
  flank counts for both islands). Test only.
- **HaploFinder binomial tail no longer underflows to 0** (audit round 2). `_binomial_p_value`
  returned 0 for P(X >= k) when k lies far below n * p (true value ~1); it now sums the tail in
  log space. The helper is not called by the current zone scanner, so no output changes.

### Notes
- README "Limits and conventions": truth-based numbers from the smoke tests of 2026-12-12
  (`5_revision/24_untested_modules_smoke`) for OrthoFilter_LB (injection recall and clean-tip removals),
  GD_Detector placement by level of incomplete lineage sorting (46-82 % on the true branch), the
  Ortho_Retriever synteny filter (whole groups only; the default 0.2 barely changes precision) and the
  support labels written by the format tools (6 significant digits; first value of `SH-aLRT/UFBoot`).
- Bundled outputs under `example_data/*/` were regenerated with this version
  (they were already out of date in 1.0: the 1.0 code did not reproduce 65 of
  them). `hyde_gene_matrices_unified.csv` (3 MB) is not bundled. Files written
  only by older versions (HaploFinder `color_label.txt`, `gd_pairs_dotplot.*`,
  `gene_conversion*.txt`; GD_Loss_Visualizer `gd_loss_pie_visualizer.png`) were
  removed.
- Hybrid_Visualizer does not recompute Hybrid_Tracer's significance filter
  (Benjamini-Hochberg over the run) from `hyde_out.txt`; drawing that file still shows non-significant
  records (a warning is logged). Use `hyde_filtered_out.txt`.
- HaploFinder: with no speciation (red) pairs the projection is never confident
  (previously duplication pairs alone could make it confident).
- Hybrid_Tracer: a matrix column with no sequence at all is no longer written
  as an all-gap block.
- Ortho_Retriever skips only families that fail because of a polytomy; other
  errors are raised.
