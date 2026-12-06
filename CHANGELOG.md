# Changelog

## Unreleased

### Added
- **GD_Loss_Tracker copy-resolved outputs**: `gd_loss.csv` gains `Lost copy`,
  `Retained copy path` and `GD loss pattern by copy` (inserted after
  `Species final loss type`; all existing columns, their order, and the final
  `GD loss path` column are unchanged). New `gd_loss_events.tsv` lists one row
  per loss event with the lost copy (A/B/AB), the retained copy, affected
  species, affected species absent from the family, and the retained copy's
  genes. A/B are the `GD subclade A/B genes` of the same GD and are local to it.

### Changed
- **Species-cluster distance** (`MulRF_Distance`, Phylo_Rooter's RF criterion):
  clusters formed by copies of one species (e.g. `(A_1,A_2)`) are no longer counted
  as conflict. Previously a multi-copy tree in full agreement with the species tree
  had a non-zero distance, and removing redundant copies lowered the distance
  regardless of topology. Single-copy results are unchanged. Help and docs now
  describe the metric as a normalized species-cluster (Robinson-Foulds type)
  distance; it is not the MulRF supertree distance of Chaudhary et al. (2013).
- **GD types** (`GD_Detector`, `GD_Visualizer`, `Hybrid_Tracer`): `AXBB` and
  `AABX` are reported together as `Asymmetric`. The two classes differed only by
  which child of the mapped species-tree node was written first in the Newick
  file (reversing the species tree swapped their counts exactly). The child
  lineage that kept a single copy is now written in the new column
  `single_copy_lineage`, and the gene-tree node of each GD in `gd_node`; both are
  appended after `comment`. `gd_type_*.tsv` has the columns AABB, Asymmetric,
  Complex. Older result files with AXBB/AABX/ABB/AAB/ABAB labels are still read.
- **GD_Loss_Tracker** accepts the GD detection thresholds of GD_Detector
  (`--gd_support`, `--subclade_support`, `--dup_species_proportion`,
  `--dup_species_num`, `--deepvar`; defaults unchanged) and writes `GD node`
  to `gd_loss.csv` and `gd_loss_events.tsv`. With the same thresholds both
  modules report identical events (25,341-tree 22-species dataset: 5,692 = 5,692).

### Fixed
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
  single-copy trees, now 0. Agreement of the chosen root with the species tree
  on those trees: 229/602 -> 298/602; known-root simulations are equal or
  better in all scenarios. Results change for 12 of 68 OrthoBench trees.
- **Strict GD typing** compared depths only and never checked which species each
  copy contains: a copy that had lost a whole child lineage was typed AABB, and
  the type changed when gene-tree children were swapped. Strict mode now starts
  from the relaxed coverage and marks a covered lineage as missing only when the
  covered species lie more than `--deepvar` nodes below the lineage. Without
  gene loss strict equals relaxed; strict never reports more coverage than
  relaxed. 22-species dataset (5,692 GDs): strict AABB / Asymmetric / Complex
  changed from 4,744 / 790 / 158 to 3,236 / 2,421 / 35.

- **GD support scale** (`GD_Detector`, `GD_Loss_Tracker`, `Tree_Visualizer --visual_gd`):
  support values are no longer converted to percent one value at a time. The
  scale (0-100 or 0-1) is decided once per gene tree, so a real 1 % bootstrap is
  no longer read as 100 %. The support of a GD at the root is now the rooted
  edge's support instead of ete3's default root value 1.0, and is reported in the
  `gd_support` / `GD support` columns. Cut-offs strictly between 0 and 1 are read
  as fractions; a cut-off of 1 now means 1 %. On the bundled 30-species example
  the detected GD set is unchanged; three root GDs now report 83, 98 and 100
  instead of 1.0. `HaploFinder`, `Hybrid_Tracer`, `Phylo_Rooter` and
  `calculate_gd_num` still use the legacy rule (`support_scale_mode="legacy"`)
  and will be migrated separately.
- **GD_Loss_Tracker parsimony mode**: clade covers are now built per transition
  type *and* per lost GD copy (A, B, or both). Previously two species that lost
  different copies could be merged into one ancestral loss at a node that still
  carried both copies. Output columns and accumulate mode are unchanged. On the
  bundled 30-species example 4 of 243 GD events change: four ancestral `2_1`
  assignments move to the nodes where each copy was actually lost (`P2_1` total
  295 -> 299); `P2_0`, `P1_0` and all accumulate counts are unchanged.
