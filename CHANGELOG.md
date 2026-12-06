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
