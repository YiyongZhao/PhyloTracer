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

### Fixed
- **GD_Loss_Tracker parsimony mode**: clade covers are now built per transition
  type *and* per lost GD copy (A, B, or both). Previously two species that lost
  different copies could be merged into one ancestral loss at a node that still
  carried both copies. Output columns and accumulate mode are unchanged. On the
  bundled 30-species example 4 of 243 GD events change: four ancestral `2_1`
  assignments move to the nodes where each copy was actually lost (`P2_1` total
  295 -> 299); `P2_0`, `P1_0` and all accumulate counts are unchanged.
