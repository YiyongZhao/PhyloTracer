# Documentation still to update (branch simplify/rooter-composite-20261212)

The composite score of Phylo_Rooter (`--root_mode composite` / `score`, `--weights`) was removed
(see CHANGELOG 1.1.0 "Removed" and README "Rooting principle"). The rst docs were not edited (rule: no
`docs/*.rst` edits on this branch). To do:

- `docs/analyze.rst` lines ~81-135 (Phylo_Rooter): replace the six-metric description, the candidate
  sources (MAD/MinVar/duplication node), the `--weights` option, the `stat_matrix.csv` column list and the
  no-branch-length paragraph with the README text: outgroup branch -> outgroup rule (S_IO/S_AD) ->
  fewest duplications x 2 + losses; `stat_matrix.csv` columns `Tree, root_method, outgroup_type,
  outgroup_species, outgroup_layer, outgroup_conflict, score_gap, ambiguous`; `root_basis.tsv` always written.
- `docs/run_behaviour.rst` line 40: the example "`--weights` that do not sum to 1" no longer exists; use
  e.g. "`--mode 2` without `--input_sps_tree`".

## Folder 45 (branch feat/rooter-ebc-20261212): EBc rooter

Done on the branch: README rooter section, `docs/analyze.rst` (Phylo_Rooter; GD_Detector "TODO 45" bullet),
`docs/limitations.rst` (Rooting). Still to do (not edited here):

- CHANGELOG (next version, "Changed"): "Phylo_Rooter: trees without a clean outgroup branch at the
  species-tree root split are rooted by the EBc score (duplication-loss reconciliation with per-branch rates
  learned from the run + clock term, weights learned from the same trees; `root_method`/`root_basis` = `ebc`,
  `score_gap` = score margin). Trees with such a branch keep their root. Runs with fewer than 20 confident
  trees use the 1.1.0 rules. Ties are broken by input gene names (output no longer depends on the imap line
  order or the Newick child order; children of written trees are ordered by their smallest gene name, so the
  Newick text of every rooted tree changes). Nodes with a single child are removed on reading (fixes an empty
  leaf in the output). Example 01: 3 of 100 roots change. Pre-registered confirmatory test: 0.894 vs 0.803
  correct roots (5_revision/45 CONF_VERDICT.md)."
- README GD_Detector interpretation: a duplication specific to one lineage next to a sister lineage with a
  single copy may be an older shared WGD when the family has no outgroup genes; check `root_method` = `ebc`
  and its `score_gap`.
- Runs that mix trees with and without branch lengths: EBc reads missing lengths as 1 (clock term); say so in
  `docs/input_files.rst` (gene-tree section) if users ask.
