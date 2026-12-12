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
