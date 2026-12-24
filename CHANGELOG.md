# Changelog

## 1.1.2 - 2026-12-20

### Updated 2026-12-24

- GD_Loss_Tracker accepts `--ils_check` to annotate topology conflicts in the
  species and event tables. The check leaves inferred losses and counts unchanged.
- GD_Loss_Tracker now stops before analysis if a gene-tree root has other than
  two children. The tracker counts a shared loss once by parsimony. Remove
  `--node_count_mode accumulate` from commands. GD_Loss_Visualizer can still
  read earlier accumulated summaries.
- HaploFinder can compare multiple references with `--reference_panel`. The experimental
  scan reports target genes, collinear chains, paired ancestry patterns and directional
  evidence. The single-reference command retains its existing outputs.
- HaploFinder logs now count all assigned parental subgenomes. The macOS
  installation excludes a PyQt5 wheel with a plugin discovery issue.

### Initial release

- Integrated Hybrid_Tracer now records all GD filter failures, lineage coverage
  and quartet contributions for each target split. A second table shows HyDe
  sensitivity to omitting one member. Existing thresholds and calls are unchanged.

- Re-run ordinary Hybrid_Tracer analyses using multiple batches. Family and
  child order could change the sites in a batch and the significant results.
  Batches now follow family and daughter membership. A separate row index
  links grouped tests to event assignments. The pooled test and integrated
  family partition retain their previous definitions.
- Match duplications using `duplication_ids.jsonl` and `lineage_ids.json`.
  Local node numbers still refer to each run's tree. Family order, minor
  ortholog ties and long-branch reports now use deterministic ordering.
  Filtered T groups keep their corresponding OG column.

- Use a fresh output directory for every run. The CLI rejects existing results
  and output symlinks. Logs redirected by the shell belong outside that directory.
- Run records include a source fingerprint and the Git revision when available.
- Hybrid_Tracer can test three focal lineages using grouped HyDe and conditional
  origin models with `--integrated`. This exploratory analysis requires matched
  alignments. Review family coverage before interpreting signal or absence.
- Equal-distance outgroup copies now follow a deterministic sequence-quality
  and gene-ID rule. Recheck analyses that include such ties. Group assignments
  and gamma estimates can change. The group table retains raw P values.
- Hybrid_Event reports convergence and shared bootstrap wins. An entirely
  unsuccessful fit blocks the origin call.
- GD_Detector records the species sets underlying A and B. Hybrid_Tracer
  reports the number of candidates passing or failing duplication filters.
- The example suite includes the integrated workflow and a compressed reference
  for the unified HyDe gene matrix.

## 1.1.1 - 2026-12-19

- Tree_Comparator now restricts clusters to shared species directly in mode 2 with
  `species_rf`. Missing support on a subset of internal branches no longer
  turns otherwise valid comparisons into NA rows. Re-run affected comparisons.
- HaploFinder excludes structurally rejected gene trees from microsynteny
  votes for both parents. If the input included skipped trees, regenerate the
  microsynteny plot, link table and JCVI files. External synteny evidence
  remains available independently.
- The PDF tests handle Qt inter-letter spacing on macOS and Linux. Figure
  generation and analysis settings are unchanged.
- The [user manual](docs/index.rst) includes four [worked examples](docs/workflows.rst)
  with commands, expected output and interpretation checks. The README lists
  the required inputs and options for all 18 commands.

## 1.1.0 - 2026-12-14

Net change from 1.0.x. Many commands give different (corrected) results and several output
formats change; read **Changed** before re-running an analysis. The limits found in tests are in
`docs/limitations.rst`.

The notes include fixes made during pre-release testing. Some affected behaviours were confined to a development build.

### Upgrade notes
Changes that alter output values, output file names or default behaviour for users of 1.0.x are
listed under **Changed** and
**Removed** below.

### Added
- **`Hybrid_Event`** (new command): where the duplicated genes of a candidate polyploid come from.
  Eleven origin hypotheses (allopolyploid P1 x P2, one parent unsampled, autopolyploid, no event
  specific to the candidate) are fitted to the rooted quintets of the gene trees by a composite
  likelihood under the multispecies coalescent; a class is called only when the support set (hypotheses with cumulative
  support >= 0.95) lies in one class, otherwise `undetermined`. Optional `--subgenome_labels`, `--gene_blocks`,
  `--root_species`, `--max_copies` (default 4).
- **`Tree_Comparator --metric mulrf`** (RF / MulRF / edge-side multiset distance on gene copies;
  `--rooted`; mode 2 splits MulRF into `species_level_rf` and `copy_structure_term`).
- **Phylo_Rooter**: the EBc score for trees without a clean outgroup branch at the species-tree root
  split (see Changed); `--outgroup FILE`; `root_basis.tsv`; `stat_matrix.csv` columns
  `root_method`, `outgroup_type`, `outgroup_species`, `outgroup_layer`, `outgroup_conflict`,
  `score_gap`, `ambiguous`.
- **GD_Detector**: `--ils_check` (second GD type corrected for incomplete lineage sorting; columns
  `gd_type_ils_checked`, `ils_check_note`); columns `gd_node` and `single_copy_lineage` in
  `gd_result_<mode>.txt`; `GD_clades` and `GD_clade_ratio` in `gd_type_<mode>.tsv`.
- **GD_Loss_Tracker**: copy-resolved losses (`gd_loss.csv` columns `GD node`, `Lost copy`,
  `Retained copy path`, `GD loss pattern by copy`, `Species in family`; new file
  `gd_loss_events.tsv`); the GD detection thresholds of GD_Detector (`--gd_support`,
  `--subclade_support`, `--dup_species_proportion`, `--dup_species_num`, `--deepvar`; same
  defaults, so both commands report the same GDs); `--gd_node` (`--mrca_node` kept as alias).
- **OrthoFilter_Mono**: per-gene nesting rule `--method nested` (default) with `--support_cutoff`
  (default 70) and `--remove_clusters`.
- **HaploFinder**: microsynteny plot of one region (`--micro_region`, `--micro_parent_region`,
  `--micro_parent2`, `--micro_parent2_gff`, `--micro_parent2_region`, `--micro_synteny`,
  `--micro_scale`; PDF, TSV and JCVI `.blocks/.bed/.layout` files); `--min_conv_run`.
  `--micro_scale gene` aligns the tracks on the hybrid: per parent the longest one-to-one,
  non-crossing chain of links is drawn vertical, extra columns are inserted (shared by both parents)
  and every gene is kept in order. Gene boxes have a thin dark outline (none below 1 pt width) and on
  a reversed track their strand shades follow the drawn direction (the legend says so).
- **Ortho_Retriever**: `--synteny_threshold` (default 0.2); `--input_synteny_blocks` also takes a
  directory of `SpeciesA.SpeciesB.anchors` files (SQLite cache) and MCScanX `.collinearity` files.
- **Every command**: input checks before any output; `skipped_trees.tsv` with categories;
  `run_info.json`; exit codes 0 / 1 / 2; `--skip_trees_with_errors` and
  `--skip_trees_with_unmapped_genes`; `--output_dir`; `PhyloTracer --version`. `--threads N` with
  byte-identical output for Phylo_Rooter, Tree_Comparator, PhyloTree_CollapseExpand,
  PhyloSupport_Scaler, BranchLength_NumericConverter, OrthoFilter_LB, OrthoFilter_Mono, GD_Detector,
  GD_Loss_Tracker and Hybrid_Event; Tree_Visualizer draws trees in parallel.
- `pip install "PhyloTracer[viz]"` for PyQt5; `environment.lock.yml`; pinned Docker base image;
  CONTRIBUTING.md and CODE_OF_CONDUCT.md.
- **Hybrid_Tracer**: the GD detection thresholds of GD_Detector as options (`--gd_support`,
  `--subclade_support`, `--dup_species_proportion`, `--dup_species_num`, `--deepvar`), with the
  GD_Detector defaults (50, 0, 0, 2, 1) that Hybrid_Tracer used before as fixed values, so default
  output is unchanged. In a pre-registered simulation test, `--dup_species_num 1 --deepvar 100`
  made calls in 19/20 instead of 15/20 replicates with an allopolyploid origin and in 20/50 instead
  of 17/50 without one (three-species clade: 19/20 and 21/50 instead of 19/20 and 19/50); the
  defaults were therefore not changed. Even when detected, the duplication created by an
  allopolyploidy gives HyDe no data (each child clade lacks one parent, see docs/analyze.rst).

### Changed
Behaviour changes users must know:
- **Python 3.12 only** (ete3 cannot be imported on 3.13; 3.8-3.11 are no longer supported).
- **Rooting rules (Phylo_Rooter).** The input root is ignored. A tree with genes of the outgroup at
  the species-tree root split (or of the `--outgroup` species) and one branch separating exactly
  these genes is rooted there (`outgroup`). Every other tree is rooted on the branch with the best
  EBc score (duplication-loss reconciliation with per-branch rates learned from the run, plus a
  molecular-clock term; `ebc`, margin in `score_gap`). A run with fewer than 20 trees to learn from
  uses fallback rules: the outgroup branch of the deepest outgroup layer the tree spans, else the
  outgroup rule of OrthoFinder (S_IO/S_AD; `outgroup_rule`), else the fewest duplications x 2 +
  losses (`duplication_loss`). Trees of at most three genes are rooted on a clean outgroup branch,
  otherwise left unscored (`kept_input_root` / `midpoint_skipped`). Ties go to the sorted gene names
  and the children of written trees are ordered by their smallest gene name, so the Newick text of
  every rooted tree changes. Simulated families with whole-genome duplications: 0.894 correctly
  rooted (fallback rules alone: 0.803). Branch lengths are used only by the clock term.
- **Support rule (all commands).** The support scale (0-1 or 0-100) is decided once per tree. In a
  tree that has supports, an internal node without a label has an unknown support that fails every
  positive cutoff; a cutoff of 0 accepts it (before: ete3's 1.0 = 100 %). The root edge takes the larger label of the two root
  children; a child of a bifurcating root whose sibling is a leaf counts as 100 %; under a
  multifurcating (unrooted) root every child keeps its own label. A support equal to a cutoff
  passes; cutoffs strictly between 0 and 1 are fractions. Multi-value labels (`80/95`) give the
  first value. Trees without any support value are treated as fully supported.
- **GD rule.** A duplication mapped to a species-tree leaf (species-specific) is not reported by
  GD_Detector or GD_Loss_Tracker, also with `--dup_species_num 1`; both commands report the same
  GD set. Strict GD typing checks which lineages each copy reaches (22-species data:
  AABB/AXBB/AABX/Complex 4,744/343/447/158 -> 3,236/946/1,475/35). A gene-tree polytomy that holds
  one species in two child subtrees gives no GD; a warning gives the count.
- **OrthoFilter_LB and OrthoFilter_Mono need rooted trees.** An unrooted tree (root with more than
  two children) is skipped (`unrooted_gene_tree`, with a message to root it first, e.g. with
  Phylo_Rooter); OrthoFilter_LB also skips trees without branch lengths (`no_branch_lengths`).
- **OrthoFilter_Mono default is `--method nested`**; the earlier rule is `--method purity` (warning;
  its `--max_remove_fraction` now also caps the whole tree).
- **GD_Loss_Tracker** classifies species absent from the whole family by default
  (`--include_unobserved_species` on; `--no-include_unobserved_species` gives the old `NA`);
  parsimony clade covers are built per lost copy.
- **Hybrid_Tracer**: `hyde_filtered_out.txt` uses Benjamini-Hochberg at FDR 0.05 over all tests of
  the run (was Bonferroni per HyDe run); `P1` is the parent whose name sorts first and `Gamma` is the
  share of `P1`; `--outgroup_species` requires `--mrca_node`.
- **HaploFinder**: blue pairs come from every non-nested duplication node of a tree and every
  speciation ortholog pair is written, so more pairs are reported; chromosome projection from
  speciation anchors, with the one-to-one rule and the suffix fallback described in
  `docs/analyze.rst`; conversion-like zones are scanned inside collinear chains and counted in genes
  (`--min_conv_run`, default 5); `Homeologous_exchange_direction` only inside a zone; the subgenome
  walk skips nodes inserted to resolve polytomies; `--visual_chr_a` / `--visual_chr_b` only restrict the
  dotplot (analysis outputs unchanged) and either may be given alone.
- **`MulRF_Distance` is now `Tree_Comparator`** (default `--metric species_rf`). Clusters formed by
  copies of one species no longer count as conflict, so multi-copy values differ from 1.0. Output
  `tree_comparator/tree_comparator_mode{1,2}.tsv` with new column names (`distance`,
  `maximum_distance`, `normalized_distance`, ...). A rooted comparison skips unrooted gene trees;
  `--mode 2` refuses an unrooted species tree for rooted metrics.
- **GD_Visualizer and GD_Loss_Visualizer write into `--output_dir`** (`gd_visualizer/gd_visualizer.pdf`,
  `gd_loss_visualizer/gd_loss_visualizer.pdf`); `--output FILE` is a deprecated alias.
- **Input files.** Label and mapping files must have exactly two columns (a name with spaces needs a
  tab); empty fields and conflicting duplicate keys stop the run (exit 2, file and line named). Map
  files are read as text (IDs such as `001` or `3702` are kept), with a UTF-8 byte-order mark
  accepted. A gene of a listed tree missing from `--input_imap` stops the run unless
  `--skip_trees_with_unmapped_genes` is given. Reconciling commands refuse a non-bifurcating species
  tree and (except Phylo_Rooter) species named `S<number>`.
- **Written trees.** Branch lengths are written with 15 significant digits (lengths unchanged by a
  command are reproduced exactly); trees without branch lengths or without supports are written
  without them. PhyloTree_CollapseExpand adds a collapsed length to each child, never collapses the
  root split, and `--revert` resolves polytomies arbitrarily (it does not restore the input).
- **Row order.** Text outputs do not depend on `PYTHONHASHSEED` or `--threads`. Rows, running IDs
  and node labels still follow the input order (see `docs/run_behaviour.rst`, "Row order").
- TreeTopology_Summarizer: relative groups no longer depend on the order of the gene-tree list;
  multi-copy and one-species trees are listed in `skipped_trees.tsv`.
- Running a module directly (`python -m phylotracer.<Module>`) is the same as `PhyloTracer <Module>`.
- PyQt5 is optional: the drawing commands stop with installation advice when it is missing.
- **Hybrid_Event**: the set of hypotheses with cumulative bootstrap support >= 0.95 is called the
  "support set" (it was "95 % confidence set"; the resampling does not refit the branch lengths and
  has no coverage guarantee). Column `in_confidence_set` -> `in_support_set`; call-file line
  `confidence_set` -> `support_set ... (cumulative support >= 0.95)`. The rule is unchanged.
- **Hybrid_Event**: the `description` column of `hybrid_event_hypotheses.tsv` names the two H
  copies X and Y of the hypotheses allo, ghost1, ghost2, p1stem and p2stem. X is the copy sister to
  P1 in allo, ghost1 and p1stem, and to P2 in ghost2 and p2stem; with `--subgenome_labels`, `[A=X]`
  means the copy labelled A is X. Reading `[A=X]` always as "A from P1" is wrong for ghost2/p2stem.
- **HaploFinder `split_summary.txt`** no longer has the line `subgenome_unknown=`, which was always 0
  (genes without a call are counted in `skipped_unassigned`).

### Fixed
- Phylo_Rooter: a node with one child in the input left an empty leaf in the output.
- GD support: a real 1 % bootstrap was read as 100 %; 0-1 supports equal to a cutoff failed it
  (0.29 x 100 = 28.999...); multi-value labels such as `80/95` were read as names (support 1.0).
- GD_Loss_Tracker: two species that lost different copies could be merged into one ancestral loss;
  `Affected species absent from family` was always empty with `--include_unobserved_species`;
  an unknown `--target_species` or a `--gd_node` pair naming one species twice gave empty output
  instead of an input error.
- GD_Visualizer dropped GD events whose level is not a species-tree node (now an input error);
  GD_Loss_Visualizer counted `2_0` as `1_0` and lost terminal losses without
  `gd_loss_node_summary.tsv` (now rebuilt from `gd_loss_events.tsv`).
- Tree_Visualizer: the species-tree family map marked every MRCA of two same-family genes (now only
  GD nodes); heat-map rows and family IDs matched by prefix (`Aa_1` vs `Aa_10`).
- Hybrid_Tracer: families with `-` in the ID lost all events; matrix rows in batch order tested the
  same pair as (P1,H,P2) and (P2,H,P1); a missing gene shifted later genes. Hybrid_Visualizer: hidden
  cells, crashes on `-` in species names and on pandas 3, BOM headers.
- HaploFinder: larger independent duplications gave no pairs; zones joined genes 81 Mb apart; with
  chromosome names without digits every unmatched pair was `homeologous` (false zones); malformed
  position, lens and chromosome-list files, unknown species names and gene orders beyond the lens
  length are input errors; genes missing from the position table are named in a warning.
- Ortho_Retriever: pruned subtrees lost branch length; a polytomy or a node with one child aborted the
  run; single-species groups were written; a gene without a length counted as 0 (now an input
  error); ties depended on the Newick child order.
- OrthoFilter_Mono: labels with `_` were cut; empty labels formed one pseudo-lineage; ranking ties
  depended on child order.
- PhyloSupport_Scaler and the other format tools wrote invented supports (`100` or `1`) on nodes or
  trees without support values.
- Mapping files with numeric IDs made every tree fail; output row order depended on
  `PYTHONHASHSEED`; species vouchers could collide with species-tree node names `S<number>` (335 or
  more species).
- **PhyloTree_CollapseExpand** `--support_value 0` collapses nothing. Before, it still
  collapsed internal nodes without a support label in a tree that has supports (unknown support); it
  now follows the rule of the other support cutoffs (a cutoff of 0 checks nothing).
  With a positive cutoff such nodes are still collapsed.
- **Hybrid_Tracer** skips unrooted gene trees (root with more than two children) and lists them in
  `skipped_trees.tsv` (`unrooted_gene_tree`), like OrthoFilter_LB, OrthoFilter_Mono and GD_Detector.
  Before, such a tree was read with its root wherever the file put it, so its duplications, GD types
  and outgroup genes depended on how the tree was written.
- **Phylo_Rooter: support of the former root edge.** When the input root is removed, the
  two root branches become one edge. Its support was `max` of the two root children, which depended on
  their order when one of them had no label (unknown support): `((A,B)95,(C,D));` gave an unknown
  support, `((C,D),(A,B)95);` gave 95. The labelled value is now used in both orders (the same rule
  as the root-edge support elsewhere); with two labels the larger one, with none it stays unknown.
- **Synteny files with numeric gene IDs (Ortho_Retriever `--input_synteny_blocks`, HaploFinder
  `--micro_synteny`).** A row `101 205 0.9` was read as a WGDI row (column 2 an
  integer), giving the pair 101-0.9. A row is now read as WGDI only when it has four or more columns
  with integer columns 2 and 4 (the earlier rule, column 2 an integer and column 3
  not a number, read `837463 1 841205 3 1` as the pair 837463-1). Ortho_Retriever warns when a synteny file has pairs but none of its genes is in
  `--input_imap` (directory input: checked when a file is indexed).
- **Double quotes in two-column files.** The input checks keep a double quote as part of
  a name, but the commands read the same files with pandas, which stripped `"OG4"` to `OG4` and
  stopped with a parser error on an unbalanced quote after the checks had passed. Both now keep
  quotes as text (`read_and_return_dict`: `quoting=csv.QUOTE_NONE`).
- **HaploFinder skips unrooted gene trees.** A gene tree whose root has three or more
  children had its root polytomy resolved arbitrarily, which decided the duplication and speciation
  nodes at the root. Such trees are now skipped (`unrooted_gene_tree` in `skipped_trees.tsv`), as in
  OrthoFilter_LB and OrthoFilter_Mono.
- **HaploFinder: families without the other parent are not scanned for exchange zones.**
  Without the other parent in a gene tree, the loss of a species_a-derived copy and an exchange in
  either direction all give speciation (red) pairs on the homeologous projection, i.e. the signal of
  a species_a -> other exchange. In a toy allotetraploid with the other parent removed, HaploFinder
  reported three zones (one from fractionation, one with the reversed direction) instead of one.
  With `--parental_sps`, pairs of a gene tree that lacks a parental species are now written and drawn
  but left out of the zone scan (and get no direction); without `--parental_sps` a warning says that
  zones and directions assume both parents in every tree. Example 17 (no `--parental_sps`) is unchanged.
- **HaploFinder subgenome labels at polytomies.** The walk took the speciation /
  duplication label of an input polytomy from ete3's arbitrary resolution of it, so `(H_1,A_1,A_2)`
  inside the A clade gave H_1 the label A, B or no call depending on the child order (2 of 6 orders
  right). A node is now a speciation node for the gene when the gene's clade on the input tree shares
  no species with the rest of the node, the same as the species-overlap rule on binary nodes; all
  child orders give A. Binary trees are unchanged.
- **HaploFinder: shared chromosome suffixes no longer override contrary anchor density.**
  With suffixes such as 1A/1B in both genomes, one speciation pair on 1A x 1A was enough for the
  suffix rule, because every same-suffix chromosome pair with only duplication anchors counted towards
  the 60 % donor coverage; in a toy whose speciation anchors all said donor nA ~ target nB it
  recoloured 200 of 201 pairs. Donors now count only with speciation anchors on their same-suffix
  target, and when another suffix group has at least 1.15 times the same-suffix density (the margin a
  density-based mapping needs) all pairs are `ambiguous` with a warning.
- **OrthoFilter_LB / OrthoFilter_Mono at polytomies.** Both resolved polytomies in the
  order of the input file, so the removed genes depended on that order (toy: 2 of 6 orders removed a
  gene. In a sensitivity check, 1 of 100 and 1 of 203 real trees after collapsing supports < 50, none for
  binary trees). OrthoFilter_LB no longer resolves polytomies: SRBR compares a tip with all other
  children of its parent, and polytomies stay in the written tree. OrthoFilter_Mono resolves them
  after sorting the children by their gene names (reproducible; not more accurate). Binary trees are
  unchanged.
- **HaploFinder `Homeologous_exchange_direction` names the parents.** The values were
  `B_to_A` / `A_to_B` with A = the species_a-derived subgenome, while the A/B letters of
  `<species_b>_subgenome` follow the sorted parental names, so the two columns of one row could use
  A for different parents. The direction is now `<from>_to_<to>` with species_a for its subgenome and,
  for the other one, the second name of `--parental_sps` (when it lists species_a and one other
  species) or `other`: e.g. `ari_to_ard` (was `B_to_A`) and `ard_to_ari` (was `A_to_B`). The header
  comment of `haplofinder_output.tsv` says so (example 17: only this comment line changed).
- **OrthoFilter_LB: SRBR when the sister sits at the root.** The SRBR denominator (the
  sister's root-to-tip distance) now has a floor of 0.1 x the tree's mean root-to-tip distance. A
  sister at almost zero distance from the root gave an ordinary tip SRBR 25,000, and a sister at
  exactly zero skipped the tip altogether (RRBR included). The floor changed none of 57 removals in
  303 real trees; the mean itself as the floor would have switched SRBR off for every
  sister shallower than average (10 of the 57). The floor alone did not stop SRBR from removing a tip
  of ordinary length next to a sister near the root; see the RRBR >= 0.25 gate below.
- **OrthoFilter_LB: SRBR counts only for a tip whose RRBR is at least 0.25**, i.e. whose
  root-to-tip distance is at least 1.25 x the tree mean. Before, a sister close to the root made a tip
  of average or below-average length reach the SRBR cutoff, so the tip was removed for its sister's
  shortness. The value was chosen by a pre-registered rule among 0 / 0.25 / 0.5 / 1: on the
  held-out test sets (34,008 trees) and 303 real trees it changed no cited number and none of 57 real
  removals; clean trees unchanged; 15 grafts at 1 x the mean root-to-tip distance (not cited, recall
  0-2.6 % before) are now kept. A tip above 1.25 x the mean can still be removed only because its
  sister is short (see limitations.rst).
- **Phylo_Rooter: warning for EBc runs that mix trees with and without branch lengths.**
  ete3 reads a missing length as 1, so in such trees the clock term measures node depth while the
  weights are learned from the whole run. The weights are unchanged; the accuracy without branch
  lengths is now documented (0.511 vs 0.780 with lengths on 763 EBc-rooted simulated families).
- **HaploFinder: numeric chromosome names without an offset structure.** When all
  chromosome names are numbers but the anchors support no whole-genome offset (subgenomes not
  numbered N -> N + k*n, e.g. interleaved), every chromosome pair was ambiguous (no recolouring, no
  exchange-zone scan); the one-to-one anchor-density matching used for other names now decides.
  Offset systems and example 17 are unchanged.
- **HaploFinder: gene tree with a node of one child.** One such gene tree stopped the
  whole run (IndexError in ete3's event detection). The shared tree readers now remove such nodes
  (see the next entry), so HaploFinder reads these trees like every other command; the skip category
  `unary_node_in_gene_tree` is kept as a guard and no longer occurs.
- **Every command** reads a gene tree with a node that has one child (a "unary" node, e.g. left by
  pruning in another program) as the same tree without that node: the node is removed and its
  branch length added to its child's; the child keeps its own name and support, and takes the removed
  node's support when it has none (in ``((a,b))90`` the clade (a,b) has support 90). Before, such a node
  was counted as an unknown support, so the GD above it failed every support cutoff (GD_Detector,
  GD_Loss_Tracker, Hybrid_Tracer), Hybrid_Event skipped the family ("node with one child"), and
  HaploFinder stopped with an IndexError.
- **Support cutoff 0: GD_Detector, GD_Loss_Tracker, Hybrid_Tracer,
  Tree_Visualizer --visual_gd, OrthoFilter_Mono, HaploFinder.** A cutoff of 0 (the default of
  `--subclade_support`) is no filter and also accepts a node whose support is unknown (an unlabelled
  or named internal node in a tree that has supports). Before, such a node failed even the cutoff 0
  (NaN >= 0 is False), so a GD whose child clade had no label (common after re-rooting with other
  tools) was dropped silently with the default settings, and HaploFinder `--gd_support 0` /
  `--pair_support 0` rejected such clades. Any positive cutoff still rejects an unknown support.
- **Phylo_Rooter, OrthoFilter_LB, OrthoFilter_Mono, Ortho_Retriever** and the other commands that
  write gene trees no longer write a support of 1 on every internal node of an input tree without
  supports. Such a tree is written without supports, so a later command again sees "no support
  values" (and OrthoFilter_Mono warns about it) instead of reading every node as fully supported.
- **Every command** that writes gene trees stops (exit code 2, before any output) when a gene name
  contains a character that ete3 replaces by `_` when it writes Newick (`: ; ( ) , [ ] =`, tab,
  newline). Before, the written trees named genes that are not in the map (`A=1` became `A_1`).
- **Every command that reads gene trees** also warns (once per run) about negative supports; they
  fail every cutoff. Both this warning and the one about supports above 100 say that
  PhyloSupport_Scaler scales such values as given (150 -> 1.5, -5 -> -0.05).
- **Every command**: `nan` and `inf` are refused by the numeric options with a range (usage error,
  exit code 2). Before, `--gd_support nan` passed the range check and gave an empty result with exit
  code 0.
- **Phylo_Rooter**: the warning for `--root_mode outgroup_first` (still accepted so that old scripts
  run) now says that the option changes nothing and how trees are rooted.
- **Phylo_Rooter** warns when the `--outgroup` species are not one side of the species-tree root
  (for example an ingroup species). Such trees are rooted on these species anyway; the roots then
  disagree with the species tree, and `outgroup_conflict` does not flag it.
- **run_info.json** also records the SHA-256 of `Phylo_Rooter --outgroup` and of `Hybrid_Event
  --subgenome_labels` and `--gene_blocks`. A run refused at the input checks writes none, so a file
  from an earlier run in the same directory describes that earlier run.
- **TreeTopology_Summarizer** without PyQt5: the warning now says that the two PDF figures were not
  written (the tables were) and how to install PyQt5.
- The source distribution (sdist) no longer ships a partial test suite (setuptools added
  tests/test_*.py without conftest.py, helpers or data, so 49 tests errored). Run the tests from a
  git checkout.
- **Hybrid_Event** lists the families it cannot use for structural reasons in `skipped_trees.tsv`
  (stage `Hybrid_Event`): `unrooted_gene_tree`, `polytomy_in_gene_tree`, and the new categories
  `no_root_species_gene` and `root_species_not_monophyletic` (`--root_species`). Before, the log
  said "Skipped trees: 0". Families skipped for copy number or `--max_copies` stay in
  `hybrid_event_families.tsv` only (they are not input problems).
- **Hybrid_Event --subgenome_labels**: genes of other species and genes not in `--input_imap` were
  ignored without a message; a warning now gives their numbers and examples.
- **Hybrid_Visualizer** warns when the HyDe table has no data row, and stops (exit code 2, nothing
  drawn) when a hybrid of the table is not a leaf of the species tree (default leaf mode). Before,
  an empty table gave exit 0 without a message and an unknown hybrid gave a figure with nothing
  marked.

### Removed
- Phylo_Rooter six-criterion composite score: `--weights` and `--root_mode composite` / `score` are
  refused with a message; `--root_mode outgroup_first` is accepted with a warning and changes nothing,
  so 1.0 scripts keep working. In a pre-registered held-out test (1,600 simulated families) it was less accurate than
  outgroup rooting in every tested class (0.57-0.67 vs 0.74-0.77 correctly rooted; 0.69-0.71 with re-fitted weights).
- Command names `MulRF_Distance` and `SpeciesCluster_Distance` (use `Tree_Comparator`).
- HaploFinder `--cluster_file`, `--n_permutations`, `--p_threshold` (they had no effect).
- GD_Loss_Tracker `--parsimony_min_support_ratio` (always 1; now an error).
- HaploFinder `split_subgenome_unknown.fasta` (it was always empty; genes without a call are listed by
  count in `split_summary.txt`).
- `example_data/run_command.ipynb` / `.html` (stale; use `example_data/run_all_examples.sh`), the copy
  of `install_packages.sh` inside the package.

### Documentation
- **Phylo_Rooter `score_gap` scale.** The gap of an EBc root is weighted by the weights
  learned in the run (0-20, logged). The reliability thresholds (0.5, 2, 5) come from simulated runs
  with learned weights 0-0.80 (reconciliation) and 0.10-0.90 (clock) and do not hold for other
  weights, e.g. w = (1, 0) in runs with fewer than 10 training examples (README, docs/analyze.rst,
  docs/limitations.rst).
- **Named internal nodes in trees with supports.** An internal node labelled with a
  name (not a number) kept ete3's default support 1.0, and the warning said it counted as fully
  supported. On a 0-100 scale 1.0 is 1 %, so it failed every cutoff above 1; on a 0-1 scale it
  passed every cutoff. Its support is now unknown (it never passes a positive cutoff), like an internal node
  without a label, and the warning says so. A tree without any numeric support keeps the rule for
  trees without supports (every node passes). A name on the root is not counted.
- **OrthoFilter_LB: RRBR bound.** RRBR is at most n_leaves - 1, so the default
  `--rrbr_cutoff 5` cannot remove a tip in trees with 6 or fewer leaves; the unvalidated advice to
  relax the cutoff to 8-10 (or tighten it to 3) was removed from the help text and README.
- **Phylo_Rooter: EBc roots depend on the run.** Rates and weights are learned from the
  trees of one run, split into halves by sorted tree ID, so adding, removing or renaming families can
  move some EBc roots (1 of 190 changed when only the tree IDs of a 300-tree run were changed). Root
  all families of a study in one run and keep the tree IDs; outgroup roots are not affected.
- **Hybrid_Event fitted lengths** in `hybrid_event_hypotheses.tsv` are not branch-length
  estimates (one shared duplication in every hypothesis, histories outside every parameter family,
  values at their bounds); read the ranking and the call.
- **Allopolyploid duplications in GD_Detector and GD_Loss_Tracker.** With the
  default `--deepvar 1` an allopolyploid duplication is dropped when the hybrid lineage sits two or
  more levels below the last common ancestor of the hybrid and its parents (simulation,
  found in 30 of 60 replicates; `--deepvar 2`: all 60, with more duplications that no simulated
  duplication explains). When detected it is placed at that ancestor and typed like a WGD there with
  loss on one side, and GD_Loss_Tracker infers losses that never happened; test the origin with
  Hybrid_Event.
- **Hybrid_Tracer: third simulation test.** At the defaults, calls in 68/120 (six-species
  clade) and 70/120 (three-species clade) replicates without an allopolyploid origin, the true hybrid
  in 35/60 and 38/60 with one, a wrong hybrid in 32 and 5 of these 60; introgression scenarios gave
  calls in 19-20 of 20 replicates (docs/limitations.rst).
- Number corrections: WGD events at the exact node 0.34-0.82 in the
  README (as in the docs); Hybrid_Event `--max_copies` in peanut skipped 3,232 of the 7,440 families
  with at least one quintet.
- **Hybrid_Tracer `--split_groups`**: nested duplications at the same node share gene
  columns, so the same genes can enter several batches; the batches are not independent samples of
  sites (docs/analyze.rst, docs/limitations.rst; code unchanged).
- **Support labels.** IQ-TREE `SH-aLRT/UFBoot` double labels give
  SH-aLRT (the first value) as the support; a label such as `Node4/100` is a node name; BEAST/MrBayes
  `[&...]` and ASTRAL `-t 2` annotations are not read (tree skipped as `not_newick`);
  PhyloTree_CollapseExpand collapses named internal nodes of trees with supports and drops their
  names (README, docs/input_files.rst, docs/analyze.rst).
- **Reference outputs in `example_data`**, changes not described by the entries above.
  Since 1.1.0-rc1: example 08 `absolute_topology.txt` lists topologies with the same count in a fixed
  order (species number, then topology string) instead of input order, so 2,833 rows got another
  `Topology_ID` (same topologies, counts and trees); example 17 was rerun with the documented roles
  (`--species_a ard --species_b arh`; same 501 pairs and raw colours, projection colours and
  directions changed); in example 06 one SRBR value changed with the new SRBR floor (the gene is
  still removed), and with the RRBR >= 0.25 gate, DUN_0009923 in
  `OG0004491_64.delete_gene.tsv` is removed one round later (RRBR column 0.230 -> 0.323; same removed
  genes and pruned trees). Since 1.0.0: example 17 holds the files of the unified HaploFinder
  (`haplofinder_output.tsv`, `haplofinder_pairs_dotplot.pdf` / `.png` instead of `gene_conversion*.txt`,
  `color_label.txt`, `gd_pairs_dotplot.*`), and its `sptree.nwk` names `ard`, `ari`, `arh` in lower
  case as the gene-to-species map does; example 13 has no `gd_loss_pie_visualizer.png`
  (GD_Loss_Visualizer writes a PDF only); 32 ratios in example 06 `delete_gene/*.tsv` differ in their
  last digits only.

### Known limitations
Details and numbers: `docs/limitations.rst`.
- Phylo_Rooter keeps a clean outgroup root even where the true root is elsewhere (incomplete lineage
  sorting, an old duplication with loss of the outgroup copy); EBc roots with `score_gap` < 0.5 were
  right in 0.48 of simulated trees; runs with fewer than 20 learnable trees use the fallback rules.
- GD counts per node are lower bounds and depend on the thresholds; placement and GD types are
  distorted by gene loss and incomplete lineage sorting.
- GD_Loss_Tracker's per-species loss call is not better than counting the genes of each species.
- Tree_Comparator values are comparable between families only for `species_rf` at similar copy numbers.
- OrthoFilter_LB catches gross contaminants only.
- OrthoFilter_LB: SRBR can still remove a tip with RRBR >= 0.25 (above 1.25 x the mean root-to-tip
  distance) only because its sister is short, for example close to the root (see `docs/limitations.rst`).
- Hybrid_Tracer output is descriptive (calls in 17/50 simulated replicates without allopolyploid origin).
- Hybrid_Event: treat a call from fewer than about 20 used families as unreliable.
- HaploFinder: conversion-like zones are candidates, not validated; with chromosomes labelled by
  subgenome, chromosome position assigns subgenomes more accurately.
