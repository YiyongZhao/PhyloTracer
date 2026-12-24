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
