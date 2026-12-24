# PhyloTracer v1.1.2

## Analysis and interpretation

- Hybrid_Tracer tests all three hybrid roles for a selected ancestral node with
  `--integrated`. Family groups, complete quartet sites, valid estimates and
  adjusted probabilities accompany the results. Related species are candidate
  relatives. A site-pattern signal alone does not establish parental identity
  or ploidy.
- The ordinary screen reports initial duplication filters and the number of
  events retained after typing and node selection. `hyde_batches.tsv` connects
  individual tests to event assignments.
- GD_Loss_Tracker requires rooted trees. It counts a shared loss once by
  parsimony. `--ils_check` annotates topological conflicts without changing counts.
- HaploFinder supports a reference panel for ancestry patterns. Its log reports
  support coverage and labels that cannot be interpreted.

## Reproducible runs

- Supply an empty output directory for each analysis. Focal analyses stage
  results until family and alignment checks have succeeded.
- Phylo_Rooter, Tree_Comparator, TreeTopology_Summarizer, GD_Detector,
  GD_Loss_Tracker, Ortho_Retriever and Hybrid_Tracer process sorted family IDs.
  Result tables may apply additional sorting. Local event numbers are specific
  to one run. Match family and daughter membership using `duplication_ids.jsonl`
  and `lineage_ids.json`.
- Record the source fingerprint, Git revision when available, parameters and
  skipped families in the analysis archive.
- Use Python 3.12 and a clean Conda or pip environment. The tree drawing
  extra excludes PyQt5 5.15.12. The CLI checks Qt before starting a tree plot.
