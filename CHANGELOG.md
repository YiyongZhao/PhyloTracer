# PhyloTracer v1.1.2

## Analysis and interpretation

- Hybrid_Tracer now searches for parent candidates from two target copies without a prior GD call. Specify one MRCA and one target. Add `--hyde` with an outgroup and an alignment list to test a two-parent candidate. The previous ordinary and integrated commands require migration. Use `hybrid_summary.txt` and `hybrid_results.tsv` for the initial screen.
- Retired the standalone Hybrid_Event command. The CLI now has 17 commands. Hybrid_Visualizer accepts the primary pooled rows of the new Stage-2 table.
- GD_Loss_Tracker requires rooted trees. It counts a shared loss once by
  parsimony. `--ils_check` annotates topological conflicts without changing counts.
- HaploFinder supports a reference panel (`--reference_panel`) for ancestry patterns. Its log reports
  support coverage and labels that cannot be interpreted.
- Figure-producing commands now output standardized PNG and SVG files.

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
