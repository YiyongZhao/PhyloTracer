# Scaling of the PhyloTracer commands

Wall-clock time and peak memory of every analysis command on a grid of
**10, 50, 100, 200 gene trees** x **10, 50, 200, 1000, 2000 tips per tree**.
Phylo_Rooter and GD_Detector were also run with `--threads 8`.

- `results.tsv`: one row per command run (columns below).
- `scaling_time.png`, `scaling_memory.png`: one panel per command; x = tips per tree,
  one line per number of trees (solid: 1 thread, dashed: 8 threads); open circles are
  runs stopped at the time limit.
- `run_scaling.py`: simulates the data and runs the grid; `plot_scaling.py`: draws the figures.

## How the numbers were measured

Command line (run on `cbsuxm01.biohpc.cornell.edu`, 2026-12-12, branch
`dev/coverage-bench-20261212`, PhyloTracer code of commit fd8a82be):

```bash
python benchmarks/scaling/run_scaling.py --workdir RUN_DIR --repo . \
    --cpus 192-223 --cpus8 224-255 --timeout 10800
python benchmarks/scaling/plot_scaling.py RUN_DIR/results.tsv benchmarks/scaling/scaling
```

- Every command is one process started as
  `/usr/bin/time -v taskset -c CPUS python -m phylotracer.Phylo_Tracer COMMAND ...`.
  `wall_s` is "Elapsed (wall clock) time", `max_rss_mb` is "Maximum resident set size"
  (for 8 threads: the largest single process, not the sum over the worker processes).
- Single-thread runs: up to 32 at a time, each pinned to one logical CPU of 192-223.
  8-thread runs: up to 4 at a time, each pinned to 8 logical CPUs of 224-255.
  `OMP_NUM_THREADS` and the BLAS thread counts are 1.
- Commands that read the output of another (GD_Visualizer, GD_Loss_Visualizer,
  Hybrid_Visualizer) run after it, on the same CPU.
- Time limit 3 h per command (`status` = `timeout`, `wall_s` = 10800, `max_rss_mb` = NA).
  In this run the stop reached only `/usr/bin/time`; the 7 timed-out Phylo_Rooter
  processes ran on for up to 30 min (while only small runs were left) and were stopped by
  hand. `run_scaling.py` now stops the whole process group.
- The node is shared. `load1_before` / `load1_after` are the 1-minute load averages
  when each command started and ended; during the run they were between 58 and 217. Logical
  CPUs 192-255 are the second hardware threads of cores 64-127, which other jobs used
  at the same time, so single runs can be slower than on an idle machine; compare the
  trends rather than single values.

Hardware and software: 2 x AMD EPYC 7702 (2 x 64 cores, 256 logical CPUs), 2 TB RAM,
Rocky Linux 9.8 (kernel 5.14), Python 3.12.16, ete3 3.1.3, matplotlib 3.11.2, numpy 2.5.5.

## Data

All data are simulated by `run_scaling.py` (seeded; the same command gives the same
data), so that tree size and tree count can be varied independently. The bundled
examples in `example_data/` are real data but come in one size each.

- Species tree: `ete3.Tree.populate` with 5, 10, 20, 50, 50 species for 10, 50, 200,
  1000, 2000 tips per gene tree.
- Gene trees, exactly the requested number of tips each, grown down the species tree:
  a lineage with more genes than its species subtree has leaves duplicates (probability
  1/2 at each node until it fits), a lineage with fewer genes loses sub-lineages. Branch
  lengths uniform in [0.01, 0.3], supports uniform integers in [50, 100].
- OrthoFilter_Mono clades: the species groups under the grandchildren of the
  species-tree root. Ortho_Retriever: random gene lengths. HaploFinder: GFF and lens
  files for two sister species, genes in tree order on five chromosomes.
  Hybrid_Tracer: random 300-bp alignments (HyDe runs on them; its time is included).
  Hybrid_Visualizer draws the unfiltered `hyde_out.txt`, because HyDe finds no
  significant test in random sequences.
- Options: defaults, except PhyloTree_CollapseExpand `--support_value 70`,
  PhyloSupport_Scaler `--scale_to 1`, Tree_Visualizer `--input_sps_tree --visual_gd`.

## Results

These numbers were measured with the code of commit fd8a82be. Phylo_Rooter (now rooted by outgroup
branch or EBc score) and Ortho_Retriever (each tree now read once) were changed afterwards; their times
below were not re-measured.

All 400 runs finished with exit code 0 except 7 Phylo_Rooter runs stopped at the 3 h limit
(1000 tips x 100 and 200 trees with 1 thread; 2000 tips x 50, 100, 200 trees with 1 thread;
2000 tips x 100 and 200 trees with 8 threads).

- **Phylo_Rooter is the limiting command.** Its time per tree grows steeply with tree size
  (single thread, per tree: about 0.3 s at 50 tips, 4 s at 200 tips, 2-4 min at 1000 tips
  and 6 min at 2000 tips) because every branch of the tree is scored as a candidate root.
  With 8 threads it is 3-9 times faster. Extrapolated from the 10-tree run, 200 trees of
  2000 tips need about 19 h on one thread (not measured).
- Next slowest on the largest data set: Ortho_Retriever (103 min), HaploFinder (33 min),
  Tree_Visualizer (19 min, one PDF per tree). Every other command takes at most 10 min.
- **Memory:** the highest peak RSS measured anywhere is 2.05 GB (GD_Loss_Tracker and
  GD_Loss_Visualizer at 200 trees x 2000 tips); no other command exceeds 1.9 GB. The peak
  of the timed-out Phylo_Rooter runs is not known; it was 0.5-0.6 GB per process at 2000
  tips with 10 and 50 trees.
- GD_Detector with 8 threads is 4-7 times faster from 1000 tips up; below 200 tips the
  process start-up (about 2-3 s) dominates.
- The node was shared: some neighbouring cells differ more than the data do (e.g.
  Phylo_Rooter 13 min for both 100 and 200 trees of 200 tips).

### Largest data set: 200 trees x 2000 tips (400,000 genes, 50 species)

| Command | Threads | Wall time | Peak RSS |
|---|---|---|---|
| Phylo_Rooter | 1 | > 3 h (limit) | NA |
| Phylo_Rooter | 8 | > 3 h (limit) | NA |
| Ortho_Retriever | 1 | 103 min | 434 MB |
| HaploFinder | 1 | 33 min | 956 MB |
| Tree_Visualizer | 1 | 19 min | 428 MB |
| GD_Loss_Tracker | 1 | 10 min | 2.05 GB |
| Hybrid_Tracer | 1 | 8 min | 1.85 GB |
| GD_Detector | 1 | 4 min | 342 MB |
| Hybrid_Visualizer | 1 | 2 min | 1.22 GB |
| OrthoFilter_LB | 1 | 2 min | 368 MB |
| OrthoFilter_Mono | 1 | 72 s | 412 MB |
| TreeTopology_Summarizer | 1 | 57 s | 352 MB |
| Tree_Comparator species_rf (mode1)* | 1 | 51 s | 295 MB |
| GD_Detector | 8 | 48 s | 363 MB |
| PhyloTree_CollapseExpand | 1 | 46 s | 216 MB |
| PhyloSupport_Scaler | 1 | 39 s | 197 MB |
| BranchLength_NumericConverter | 1 | 38 s | 196 MB |
| Tree_Comparator species_rf (mode2)* | 1 | 32 s | 295 MB |
| GD_Visualizer | 1 | 16 s | 1.38 GB |
| GD_Loss_Visualizer | 1 | 12 s | 2.05 GB |

\* Measured at 9658f57c as `SpeciesCluster_Distance` (renamed `Tree_Comparator`; `results.tsv` keeps the old name).

### Phylo_Rooter: 1 vs 8 threads (wall time)

| Trees | 10 tips (1 / 8) | 50 tips (1 / 8) | 200 tips (1 / 8) | 1000 tips (1 / 8) | 2000 tips (1 / 8) |
|---|---|---|---|---|---|
| 10 | 4 s / 4 s | 7 s / 4 s | 45 s / 12 s | 44 min / 8 min | 57 min / 18 min |
| 50 | 5 s / 4 s | 19 s / 6 s | 4 min / 26 s | 119 min / 17 min | > 3 h (limit) / 2.1 h |
| 100 | 6 s / 4 s | 34 s / 7 s | 13 min / 92 s | > 3 h (limit) / 40 min | > 3 h (limit) / > 3 h (limit) |
| 200 | 7 s / 4 s | 55 s / 8 s | 13 min / 84 s | > 3 h (limit) / 84 min | > 3 h (limit) / > 3 h (limit) |

### GD_Detector: 1 vs 8 threads (wall time)

| Trees | 10 tips (1 / 8) | 50 tips (1 / 8) | 200 tips (1 / 8) | 1000 tips (1 / 8) | 2000 tips (1 / 8) |
|---|---|---|---|---|---|
| 10 | 4 s / 5 s | 4 s / 3 s | 5 s / 3 s | 8 s / 5 s | 15 s / 6 s |
| 50 | 4 s / 4 s | 5 s / 4 s | 9 s / 4 s | 30 s / 7 s | 63 s / 17 s |
| 100 | 5 s / 4 s | 6 s / 4 s | 9 s / 5 s | 60 s / 12 s | 2 min / 19 s |
| 200 | 5 s / 4 s | 8 s / 4 s | 16 s / 7 s | 2 min / 32 s | 4 min / 48 s |


## Columns of results.tsv

`command` (`SpeciesCluster_Distance` = `Tree_Comparator --metric species_rf`, measured under its old name), `variant` (its mode), `n_trees`, `tips` (per tree),
`n_species`, `threads`, `wall_s`, `max_rss_mb`, `exit_code`, `status` (ok / failed /
timeout), `cpus` (taskset list), `load1_before`, `load1_after`.
