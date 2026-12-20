# Example Data

This directory contains runnable inputs and expected results for the 18 commands. The full suite runs 24 steps, including the five-family integrated example. Its tiny sample illustrates untestable directions and insufficient origin evidence.
Keep the whole example directory together. Several numbered examples share inputs.
For guided runs with interpretation, see [Four worked examples](../docs/workflows.rst).

## Quick Start

Run the full example suite from the repository root:

```bash
bash example_data/run_all_examples.sh
```

The script writes timestamped outputs under `example_data/_example_runs/`. Those
runtime outputs are local artifacts and are excluded from version control. Each step uses a fresh folder and writes its logs under `logs/<step>/`. Use `python example_data/compare_example_outputs.py RUN_DIR` to compare your run with the supplied reference tables. The unified HyDe matrix is stored as compressed CSV and checked after decompression.

**Download only the integrated example**

```bash
git clone --filter=blob:none --sparse --depth 1 https://github.com/YiyongZhao/PhyloTracer.git
cd PhyloTracer
git sparse-checkout set phylotracer example_data/15_Hybrid_Tracer
python -m pip install ".[viz]"
```

Run the integrated example in the main README. Use `git sparse-checkout disable` before running the full suite. To rerun an individual command, choose a fresh output folder with `--output_dir`.

## Running Individual Examples

Use paths relative to the repository root so the commands work on any machine.
`12_GD_Loss_Tracker/gd_loss_tracker/` and `13_GD_Loss_Visualizer/` separate
`parsimony/` and `accumulate/` outputs so the two node-counting modes can be
compared directly.

### 01. `Phylo_Rooter`

```bash
python -m phylotracer.Phylo_Tracer Phylo_Rooter \
  --input_GF_list example_data/01_Phylo_Rooter/GF_ID2path.imap \
  --input_imap example_data/01_Phylo_Rooter/gene2sps.imap \
  --input_sps_tree example_data/01_Phylo_Rooter/sptree.nwk
```

### 02. `Tree_Comparator`

```bash
python -m phylotracer.Phylo_Tracer Tree_Comparator \
  --mode 1 \
  --input_GF_list example_data/02_Tree_Comparator/GF_ID2path.imap \
  --input_imap example_data/02_Tree_Comparator/gene2sps.imap \
  --output_dir demo/02-mode1
```

```bash
python -m phylotracer.Phylo_Tracer Tree_Comparator \
  --mode 2 \
  --input_GF_list example_data/02_Tree_Comparator/GF_ID2path.imap \
  --input_imap example_data/02_Tree_Comparator/gene2sps.imap \
  --input_sps_tree example_data/02_Tree_Comparator/sptree.nwk \
  --output_dir demo/02-mode2
```

The gene trees are the rooted trees of example 01 (`01_Phylo_Rooter/rooted_trees`): `species_rf`
compares rooted clusters and skips unrooted trees. The reference outputs are `tree_comparator_mode1.tsv`
and `tree_comparator_mode2.tsv` (default `--metric species_rf`). Add `--metric mulrf` for RF / MulRF on gene copies (see the README section `Tree_Comparator`).

### 03-18. Remaining Modules

Examples 03-14 read the gene trees in `30sp_100_strict/rooted_trees`. These are fixed inputs rooted by an
earlier PhyloTracer version, not the reference output of example 01: the root split differs in 9 of the 100
trees (labels and number formats differ in all files). The examples check each command on fixed input; they do
not depend on the current rooting.

For the remaining examples, use `example_data/run_all_examples.sh` as the
canonical reference. It provides portable commands for:

- `PhyloTree_CollapseExpand`
- `PhyloSupport_Scaler`
- `BranchLength_NumericConverter`
- `OrthoFilter_LB`
- `OrthoFilter_Mono`
- `TreeTopology_Summarizer`
- `Tree_Visualizer`
- `GD_Detector`
- `GD_Visualizer`
- `GD_Loss_Tracker`
- `GD_Loss_Visualizer`
- `Ortho_Retriever`
  Supports default ortholog splitting, optional synteny refinement, and optional strict outgroup attachment via `--add_outgroup`. When enabled, the run also produces `ortholog_outgroup_report.tsv`.
- `Hybrid_Tracer`
- `Hybrid_Visualizer`
- `HaploFinder`
- `Hybrid_Event`
  200 gene families (IQ-TREE trees, rooted on species O by the command) of one simulated replicate of an
  allopolyploid `Ha` (parents `P1a` x `P2a`, outgroup `E`); reference outputs in `18_Hybrid_Event/hybrid_event`.

## Notes

- Some example directories include generated outputs for demonstration.
- Large temporary outputs should be written to `example_data/_example_runs/`.
- If you want a clean rerun, delete or archive previous output directories first.
