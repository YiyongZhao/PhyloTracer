# Example Data

This directory contains inputs and reference results for 17 commands. The complete suite runs 21 steps, including a five-family example of grouped HyDe tests.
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
git clone --branch v1.1.2 --filter=blob:none --sparse --depth 1 https://github.com/YiyongZhao/PhyloTracer.git
cd PhyloTracer
git sparse-checkout set phylotracer example_data/15_Hybrid_Tracer
python -m pip install ".[viz]"
```

Run the integrated example in the main README. Use `git sparse-checkout disable` before running the full suite. To rerun an individual command, choose a fresh output folder with `--output_dir`.

## Choosing the peanut heatmap input

For the three-candidate peanut example in the README, use `demo/15/hyde_out.txt`
from the ordinary screen at `--mrca_node ard,ari --outgroup_species MED`.
The full example script runs the ordinary screen across nodes. Its separate
`16_Hybrid_Visualizer/hyde_out.txt` fixture has one row per candidate and
produces `ard.png` and `ari.png`. The `arh` row in that fixture has an
invalid Z-score and a negative γ.

## Running Individual Examples

Use paths relative to the repository root so the commands work on any machine.
The loss examples use `parsimony/` for both the tracker and the visualizer.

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

### 03–17. Remaining modules

The downstream examples use fixed trees in `30sp_100_strict/rooted_trees`. Use the supplied files for a reproducible check of each command.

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
## Notes

- Some example directories include generated outputs for demonstration.
- Large temporary outputs should be written to `example_data/_example_runs/`.
- If you want a clean rerun, delete or archive previous output directories first.
