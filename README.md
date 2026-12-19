<img src="logo/PhyloTracer_logo.png" width="92" alt="PhyloTracer logo">

# PhyloTracer

**Gene tree analysis for comparative genomics**

![Version 1.1.1](https://img.shields.io/badge/Version-1.1.1-146B74)
![Python 3.12](https://img.shields.io/badge/Python-3.12-316998)
![MIT license](https://img.shields.io/badge/License-MIT-465873)

PhyloTracer connects the history of a gene family to the genes, species and chromosomes behind it. Its 18 commands accept individual family trees or collections of thousands of trees.

**Start with your question**

- **Where is the root?** Root each family and inspect the evidence for the chosen edge.
- **Which genes belong together?** Check unusual branches, then extract candidate single-copy groups.
- **Where did copies arise or disappear?** Map duplications to the species tree and follow the two daughter lineages.
- **Do the data support a proposed hybrid origin?** Compare site patterns, gene-tree models and chromosome positions for the same proposed relatives.

Each example below starts in the source directory. The numbers on the examples match the folders in `example_data/`. Run only the steps relevant to your question. When a plot needs an earlier result, the command names the exact file.

## Install and check the version

Use the complete source tree to keep the software and examples together. Run these commands in Bash on Linux or macOS. If you already extracted the full v1.1.1 source archive, open its top-level directory and start at `conda create`.

```bash
git clone --branch v1.1.1 --depth 1 https://github.com/YiyongZhao/PhyloTracer.git
cd PhyloTracer
conda create -n phylotracer python=3.12 -y
conda activate phylotracer
python -m pip install ".[viz]"
PhyloTracer --version
```

Expected output is `PhyloTracer 1.1.1`. The `viz` extra installs PyQt5 for tree figures. For tables and Newick output alone, use `python -m pip install .` instead. On a Linux server without a display, set `export QT_QPA_PLATFORM=offscreen` before plotting.

**Without Conda** · Use a Python 3.12 virtual environment in the source directory.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install ".[viz]"
PhyloTracer --version
```

**With Docker** · Build from the same checkout. Mount the complete directory to preserve relative paths.

```bash
docker build -t phylotracer:1.1.1 .
docker run --rm -v "$PWD":/data phylotracer:1.1.1 --version
```

## First analysis

**Root 100 example gene trees.** Run the following block from the directory containing `pyproject.toml`. Start with a new directory named `demo`. This command saves the console log to disk and the exit code in a shell variable.

```bash
mkdir -p demo
ex=example_data/01_Phylo_Rooter
PhyloTracer Phylo_Rooter \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --output_dir demo/01 > demo/01.log 2>&1
run_status=$?
echo "Exit code $run_status"
tail -n 3 demo/01.log
head -n 4 demo/01/root_basis.tsv | cut -f1-3
```

The last log message should include the following text.

```text
Skipped trees: 0 of 100 listed gene trees.
```

In the bundled run, 93 families used an outgroup edge and 7 used the empirical Bayes score. These counts describe how the roots were selected. They do not establish which roots are biologically correct.

**Read one result.** The first three fields of `root_basis.tsv` identify the family, the rooting rule and the outgroup layer.

```text
tree_id        root_basis   outgroup_layer
OG0000622_254  ebc          1
OG0000629_253  ebc          1
OG0000630_253  outgroup     1
```

**Keep three records**

- `demo/01.log` contains the console output captured by shell redirection. Choose a different log name for each run.
- `demo/01/run_info.json` records the command, version, input hashes, environment, status and counts. It is written after the input checks pass.
- `demo/01/skipped_trees.tsv` lists the tree ID, path, processing stage, category and reason. A header alone means no trees were skipped.

Use a new output directory for each analysis. If an input check fails in an existing folder, a previous run record can still be there.

## Prepare your own data

**1. Give each family a unique ID.** Use tab-separated, headerless mapping files. The first column identifies the record. Paths in a tree list are relative to the location of the list itself.

`GF_ID2path.imap` · Family ID followed by the Newick file path.

```text
OG001	trees/OG001.nwk
OG002	trees/OG002.nwk
```

**2. Map each gene to exactly one species.** Match the leaf names in the gene tree exactly, including case. Different genes may map to the same species.

`gene2sps.imap` · Gene ID followed by species code.

```text
A_1	A
A_2	A
B_1	B
B_2	B
C_1	C
O_1	O
```

**3. Check the two levels of the tree.** These short examples illustrate names and topology. Use the bundled data for the executable commands.

Gene tree · `trees/OG001.nwk`

```text
(O_1,(C_1,((A_1,B_1)98,(A_2,B_2)94)96)99);
```

Rooted species tree · `sptree.nwk`

```text
(O,(C,(A,B)));
```

The two daughters of the node labelled 96 both contain A and B. Their shared species are {A, B}. The most recent common ancestor (MRCA) of A and B is where the duplication candidate maps on the species tree. The labels 98 and 94 describe support for the daughter branches.

**4. Match any extra files by ID.** Each line below illustrates one record in a separate file.

- `--input_Seq_GF_list` takes a family ID and a nucleotide alignment path, for example `OG001    alignments/OG001.fas`. Match the tree list's family IDs and the genes in each alignment.
- `--input_gene_length` takes a gene ID and its length, for example `A_1    1230`. Use a consistent length unit.
- `--input_taxa` takes a gene ID and a clade label, for example `A_1    clade_AB`. It uses gene IDs in the first column.
- `--gene_categories` takes one or more gene-to-label files. The order of the files sets the annotation order.
- `--heatmap_matrix` takes gene IDs in the first column and numeric sample values in the remaining columns. Use a header with sample names.
- `--input_synteny_blocks` and `--micro_synteny` accept gene pairs from MCScanX, JCVI or WGDI, or a plain list of gene pairs. Use the gene IDs found in the trees.

**5. Check the tree conventions before interpreting counts.**

- Use a rooted, bifurcating species tree for reconciliation and reference-guided rooting. A gene tree with more than two root children is treated as unrooted by commands requiring a root.
- Keep gene names free of whitespace and Newick delimiters. Avoid species names like `S12` that can collide with numbered internal nodes.
- Use percentages for support thresholds. The shared support check treats a cutoff strictly between 0 and 1 as a fraction (0.5 means 50%), but exactly 1 means 1%. The program infers the input scale per tree from non-root internal labels. Any value above 1 signals a 0–100 scale. For a double label such as `80/95`, it reads the first value. Keep the original trees if both measures matter.
- On a partially labelled tree, an unlabelled internal branch has unknown support and fails a positive support check. If the tree has no numeric support labels at all, the parser keeps its default of 1.0 on the unit scale. Such branches can pass a threshold even though their support was never measured.
- Keep a numbered tree with the results from the same run. An internal label such as `S6` can refer to a different lineage on another tree.

## Shared command options

- `--output_dir DIR` writes files directly into DIR. Without it, each command uses its own default folder under the current directory.
- `--threads N` sets the worker count where supported. The default is 1. Keep related families together in a rooting run so that the model sees the same training data.
- `--skip_trees_with_unmapped_genes` excludes the entire affected tree in commands that read a family list and gene map. Without it, unmapped genes stop the run before analysis.
- Give `--skip_trees_with_errors` only if you intend to accept unexpected per-tree errors with exit code 0. Review every error before using partial results. The option exists for the commands `PhyloTree_CollapseExpand`, `PhyloSupport_Scaler`, `BranchLength_NumericConverter`, `Phylo_Rooter`, `Tree_Comparator`, `OrthoFilter_LB`, `OrthoFilter_Mono`, `GD_Detector` and `GD_Loss_Tracker`.

Use `PhyloTracer --help` to list commands and `PhyloTracer GD_Detector --help` to inspect one parser. The examples use separate directories under `demo/`. If you have already run the first analysis, keep its outputs and continue with the next task.

## Rooting and tree comparison

### Phylo_Rooter

**01 · Which edge should be the root?**

**How it works**

A separating edge for the reference outgroup provides a direct root. For other families, the empirical Bayes method (EBc) scores candidate edges using duplication–loss reconciliation and variation in root-to-tip distances. It learns rates and weights from the current collection. With fewer than 20 clean root-level outgroup families, the program falls back to outgroup rules.

Supply comparable branch lengths across families. In a tree without lengths, the clock term reflects node depth. Small or single-species families may retain the input root or use a midpoint. Inspect the recorded rule before using them.

**Command** · The first analysis above is the complete rooting example. To run the same analysis on your own files, use a separate folder.

```bash
PhyloTracer Phylo_Rooter \
  --input_GF_list GF_ID2path.imap \
  --input_imap gene2sps.imap \
  --input_sps_tree sptree.nwk \
  --output_dir my_roots
```

**Read the output**

Each `<family_ID>.nwk` is a rooted tree. Open `root_basis.tsv` for the rule used per family and `stat_matrix.csv` for `root_method`, `score_gap` and `ambiguous`.

**Check** · Compare score gaps within the same fit. A small gap means two placements scored similarly. Keep the same family set when testing a different input order.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_sps_tree` · Reference species tree in Newick format.

**Options and defaults**

- `--outgroup` · Override the reference outgroup with a file of species codes, one per line.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory.

---

### Tree_Comparator

**02 · How far apart are two topologies?**

**How it works**

Mode 1 compares all pairs of gene trees. Mode 2 compares each family with the species tree. With `species_rf`, both trees are restricted to the shared species. Each nontrivial rooted cluster counts once. The distance is the number of clusters present in just one of the trees.

**Worked calculation** · If the trees contain 8 and 10 clusters and share 7, their distance is (8 − 7) + (10 − 7) = 4. The normalized distance is 4 / 18 = 0.222. Use `mulrf` when copy structure matters. Under that metric a duplication alone can increase the distance.

```bash
ex=example_data/02_Tree_Comparator
PhyloTracer Tree_Comparator \
  --mode 2 \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --output_dir demo/02
```

**Read the output**

Open `tree_comparator_mode2.tsv` or `tree_comparator_mode1.tsv`. Read `shared_species_count`, `distance`, `maximum_distance` and `normalized_distance` together.

**Check** · In the example, OG0004492_64 has 30 shared species and a distance of 0 out of 56. When the maximum is zero, the normalized value is `NA`. Check the denominator before comparing families.

**Required inputs**

- `--mode` · Use 1 for all pairs of gene trees or 2 for each gene tree against a reference.
- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--input_sps_tree` · Required in mode 2. Use the reference tree whose tips match the species map.
- `--metric` · Use `species_rf` (default) for rooted species clusters or `mulrf` for gene copies.
- `--rooted` · Compare rooted clusters for `mulrf`. By default it uses unrooted splits.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/02/`.

---

## Tree preparation

### PhyloTree_CollapseExpand

**03 · Which branches have too little support?**

**How it works**

Collapse weak internal branches into polytomies while preserving root-to-tip distances. The two immediate children of a bifurcating root are protected. For other internal branches, a support of 50 passes a cutoff of 50, and unknown support fails a positive cutoff.

```bash
ex=example_data/03_PhyloTree_CollapseExpand
PhyloTracer PhyloTree_CollapseExpand \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --support_value 50 \
  --output_dir demo/03
```

**Read the output**

Each `<family_ID>.nwk` preserves the tips and may contain multifurcations. Check the branching pattern around a collapsed edge.

**Check** · Resolving a polytomy inserts arbitrary splits. Their zero supports distinguish these edges from supported relationships. Keep the original input for named internal nodes.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.

**Options and defaults**

- `--support_value` · Collapse internal branches below this percentage. Default 50. Equality retains the branch.
- `--revert` · Resolve polytomies into an arbitrary binary order after collapsing. Inserted branches have length and support zero.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/03/`.

---

### PhyloSupport_Scaler

**04 · How can I put support labels on one scale?**

**How it works**

Convert the numerical support scale between 0–1 and 0–100. For example, 0.95 on a unit scale becomes 95 on a percentage scale.

```bash
ex=example_data/04_PhyloSupport_Scaler
PhyloTracer PhyloSupport_Scaler \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --scale_to 100 \
  --output_dir demo/04
```

**Read the output**

Inspect the internal support labels in `<family_ID>.nwk`. Keep the method that produced the labels in your analysis notes.

**Check** · Scaling retains the original meaning of a support value. A posterior probability remains a posterior probability after conversion.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--scale_to` · Target scale, 1 or 100.

**Options and defaults**

- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/04/`.

---

### BranchLength_NumericConverter

**05 · How can I export branch lengths as decimals?**

**How it works**

Write branch lengths with fixed decimal precision. At seven decimal places, `1.23e-05` becomes `0.0000123`.

```bash
ex=example_data/05_BranchLength_NumericConverter
PhyloTracer BranchLength_NumericConverter \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --output_dir demo/05
```

**Read the output**

Open `<family_ID>.nwk` and check the shortest nonzero branches before passing the tree to another program.

**Check** · A value smaller than half the last decimal place rounds to zero. Increasing precision preserves shorter branches.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.

**Options and defaults**

- `--decimal_place` · Digits after the decimal point. Default 10.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/05/`.

---

## Filtering and orthology

### OrthoFilter_LB

**06 · Which tips have unusually long branches?**

**How it works**

For each tip, let d be its distance from the root, m the tree mean and s the mean for its sister tips. RRBR = (d − m) / m. SRBR = (d − s) / s, with s bounded below by 0.1 × m. A sister comparison counts only when RRBR ≥ 0.25.

The program recalculates both ratios after each round of pruning until no further tips qualify. Use rooted trees with branch lengths. A very short sister can inflate SRBR.

```bash
ex=example_data/06_OrthoFilter_LB
PhyloTracer OrthoFilter_LB \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --rrbr_cutoff 5 \
  --srbr_cutoff 2.5 \
  --output_dir demo/06
```

**Read the output**

Use `delete_gene/` to inspect the gene IDs and both ratios. The corresponding Newick files are in `pruned_tree/`.

**Check** · A gene with RRBR = 0.97 and SRBR = 18.69 passes the default sister criterion alone. Inspect nearby branches and the alignment before treating it as contamination.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--rrbr_cutoff` · Excess distance relative to the tree mean. Default 5.
- `--srbr_cutoff` · Excess distance relative to the sister group. Default 2.5.
- `--lb_mode` · Require either criterion with `or` (default) or both with `and`.
- `--visual` · Write before-and-after tree PDFs. Requires the visualization dependencies.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/06/`.

---

### OrthoFilter_Mono

**07 · Which genes are nested inside another lineage?**

**How it works**

The nested method examines the sister group of a gene and the sister group of its parent. If both contain only the same other lineage, the enclosing split has adequate support and the reference tree rules out that nesting, the gene is removed. The test repeats after pruning.

```bash
ex=example_data/07_OrthoFilter_Mono
PhyloTracer OrthoFilter_Mono \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_taxa "$ex/Clade.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --output_dir demo/07
```

**Read the output**

Read `removed_flag` in each `delete_gene/` report. A reported cluster with flag 0 remains in `pruned_tree/`.

**Check** · Use independent lineage definitions and rooted trees. Incomplete lineage sorting, gene loss and hidden paralogy can all create unexpected placements.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_taxa` · Gene ID and independently defined lineage for every tip.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_sps_tree` · Reference species tree in Newick format.

**Options and defaults**

- `--method` · Use `nested` (default) for local nesting or `purity` for lineage composition.
- `--support_cutoff` · Minimum support for the enclosing split in nested mode. Default 70.
- `--remove_clusters` · Also remove qualifying nested groups of two or more genes. By default they are reported only.
- `--purity_cutoff` · Target proportion of the dominant lineage in purity mode. Default 0.95.
- `--max_remove_fraction` · Removal cap in purity mode, per lineage and across the tree. Default 0.5, with a minimum allowance of one tip.
- `--visual` · Write before-and-after tree PDFs. Requires the visualization dependencies.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/07/`.

---

### Ortho_Retriever

**14 · Which single-copy groups can I recover?**

**How it works**

When daughter clades share species, set aside the side with fewer species. For ties, keep the side with more genes, then the side with greater total gene length divided by its species count. If still tied, keep the side containing the lexicographically smallest original gene ID. Process the set-aside clades recursively. Each reported group contains at least two species.

Unrooted trees are midpoint-rooted here. An internal polytomy causes a skip. When using anchors, a group of n genes has n(n − 1)/2 possible pairs. A missing species-pair file reduces the supported fraction.

```bash
ex=example_data/14_Ortho_Retriever
PhyloTracer Ortho_Retriever \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_gene_length "$ex/gene2length.imap" \
  --output_dir demo/14
```

**Read the output**

`ortho_retriever_summary.txt` contains one Newick tree per group. `ortholog_trees.tsv` has one row per family with at least one retained group. Each populated OG column lists the ingroup gene IDs for that group, separated by commas. With `--add_outgroup`, check `ortholog_outgroup_report.tsv` for the added genes. With anchors, `ortholog_synteny_report.tsv` gives the support fraction.

**Check** · The standalone example yields 770 groups from 100 supplied families. Reciprocal loss can leave different paralogs in different species even when a group has one sequence per species.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_gene_length` · Gene ID and length. Supply lengths for all genes in the same unit.

**Options and defaults**

- `--input_synteny_blocks` · File of syntenic gene pairs or a directory of species-pair anchor files.
- `--synteny_threshold` · Minimum supported fraction of all cross-species pairs in a group. Default 0.2 with anchors. Requires `--input_synteny_blocks`.
- `--add_outgroup` · Attach eligible genes from a sister clade whose species do not overlap the ingroup.
- `--output_dir` · Write directly into the named directory. This example uses `demo/14/`.

---

**Worked workflow · Carry your new roots into ortholog retrieval**

The example above uses supplied trees. The following block instead uses the 100 trees you rooted in `demo/01`. It creates a new family list with paths relative to `demo/`. The length file matches the gene IDs in this example.

```bash
python - <<'PYTHON'
from pathlib import Path
out = Path("demo")
trees = sorted((out / "01").glob("*.nwk"))
assert len(trees) == 100, "Inspect demo/01/skipped_trees.tsv"
with (out / "rooted.tsv").open("w", encoding="utf-8") as f:
    for tree in trees:
        print(tree.stem, tree.relative_to(out), sep="\t", file=f)
PYTHON
PhyloTracer Ortho_Retriever \
  --input_GF_list demo/rooted.tsv \
  --input_imap example_data/01_Phylo_Rooter/gene2sps.imap \
  --input_gene_length example_data/14_Ortho_Retriever/gene2length.imap \
  --output_dir demo/from_roots
```

This chain returned 766 groups in the example run. The standalone example and the newly rooted collection use different tree inputs. To compare methods, give them the same rooted files.

## Topology and visualization

### TreeTopology_Summarizer

**08 · Which rooted topologies recur across families?**

**How it works**

Replace gene IDs with species names and count identical rooted topologies. For relative groups, start with the most complete remaining tree and assign compatible trees with Robinson–Foulds distance zero on shared species. Repeat with the next unassigned tree.

Supply rooted single-copy trees. Families containing a repeated species or only one species are skipped.

```bash
ex=example_data/08_TreeTopology_Summarizer
PhyloTracer TreeTopology_Summarizer \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --output_dir demo/08
```

**Read the output**

`absolute_topology.txt` and `relative_topology.txt` give counts and contributing tree IDs. The two `merge_*.pdf` files show the leading groups.

**Check** · The example includes 9,630 trees. Its most frequent absolute topology occurs 158 times. Relative groups depend on the choice of representative tree. Two members of a group can disagree with each other.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--visual_top` · Number of leading topologies to plot. Default 10.
- `--output_dir` · Write directly into the named directory. This example uses `demo/08/`.

---

### Tree_Visualizer

**09 · Where do gene annotations fall on the tree?**

**How it works**

Join each tip to its annotation layers by gene ID and draw the layers in input order. Numerical values are binned in steps of ten up to 100. Missing cells appear white. An optional duplication overlay applies the same overlap tests as GD_Detector.

```bash
ex=example_data/09_Tree_Visualizer
PhyloTracer Tree_Visualizer \
  --input_GF_list "$ex/GF_ID2path.visual20.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --gene_categories "$ex/Family.imap" "$ex/Order.imap" \
  --heatmap_matrix "$ex/heatmap_matrix.txt" \
  --keep_branch 1 \
  --output_dir demo/09
```

**Read the output**

Open one of the 20 family PDFs in `demo/09/`. Read the family and order columns from left to right, then inspect the sample values.

**Check** · A missing annotation can indicate an ID mismatch. Compare one labelled and one unlabelled gene with the source files. The plotting routine resolves polytomies for display. Treat any resulting extra splits as unresolved in the original tree.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--gene_categories` · One or more gene-to-label files in display order.
- `--keep_branch` · Tips align by default (0). Choose 1 to retain branch lengths.
- `--tree_style` · Choose `r` for rectangular (default) or `c` for circular.
- `--input_sps_tree` · Required for the duplication overlay. Match its leaf names to the gene map.
- `--heatmap_matrix` · Numeric matrix with gene IDs as row names.
- `--visual_gd` · Mark duplication candidates. Supply a bifurcating species tree.
- `--gd_support` · Minimum support at the duplication node. Default 50%.
- `--subclade_support` · Minimum support for each daughter. Default 0, which disables this check.
- `--dup_species_proportion` · Minimum shared species divided by all reference species below the mapped node. Default 0.
- `--dup_species_num` · Minimum number of species present in both daughters. Default 2.
- `--deepvar` · Maximum levels from the mapped node to the MRCA of shared species. Default 1.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/09/`.

---

## Gene duplication and loss

**Worked workflow · Follow one duplication from a tree to a figure**

Run the next four blocks in order. The detector and loss tracker each infer duplications from the trees. The two commands use the same support thresholds here. The visualizers take the numbered tree and outputs from their respective analyses.

### GD_Detector

**10 · Where did a gene family duplicate?**

**How it works**

At each bifurcation, compare the species sets L and R in the two daughters. Map the node to the MRCA of their union. Shared species provide evidence of duplication. Support, overlap and depth filters decide whether to retain the event. Nodes that map to a single species are excluded.

**Worked calculation** · Suppose L = {A, B, C} and R = {A, B}. The shared count is 2. If the mapped reference node contains four species, the overlap proportion is 2 / 4. If the MRCA of A and B lies one level below that node, the depth difference is 1.

**Read the copy patterns**

- `AABB` means both descendant lineages have evidence for both copies.
- `AXBB` means lineage A has evidence for only one copy.
- `AABX` means lineage B has evidence for only one copy.
- `Complex` covers other patterns.

A and B follow the order of the two children in the species-tree Newick. Read `single_copy_lineage` to identify the affected lineage. Relaxed mode accepts any represented species in a lineage. Strict mode also checks how deeply that representation is nested. Neither label establishes a whole-genome duplication.

```bash
ex=example_data/10_GD_Detector
PhyloTracer GD_Detector \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --subclade_support 50 \
  --gdtype_mode relaxed \
  --output_dir demo/10
```

**Read the output**

`gd_result_relaxed.txt` lists gene pairs. Count distinct events using `tree_ID` and `gd_id` together. `gd_type_relaxed.tsv` summarizes events by reference node. `numed_sptree.nwk` supplies the matching node labels. Strict mode writes the corresponding `strict` tables.

**Check** · With child support set to 50, the bundled run returns 234 candidate events. At S1, 36 events occur in 28 of 162 mapped clades. Use `GD_clades / NUM` for the fraction of clades with a duplication. This gives `GD_clade_ratio` = 28 / 162 ≈ 17.3 %. In contrast, `GD_ratio` counts events per mapped clade (36 / 162 ≈ 22.2 %). It can exceed 100 % when clades contain several events. Complementary loss can erase all overlap and leave a duplication undetected.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_sps_tree` · Reference species tree in Newick format.

**Options and defaults**

- `--gd_support` · Minimum support at the duplication node. Default 50%.
- `--subclade_support` · Minimum support for each daughter. Default 0, which disables this check.
- `--dup_species_proportion` · Minimum shared species divided by all reference species below the mapped node. Default 0.
- `--dup_species_num` · Minimum number of species present in both daughters. Default 2.
- `--deepvar` · Maximum levels from the mapped node to the MRCA of shared species. Default 1.
- `--gdtype_mode` · Choose `relaxed` (default) for presence or `strict` for an additional lineage-depth check.
- `--ils_check` · Add an incomplete lineage sorting (ILS) sensitivity annotation in relaxed mode only.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/10/`.

---

### GD_Visualizer

**11 · How are duplication types distributed across the reference tree?**

**How it works**

Group the event records by their mapped species-tree node and draw the type composition at each node. Repeated gene pairs from one duplication belong to the same event.

**Before running** · Run GD_Detector above to create `demo/10/`.

```bash
PhyloTracer GD_Visualizer \
  --input_sps_tree demo/10/numed_sptree.nwk \
  --gd_result demo/10/gd_result_relaxed.txt \
  --input_imap example_data/10_GD_Detector/gene2sps.imap \
  --output_dir demo/11
```

**Read the output**

Open `gd_visualizer.pdf` and match a node to the corresponding row of `gd_type_relaxed.tsv`.

**Check** · Node labels can change when a species tree is renumbered. Always use the numbered tree generated with the event table.

**Required inputs**

- `--input_sps_tree` · The matching `numed_sptree.nwk` from the detector run.
- `--gd_result` · The relaxed or strict event table from GD_Detector.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--output_dir` · Write directly into the named directory. This example uses `demo/11/`.
- `--output` · Legacy PDF filename. Use this or `--output_dir`, never both.

---

### GD_Loss_Tracker

**12 · Where does the evidence for a copy lineage disappear?**

**How it works**

For each duplication, trace membership in the two daughter lineages down the species tree. A descendant can represent two, one or zero daughter lineages. Count decreases either once on a shared ancestral branch or along every affected species path.

**Read a path** · A path 2 → 1 → 0 has two successive decreases. A path 2 → 0 has one. Both can end with the same terminal label `2_0`. Inspect `Species in family` before attributing total absence to gene loss. Assembly, annotation and sampling gaps can produce the same observation.

```bash
ex=example_data/12_GD_Loss_Tracker
PhyloTracer GD_Loss_Tracker \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --input_imap "$ex/gene2sps.imap" \
  --subclade_support 50 \
  --node_count_mode parsimony \
  --output_dir demo/12
```

**Read the output**

`gd_loss.csv` records terminal states. `gd_loss_events.tsv` locates inferred transitions. `gd_loss_node_summary.tsv` gives counts for the selected mode. Keep all three files with `numed_sptree.nwk`.

**Check** · If two sisters share a decrease on their ancestral branch, parsimony can count it once and accumulation can count it twice. The event concerns representation of the two lineages. Additional copies within one lineage do not restore the other.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_sps_tree` · Reference species tree in Newick format.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--target_species` · Restrict reported paths to this species. Repeat for additional species.
- `--gd_node` · Select duplications originating at the MRCA of two species, e.g. `A,B`. Repeat for additional origins.
- `--include_unobserved_species` · Include species missing from the entire family by default. Use `--no-include_unobserved_species` to mark their final loss state as NA.
- `--node_count_mode` · Choose `parsimony` (default) for shared transitions or `accumulate` for counts along each path.
- `--parsimony_min_support_species` · Minimum affected species for an internal parsimony assignment. Default 2. Terminal assignments are exempt.
- `--gd_support` · Minimum support at the duplication node. Default 50%.
- `--subclade_support` · Minimum support for each daughter. Default 0, which disables this check.
- `--dup_species_proportion` · Minimum shared species divided by all reference species below the mapped node. Default 0.
- `--dup_species_num` · Minimum number of species present in both daughters. Default 2.
- `--deepvar` · Maximum levels from the mapped node to the MRCA of shared species. Default 1.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/12/`.

---

### GD_Loss_Visualizer

**13 · Which branches carry the inferred decreases?**

**How it works**

Draw the tracker counts on its numbered reference tree. The visualizer first looks for the node summary beside `gd_loss.csv` and can reconstruct counts from the event table if the summary is absent.

**Before running** · Run GD_Loss_Tracker above to create `demo/12/`.

```bash
PhyloTracer GD_Loss_Visualizer \
  --gd_loss_result demo/12/gd_loss.csv \
  --input_sps_tree demo/12/numed_sptree.nwk \
  --output_dir demo/13
```

**Read the output**

Open `gd_loss_visualizer.pdf` and compare the plotted counts with `gd_loss_node_summary.tsv`.

**Check** · Keep the output directory together. The terminal states alone cannot reconstruct all branch assignments. Record the counting mode in the figure legend.

**Required inputs**

- `--gd_loss_result` · The `gd_loss.csv` file from GD_Loss_Tracker.
- `--input_sps_tree` · The numbered reference from the same tracker run.

**Options and defaults**

- `--output_dir` · Write directly into the named directory. This example uses `demo/13/`.
- `--output` · Legacy PDF filename. Use this or `--output_dir`, never both.

---

## Hybridization and polyploid origins

**Choose the evidence for your question**

- **Hybrid_Tracer** asks whether site patterns in duplication-derived alignments support a particular ordering of species.
- **Hybrid_Visualizer** shows the tested configurations on a species tree.
- **Hybrid_Event** compares origin models for one proposed polyploid and two supplied parental relatives.
- **HaploFinder** places gene-pair relationships on chromosomes and can assign genes to candidate subgenomes.

These analyses can reuse the same genes. Agreement between them does not imply statistically independent evidence. The worked examples use different input collections. Keep the hybrid, relatives and outgroup consistent when combining evidence in a study.

### Hybrid_Tracer

**15 · Which species triplets show a site-pattern signal?**

**How it works**

First map gene duplications to the reference tree. A node needs at least 10 relaxed AABB, AXBB or AABX events in total. At least 10% of those events must be AXBB or AABX. This screen also applies when you specify a node.

For eligible events, extract candidate single-copy sets from the daughter clades and seek an outgroup gene. Group events by outgroup and batch, remove duplicate gene columns and apply the occupancy rule. Concatenate retained nucleotide alignments and test ordered triplets with HyDe. Benjamini-Hochberg correction covers all tests of the run, including batches created with `--split_groups`. To enter `hyde_filtered_out.txt`, a test must pass the correction at q = 0.05, have 0 < γ < 1 and have a Z-score that is neither NaN nor the HyDe error code ±99999.9.

**Choosing the outgroup** · By default, the program searches sister-branch species in order of topological distance and uses the first available outgroup gene for each event. For a chosen node, `--mrca_node ard,ari --outgroup_species MED` fixes the comparison. Changing the outgroup can change the contributing families. Compare the retained genes as well as the estimates.

```bash
ex=example_data/15_Hybrid_Tracer
PhyloTracer Hybrid_Tracer \
  --input_GF_list "$ex/gf.txt" \
  --input_Seq_GF_list "$ex/gf_aln.txt" \
  --input_sps_tree "$ex/sptree.nwk" \
  --input_imap "$ex/gene2sps.imap" \
  --output_dir demo/15
```

**Read the output**

Start with `hyde_summary.txt`. The `note` column explains why a node received no tests. Compare `hyde_out.txt` with `hyde_filtered_out.txt`. Trace contributing genes through `hyde_gene_matrices_unified.csv` and `hyde_event_assignments.tsv`.

**Check** · The five example families yield 348 candidate events at four processed nodes. Only S13 produces tests. Three configurations are tested and one passes the filter. A completed run with no skipped trees can still contain untested nodes.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_Seq_GF_list` · Family ID and aligned nucleotide FASTA path for every listed tree.
- `--input_sps_tree` · Reference species tree in Newick format.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--mrca_node` · Choose one focal node by two species codes separated by a comma without spaces.
- `--outgroup_species` · Specify an external species for a chosen focal node. Requires `--mrca_node`.
- `--gd_support` · Minimum support at the duplication node. Default 50%.
- `--subclade_support` · Minimum support for each daughter. Default 0, which disables this check.
- `--dup_species_proportion` · Minimum shared species divided by all reference species below the mapped node. Default 0.
- `--dup_species_num` · Minimum number of species present in both daughters. Default 2.
- `--deepvar` · Maximum levels from the mapped node to the MRCA of shared species. Default 1.
- `--split_groups` · Number of event batches. Default 1. Batches can share families and sequences.
- `--output_dir` · Write directly into the named directory. This example uses `demo/15/`.

**Example output from the bundled run**

```text
Node   Events   Tests   Retained
S14        47       0          0
S13       272       3          1
S15        19       0          0
S25        10       0          0
```

**Why does the log say “HyDe not run”?** A column must cover at least the larger of four and the number of focal species plus one, capped at the number of matrix rows. In the example, no column for S14 spans its seven required species.

Consider four focal species with an outgroup O. One daughter supplies {P1, H1, H2, O}, the other {H1, H2, P2, O}. Neither column covers all five rows. With complete coverage and usable alignments, four focal species allow 12 configurations (four sets of three species × three choices of H). H1 and H2 remain separate species. The program does not estimate a single γ for a pooled hybrid clade.

**Interpreting γ** · Preserve the order P1, H, P2. The retained example has P1 = ard, H = arh, P2 = ari and γ ≈ 0.165. The corresponding value for the reversed parental order is complementary. A fitted mixing weight alone cannot identify a parent or establish hybrid origin.

**Known limits** · If H is the only species in both daughters, the default two-species overlap threshold excludes that duplication. Lowering the threshold can retain more events while admitting other histories. A signal is not evidence of hybrid origin on its own.

**Simulation check** · In a pre-registered simulation (1,000 families, base condition), applying the current correction to the raw tests yielded signals in 17/50 replicates without allopolyploid origin and 17/20 with it. Some replicates in the first group included introgression, so 17/50 does not estimate a false-positive rate under a strict no-gene-flow model.

The pre-registered Bonferroni analysis of the same data yielded 22/50 = 0.44 (95 % interval 0.300-0.587) and 17/20 = 0.85 (0.621-0.968), respectively. These frequencies describe the simulated scenarios. They do not give the probability of hybrid origin for a particular lineage.

---

### Hybrid_Visualizer

**16 · Which tested combinations contribute to the heatmap?**

**How it works**

Group HyDe results by candidate hybrid species and place the parental pairs in species-tree order. The program uses 1 − γ when it reverses the parental order. It omits rows with missing or nonnumeric P values, γ outside the open interval (0, 1), or the HyDe error code |Z| = 99999.9.

**Before running** · Run Hybrid_Tracer above. This example reuses its unfiltered output and the matching species tree.

```bash
PhyloTracer Hybrid_Visualizer \
  --hyde_out demo/15/hyde_out.txt \
  --input_sps_tree example_data/15_Hybrid_Tracer/sptree.nwk \
  --output_dir demo/16
```

**Read the output**

The three tests in `demo/15/hyde_out.txt` produce two plots, `ard.png` and `arh.png`. The test with `ari` as the candidate hybrid has an invalid Z-score and a negative γ. Only `arh` passes the significance filter.

**Check** · The plot can show configurations that failed the significance filter. A blank cell can reflect an untested combination or an unusable estimate. The node view summarizes species-level tests. It does not test a clade for hybrid origin.

**Required inputs**

- `--hyde_out` · Use `hyde_out.txt` for eligible estimates regardless of significance or `hyde_filtered_out.txt` for retained signals only.
- `--input_sps_tree` · Reference species tree in Newick format.

**Options and defaults**

- `--node` · Pool eligible records across candidate hybrid species within each clade. Each parental pair is summarized by its record count and mean γ. The default view separates hybrid species.
- `--output_dir` · Write directly into the named directory. This example uses `demo/16/`.

---

### Hybrid_Event

**18 · Which origin models fit a proposed polyploid?**

**How it works**

Each eligible family supplies rooted five-gene trees containing two genes from H, one from each proposed parent and one from the outgroup E. Each family has total weight one, divided among its quintets. The method fits 11 base hypotheses under the multispecies coalescent by maximum composite likelihood.

**Four classes of origin**

- `allopolyploid_P1xP2` · Each sampled parental lineage contributes a copy.
- `one_parent_unsampled` · One contributor is unsampled or represented by an ancestral stem.
- `autopolyploid` · The duplication occurs on the focal lineage after divergence.
- `no_hybrid_specific_event` · A shared older duplication history explains the copies.

At fixed fitted parameters, the method counts how often each model ranks first in family or block resamples. It takes the leading hypotheses until support reaches at least 95%. If the set spans classes, the call is `undetermined`.

```bash
ex=example_data/18_Hybrid_Event
PhyloTracer Hybrid_Event \
  --input_GF_list "$ex/gf.txt" \
  --input_imap "$ex/gene2sps.imap" \
  --hybrid Ha \
  --parents P1a P2a \
  --outgroup_species E \
  --root_species O \
  --threads 4 \
  --output_dir demo/18
```

**Read the output**

Read `hybrid_event_call.txt` first. Check `families_used` and `resampling_units`. The program warns that calls based on fewer than 20 resampling units are unreliable. Compare model fits in `hybrid_event_hypotheses.tsv`. For each family, `hybrid_event_families.tsv` gives its status, quintet count and resampling unit.

**Check** · The example uses 200 families, 200 resampling units and 500 resamples. Its call is `allopolyploid_P1xP2`. E supplies the outgroup gene in the quintet. O orients the input trees. The analysis assumes that you supplied H and both proposed parents.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--hybrid` · Code of the proposed polyploid H.
- `--parents` · Exactly two candidate species codes separated by a space, e.g. `P1a P2a`.
- `--outgroup_species` · Species E outside H and both parental lineages. It contributes one gene to each quintet.

**Options and defaults**

- `--root_species` · Reroot each family on this species. Its genes must form one clade. By default the input roots are retained.
- `--subgenome_labels` · Map hybrid genes to two distinct labels. Only pairs with different labels contribute.
- `--gene_blocks` · Map gene IDs to blocks for resampling. The first H gene in sorted ID order assigns the family to a block. With `--subgenome_labels`, only labelled H genes enter this ordering. Families missing that mapping form separate units. If none maps, the run stops.
- `--max_copies` · Maximum genes for each of H, P1, P2 and E per family. Default 4.
- `--n_boot` · Number of bootstrap resamples. Default 500.
- `--seed` · Seed for resampling. Default 1.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Write directly into the named directory. This example uses `demo/18/`.

**If only one parent is known** · A second candidate is still required. The unsampled-parent class describes a possible history. It cannot discover the missing species. An old duplication followed by losses in the sampled parents can generate the same distribution as an unsampled parent attached at that point. Preserve an unresolved result when the data cannot separate the alternatives.

---

### HaploFinder

**17 · Where do gene-tree relationships change along a chromosome?**

**How it works**

Use the common ancestor of each eligible pair to distinguish speciation and duplication. Project the pairs onto chromosomes using collinear coverage. Scan supported chromosome pairs for runs whose colour conflicts with the expected projection. The main analysis and both microsynteny comparisons use the same structurally eligible trees.

**Prepare positions.** Supply a six-column WGDI-style gene table for each species. The columns are chromosome, gene ID, start, end, strand and gene order. A raw GFF3 file has a different layout.

```text
chr01	A_1	20298	26071	+	1
chr01	A_2	32210	34009	-	2
```

The matching lens file gives the chromosome and its gene count. For a chromosome with only these two genes the line is as follows.

```text
chr01	2
```

Use the same assembly for both files. Only listed chromosomes contribute to the projection.

```bash
ex=example_data/17_Haplofinder
PhyloTracer HaploFinder \
  --input_GF_list "$ex/gf.txt" \
  --input_imap "$ex/gene2sps.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --species_a ard \
  --species_b arh \
  --species_a_gff "$ex/ard.gff" \
  --species_b_gff "$ex/arh.gff" \
  --species_a_lens "$ex/ard.lens" \
  --species_b_lens "$ex/arh.lens" \
  --output_dir demo/17
```

**Read the output**

Start with `haplofinder_output.tsv`. The bundled run reports 501 pairs. `Raw_pair_color` records the gene-tree classification. `Pair_color` gives the plotted colour after chromosome projection. The dot plot is available as `haplofinder_pairs_dotplot.pdf` and `haplofinder_pairs_dotplot.png`.

**Check** · A red raw pair has a supported speciation relationship. A blue raw pair has a duplication relationship. Inspect `Projection_type` and `Gene_conversion_zone` before interpreting a run. Several pairs can come from one family. Confirm proposed exchange regions with independent evidence.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_sps_tree` · Reference species tree in Newick format.
- `--species_a` · Reference species code, usually a diploid relative.
- `--species_b` · Second species code, usually the proposed polyploid.
- `--species_a_gff` · Six-column position file for species A.
- `--species_b_gff` · Six-column position file for species B.
- `--species_a_lens` · Chromosome names and gene counts for species A.
- `--species_b_lens` · Chromosome names and gene counts for species B.

**Options and defaults**

- `--visual_chr_a` · File listing the A chromosomes to display, one per line.
- `--visual_chr_b` · File listing the B chromosomes to display, one per line.
- `--gd_support` · Minimum support at the duplication node and both children. Default 50%.
- `--pair_support` · Minimum support for a speciation pair. Default 50%.
- `--size` · Dot size. Default 0.0005.
- `--hyb_sps` · Polyploid for subgenome assignment. Supply `--parental_sps` as well.
- `--parental_sps` · Quoted list of parental species, e.g. `"ard ari"`. Subgenome letters follow the text sort order of the species names, not the order in which they are given in `--parental_sps`.
- `--input_fasta` · FASTA of polyploid sequences to partition by subgenome assignment.
- `--output_dir` · Write directly into the named directory. This example uses `demo/17/`.
- `--min_shared_pairs` · Minimum pairs for a chromosome projection. Default 5.
- `--min_conv_pairs` · Minimum pairs for a chromosome-pair scan. Default 10.
- `--min_conv_run` · Minimum run of signal genes. Default 5, counted on the side with fewer distinct genes.

**Microsynteny options**

- `--micro_region` · Species B interval, `chr:start-end`, for a local plot.
- `--micro_parent_region` · Explicit species A interval. The program chooses a region if omitted.
- `--micro_synteny` · Independent anchor files for grey links and region selection.
- `--micro_parent2` · Optional second reference species below the focal region.
- `--micro_parent2_gff` · Six-column positions for the second parent. Required with `--micro_parent2`.
- `--micro_scale` · Use physical positions with `bp` (default) or aligned gene columns with `gene`.
- `--micro_parent2_region` · Optional interval of the second reference.

**Subgenome assignment** · With `--hyb_sps` and `--parental_sps`, a family must contain every supplied parent. For each hybrid gene the program walks toward the root, skipping duplication nodes. At a speciation it inspects the sister lineage. One parental species gives a label. Multiple parental species leave the gene unassigned. If none is present the walk continues. Report assignment coverage separately from agreement with chromosome labels.

**Regional output** · Add `--micro_region chr05:100919436-101009464` for a region in matching coordinates. Choose a window covered by your gene list. The regional files share the prefix `microsynteny_<chr>_<start>_<end>` and include a PDF, a link table and JCVI input files. Grey links represent separately supplied synteny evidence. A tree excluded from the main analysis contributes no gene-tree votes to either parent.

---

## Logs and troubleshooting

**Exit codes** · Read the exit code immediately. In Bash, `echo $?` reports the status of the last command. The first example saves that value before reading any files.

- **0 · Finished.** Check the number of skipped trees. A completed run can have partial results or no qualifying tests.
- **1 · Processing failure.** Check the log for an unexpected error, an empty usable set or another execution failure. Some outputs may already exist.
- **2 · Input or option error.** Correct the named option, path or line. A failed input check creates no new run record.

**Inspect the actual counts.** This block reads the first example. Replace `demo/01` with the directory of another run when needed.

```bash
python - <<'PYTHON'
import json
from pathlib import Path
run = json.loads(Path("demo/01/run_info.json").read_text())
for key in ("status", "exit_code", "n_trees_listed", "n_trees_skipped",
            "n_trees_skipped_by_category"):
    print(key, run.get(key))
PYTHON
head -n 6 demo/01/skipped_trees.tsv
```

**Resolve a skipped tree**

- `tree_file_missing` or `tree_file_empty` · Check the path relative to the list and the file size.
- `not_newick` or `unnamed_leaf` · Check parentheses, tip names and annotations. Keep the original file before simplifying complex support annotations.
- `duplicate_gene` · Check repeated leaf IDs within the same tree.
- `unmapped_gene` · Add the missing mapping using the original ID, or explicitly exclude the affected family.
- `species_not_in_species_tree` · Match species names and case across the map and reference.
- `unrooted_gene_tree` · Choose a biologically defensible root before rerunning.
- `polytomy_in_gene_tree` or `unary_node_in_gene_tree` · Inspect unresolved or single-child nodes. Arbitrary resolution can create misleading splits.
- `no_branch_lengths` · Supply trees with estimated branch lengths for the distance-based filter.
- `not_single_copy` or `single_species` · Select informative single-copy trees for topology counts.
- `no_root_species_gene` or `root_species_not_monophyletic` · Check the rooting species and its placement in that family.
- `unexpected_error` · Keep the tree ID, command, software version and error text. Reproduce the problem on the smallest affected family set.

**Common questions**

**Why do all trees fail the input check?** Check for a duplicated family ID, conflicting species assignments, a header read as data, or a species tree that shares no names with the map. A gene ID that fails a global check can stop a run before per-tree processing begins.

**Why does a plot fail on a server?** Activate the intended Python 3.12 environment, install `.[viz]` from the source directory and set `QT_QPA_PLATFORM=offscreen` before launching the command.

**Why does a distance show NA?** Inspect shared taxon counts and the maximum distance. A comparison with no informative clusters has no normalized distance.

**Why is there no hybridization test?** Read `hyde_summary.txt` in order. Check whether the focal node passed the event screen, whether an outgroup gene was available and whether any matrix column survived the occupancy threshold. An untested configuration provides no evidence about the presence or absence of hybridization.

**Why is the best model labelled undetermined?** The leading model and the set of supported models answer different questions. The program withholds a class call when supported hypotheses span more than one origin class.

## Release notes for v1.1.1

**19 December 2026** · If you are updating an analysis from v1.1.0, check these two results first.

- **Tree_Comparator** · In mode 2, `species_rf` now restricts the comparison to shared species directly. If a species tree with partially missing support labels produced unexpected NA rows, rerun those comparisons.
- **HaploFinder** · Structurally rejected trees no longer contribute microsynteny votes for either parent. Regenerate the regional plot, links and JCVI files if your input included skipped trees. Independently supplied synteny links remain available.
- **Figure checks** · The PDF tests now tolerate differences in Qt letter spacing on macOS and Linux. The plotting settings are unchanged.

## Reporting and citation

Record the version, the reference tree and rooting rule, the number of input and retained families, thresholds changed from their defaults, and the unit counted in each result. For a hybridization analysis also report taxon order, the outgroup and any shared families or resampling blocks. Keep the original inputs, command log, run record and skip report together.

**Software citation** · Tao Li and Yiyong Zhao. PhyloTracer v1.1.1. 19 December 2026. Software release.

```text
https://github.com/YiyongZhao/PhyloTracer/releases/tag/v1.1.1
```

**Support** · Report reproducible issues in YiyongZhao/PhyloTracer on GitHub. Include the command, `PhyloTracer --version`, operating system and a minimal example. Remove private paths and unpublished identifiers from shared logs.

**License** · MIT. The full license and copyright notice are included in the source distribution.
