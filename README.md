<p align="center">
  <img src="logo/PhyloTracer_logo.png" width="92" alt="PhyloTracer logo">
</p>

# PhyloTracer: an integrative framework for gene tree-guided evolutionary genomics

![Version 1.2.0.dev1](https://img.shields.io/badge/Version-1.2.0.dev1-146B74)
![Python 3.12](https://img.shields.io/badge/Python-3.12-316998)
![MIT license](https://img.shields.io/badge/License-MIT-465873)

PhyloTracer uses gene trees and a reference species tree to study the evolution of gene families. Its 18 commands cover rooting, topology comparison, orthology, gene duplication and loss, hybridization, and chromosome-level comparisons.

A gene tree describes relationships among **gene copies**. A species tree describes relationships among **species**. The gene-to-species map connects the two. Several genes from one species can occur in the same family, so a count of genes, a count of species and a count of evolutionary events can differ even on a small tree.

**Start with your question**

- **Where is the root?** Root each family and inspect the evidence for the chosen edge.
- **Which genes belong together?** Check unusual branches, then extract candidate single-copy groups.
- **Where did copies arise or disappear?** Map duplications to the species tree and follow the two daughter lineages.
- **Do the data support a proposed hybrid origin?** Compare site patterns, gene-tree models and chromosome positions for the same proposed relatives.

Each example below starts in the source directory. The numbers on the examples match the folders in `example_data/`. Run only the steps relevant to your question. When a plot needs an earlier result, the command names the exact file.

**How the analyses fit together**

```text
Gene trees + gene-to-species map + reference species tree
  │
  ├─ Check the root and compare topologies
  │    Phylo_Rooter → Tree_Comparator
  │
  ├─ Inspect outliers and recover candidate orthologs
  │    OrthoFilter_LB / OrthoFilter_Mono → Ortho_Retriever
  │
  ├─ Trace duplications and losses on the reference tree
  │    GD_Detector     → GD_Visualizer
  │    GD_Loss_Tracker → GD_Loss_Visualizer
  │
  └─ Investigate a proposed hybrid history
       + nucleotide alignments  → Hybrid_Tracer → Hybrid_Visualizer
       + proposed H, P1, P2, E  → Hybrid_Event
       + chromosome coordinates → HaploFinder
```

Keep the original multi-copy families for duplication and hybridization analyses. Extracting one gene per species first would remove the overlap used to recognize duplications. The filtering commands are optional. Compare the original and filtered trees before carrying a change into another analysis.

## Installation

**Choose the version.** The [stable v1.1.1 release](https://github.com/YiyongZhao/PhyloTracer/releases/tag/v1.1.1) includes a matching manual and example archive. This page documents the development version. For a reproducible analysis, save the commit printed by the installation commands together with the run record.

Use the complete source tree to keep the software and examples together. The `main` branch includes the exploratory `Hybrid_Tracer --integrated` workflow. Run these commands in Bash on Linux or macOS. If you already extracted the source archive, open its top-level directory and start at `conda create`.

```bash
git clone --branch main --depth 1 https://github.com/YiyongZhao/PhyloTracer.git
cd PhyloTracer
git rev-parse HEAD
conda create -n phylotracer python=3.12 -y
conda activate phylotracer
python -m pip install ".[viz]"
PhyloTracer --version
```

Expected output is `PhyloTracer 1.2.0.dev1`. The `viz` extra installs PyQt5 for tree figures. For analyses that need only tables and Newick output, use `python -m pip install .` instead. On a Linux server without a display, set `export QT_QPA_PLATFORM=offscreen` before plotting.

**Without Conda** · Use a Python 3.12 virtual environment in the source directory.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install ".[viz]"
PhyloTracer --version
```

**With Docker** · Build from the same checkout. Mount the complete directory to preserve relative paths.

```bash
docker build -t phylotracer:1.2.0.dev1 .
docker run --rm -v "$PWD":/data phylotracer:1.2.0.dev1 --version
```

## First analysis and expected results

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

**3. Match the two trees.** Gene-tree tips must match the gene IDs in the first column of the map. Species-tree tips must match the species names in the second column.

Gene tree · `trees/OG001.nwk`

```text
(O_1,(C_1,((A_1,B_1)98,(A_2,B_2)94)96)99);
```

Rooted species tree · `sptree.nwk`

```text
(O,(C,(A,B)));
```

**Follow one duplication through the analyses**

Why does `OG001` yield two gene pairs but only one duplication? Follow the grey lines from the six genes in panel **a** to the four species in panel **b**.

![The gene tree has two daughter clades at support 96. Both contain A and B. Grey lines connect each gene to its species. Orange dots mark this duplication and its mapped ancestor on the species tree.](docs/figures/gene-tree-mapping.svg)

**a · Find the duplication.** The numbers are branch supports. At 96, both daughter clades contain A and B. At 99, one daughter contains only C and the other contains A and B. Only the split at 96 has species in common between daughters.

**b · Place it on the species tree.** Map the duplication to the most recent common ancestor (MRCA) of A and B. The two orange dots mark the same event on the two trees. Branch lengths are schematic.

- **GD_Detector** reports `A_1/A_2` and `B_1/B_2`. Both rows carry `tree_ID = OG001` and `gd_id = 1` when this family is run alone. Count the event once.
- **GD_Loss_Tracker** assigns `2_2` to both A and B because each retains both daughter lineages. C diverged before the duplication, so its single gene does not imply a loss.
- **Ortho_Retriever** groups `A_1` with `B_1` and `A_2` with `B_2`. The within-species pairs above connect different copies.
- **Hybrid_Tracer** needs at least three focal species for a HyDe test. This duplication spans only A and B.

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
- Use percentages for support thresholds. The shared support check treats a cutoff strictly between 0 and 1 as a fraction (0.5 means 50%), but exactly 1 means 1%. The program infers the input scale per tree from non-root internal labels. Any value above 1 signals a 0–100 scale. For a double label such as `80/95`, it reads the first value. Keep the original trees if both measures matter. PhyloSupport_Scaler preserves an entirely unlabelled tree without inventing support labels.
- On a partially labelled tree, an unlabelled internal branch has unknown support and fails a positive support check. If the tree has no numeric support labels at all, the parser keeps its default of 1.0 on the unit scale. Such branches can pass a threshold even though their support was never measured.
- Keep a numbered tree with the results from the same run. An internal label such as `S6` can refer to a different lineage on another tree.

## Shared command options

- `--output_dir DIR` writes files directly into DIR. Without it, each command uses its own default folder under the current directory. Use a new or empty directory for every run. A nonempty folder, an output symlink or an existing destination PDF is refused. Send shell logs to a separate path such as `demo/01.log`.
- `--threads N` sets the worker count where supported. The default is 1. Keep related families together in a rooting run so that the model sees the same training data.
- `--skip_trees_with_unmapped_genes` excludes the entire affected tree in commands that read a family list and gene map. Without it, unmapped genes stop the run before analysis.
- Give `--skip_trees_with_errors` only if you intend to accept unexpected per-tree errors with exit code 0. Review every error before using partial results. The option exists for the commands `PhyloTree_CollapseExpand`, `PhyloSupport_Scaler`, `BranchLength_NumericConverter`, `Phylo_Rooter`, `Tree_Comparator`, `OrthoFilter_LB`, `OrthoFilter_Mono`, `GD_Detector` and `GD_Loss_Tracker`.

Use `PhyloTracer --help` to list commands and `PhyloTracer GD_Detector --help` to inspect one parser. The examples use separate directories under `demo/`. If you have already run the first analysis, keep its outputs and continue with the next task.

## Rooting and tree comparison

### Phylo_Rooter

**01 · Which edge should be the root?**

**Method**

**1 · Find a separating branch.** Follow the species tree from the root to the first split represented on both sides in the family. The smaller reference clade provides the candidate outgroup. For `(((A,B),O2),O1);`, a family containing all four species first uses O1. If O1 is absent, the first represented split supplies O2. A manual outgroup takes precedence when present. The value `manual_absent` records a return to the reference rule.

For a multi-species family with more than three genes, a single edge separating all root-level or manually supplied outgroup genes fixes the root directly. With a fitted model, a clean split at a deeper reference layer alone does not fix the root. For a family without a direct root, EBc evaluates every edge when a model is available.

**2 · Learn from families with an observable root split.** The empirical Bayes method (EBc) uses families that span both sides of the species-tree root and separate those sides on one gene-tree edge. The learning pass excludes trees with at most three genes or more than 300 genes. Larger trees can still be rooted.

Reconcile these trees by mapping each gene-tree node to the most recent common ancestor of its species. Estimate branch-specific duplication and loss probabilities, distinguishing single entering lineages from multiple lineages that lose none, some or all of their copies. Five pooled pseudo-observations stabilize estimates on sparsely sampled branches.

**3 · Score candidate edges.** For an edge `e`, let `R(e)` be the reconciliation log probability, `n` the number of tips and `V(e)` the smallest variance of root-to-tip distances attainable along that edge.

```text
Clock(e) = −(n / 2) × ln[V(e) + 10⁻¹²]
Score(e) = w_rec × R(e) + w_clock × Clock(e)
```

The highest score wins. The reconciliation term rewards histories consistent with estimated duplication and loss rates. The clock term rewards more uniform root-to-tip distances. A lineage with an unusual evolutionary rate can pull these two criteria in different directions.

To fit the weights, remove the smaller side of a known root split and ask which edge recovers its attachment. Split the learning trees into two sets so that rates for a training example come from the opposite set. A conditional logistic model fits the two nonnegative weights. With fewer than ten usable attachment examples, the weights become 1 and 0.

**4 · Recognize the fallback.** With fewer than 20 eligible learning trees, the run uses the deepest represented outgroup split it can separate, then an outgroup placement rule for mixed branches, then the minimum cost `2 × duplications + losses` if necessary. Single-species trees and trees with at most three genes that lack a usable outgroup split keep an existing root or receive a midpoint root.

**Read a close decision.** The example log reports 93 training examples, `w_rec = 0.366` and `w_clock = 0.02002`. In `stat_matrix.csv`, the first EBc decision has a gap of 0.002738 between the two best edges. Its `ambiguous` value is 0 because the scores differ. Such a small lead still warrants inspecting both placements. A gap has no universal probability interpretation.

Keep branch-length conventions consistent. Without lengths the clock term reflects depth in edges. An old duplication followed by loss of an outgroup copy can also produce a perfectly separating edge with the wrong biological root.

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
- `--output_dir` · Default `rooted_trees/`. The first analysis writes to `demo/01/` and the custom example to `my_roots/`.

---

### Tree_Comparator

**02 · How far apart are two topologies?**

**Method**

Mode 1 compares all pairs of gene trees. Mode 2 compares each family with the species tree. With `species_rf`, both trees are restricted to the shared species. Each nontrivial rooted cluster counts once. The distance is the number of clusters present in just one of the trees.

**Worked calculation** · If the trees contain 8 and 10 clusters and share 7, their distance is (8 − 7) + (10 − 7) = 4. The normalized distance is 4 / 18 = 0.222. Use `mulrf` when copy structure matters. Under that metric a duplication alone can increase the distance.

**Why the choice of distance matters**

Consider `(C,((A_1,B_1),(A_2,B_2)));` against `(C,(A,B));`. After replacing genes by species, both copies of the A–B subtree give the same cluster. A cluster containing all shared species and a one-species cluster carry no information here.

```text
G = distinct nontrivial species clusters in the gene tree
S = distinct nontrivial species clusters in the reference
distance         = |G| + |S| − 2 × |G ∩ S|
maximum_distance = |G| + |S|
```

Here `G = S = {{A,B}}`, so `species_rf` is zero despite the extra gene copies. In mode 1 the same calculation uses two gene trees. Each comparison uses its own shared taxa, so always inspect the overlap before ranking distances.

With `mulrf`, a single leaf opposite several copies of the same species expands into a star with the matching copy count. The default compares unrooted edge splits with multiplicity. For two multi-copy trees the result is a lower bound on the multi-labelled tree RF distance. A value of zero can occur for distinct multi-copy trees. The `--rooted` option compares rooted clusters instead.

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
- `--output_dir` · Default `tree_comparator/`. The example writes directly to `demo/02/`.

---

## Tree preparation

### PhyloTree_CollapseExpand

**03 · Which branches have too little support?**

**Method**

Collapse weak internal branches into polytomies while preserving root-to-tip distances. The two immediate children of a bifurcating root are protected. For other internal branches, a support of 50 passes a cutoff of 50, and unknown support fails a positive cutoff.

**What survives a collapse?** If a removed branch has length 0.02 and one child edge has length 0.03, that child reconnects with length 0.05. This preserves its distance to the root. The distance between former siblings can change because their shared ancestral edge has disappeared. Re-expanding the polytomy cannot recover the original split.

Use a collapsed tree to examine sensitivity to weak branches. A downstream method that requires bifurcations may skip the family or impose a resolution, so record which tree version went into each command.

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
- `--output_dir` · Default `collapse_expand_tree/`. The example writes directly to `demo/03/`.

---

### PhyloSupport_Scaler

**04 · How can I put support labels on one scale?**

**Method**

Convert the numerical support scale between 0–1 and 0–100. For example, 0.95 on a unit scale becomes 95 on a percentage scale.

**Identify the scale first.** A non-root internal value above 1 selects the percentage scale for the whole tree. For a unit-scale tree, multiplying by 100 maps 0.8 to 80. For a percentage-scale tree, dividing by 100 maps 80 to 0.8. A tree containing 0.8 alongside 95 will treat 0.8 as 0.8%. Check mixed labels before conversion.

A double label such as `80/95` contributes its first value. If the second number is the statistic you need, select that statistic in the original data before running the scaler.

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
- `--output_dir` · Default `support_scaler_tree/`. The example writes directly to `demo/04/`.

---

### BranchLength_NumericConverter

**05 · How can I export branch lengths as decimals?**

**Method**

Write branch lengths with fixed decimal precision. At seven decimal places, `1.23e-05` becomes `0.0000123`.

**Choose the precision from the shortest meaningful branch.** At four decimal places, `0.0000123` becomes `0.0000`. At seven places it is retained. Repeated rounding can alter path lengths even when the branching order is unchanged. Inspect warnings about nonzero branches rounded to zero and keep the original file for distance-based filters or rooting.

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
- `--output_dir` · Default `converter_tree/`. The example writes directly to `demo/05/`.

---

## Filtering and orthology

### OrthoFilter_LB

**06 · Which tips have unusually long branches?**

**Method**

For each tip, let d be its distance from the root, m the tree mean and s the mean for its sister tips. RRBR = (d − m) / m. SRBR = (d − s) / s, with s bounded below by 0.1 × m. A sister comparison counts only when RRBR ≥ 0.25.

The program recalculates both ratios after each round of pruning until no further tips qualify. Use rooted trees with branch lengths. A very short sister can inflate SRBR.

**Worked calculation · one fast tip**

Suppose five root-to-tip distances are 0.30, 0.05, 0.05, 0.05 and 0.05 substitutions per site. The first gene has one sister at 0.05. The mean includes the focal tip.

```text
m       = (0.30 + 4 × 0.05) / 5 = 0.10
s       = max(0.05, 0.1 × 0.10) = 0.05
RRBR    = (0.30 − 0.10) / 0.10 = 2
SRBR    = (0.30 − 0.05) / 0.05 = 5
```

The tree-wide rule fails because 2 is below 5. The sister rule passes because 5 reaches 2.5 and RRBR reaches 0.25. The default `or` rule removes this tip in the first round. With `and`, it survives that round. RRBR = 5 corresponds to a tip distance six times the mean. A high value can also reflect rate acceleration, a poor alignment or an incorrect root. Recheck the sequence and its placement before excluding the gene from later analyses.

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

**Check** · In the example, `DUN_0004390` from `OG0000622_254` has RRBR = 0.97 and SRBR = 18.69. It meets the sister criterion alone. Inspect nearby branches and the alignment before treating it as contamination.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--rrbr_cutoff` · Excess distance relative to the tree mean. Default 5.
- `--srbr_cutoff` · Excess distance relative to the sister group. Default 2.5.
- `--lb_mode` · Require either criterion with `or` (default) or both with `and`.
- `--visual` · Write before-and-after tree PDFs. Requires the visualization dependencies.
- `--threads` · Worker processes. Default 1.
- `--output_dir` · Default `orthofilter_lb/`. The example writes directly to `demo/06/`.

---

### OrthoFilter_Mono

**07 · Which genes are nested inside another lineage?**

**Method**

The nested method examines the sister group of a gene and the sister group of its parent. If both contain only the same other lineage, the enclosing split has adequate support and the reference tree rules out that nesting, the gene is removed. The test repeats after pruning.

**Default method · two neighbouring clades**

```text
                         ┌─ X     lineage b
                ┌─ 92 ───┤
                │        └─ A1    lineage a   (sister)
enclosing clade ┤
                └─ A2, A3         lineage a   (aunt)
```

At the default cutoff of 70, support 92 passes. If the species tree places b outside a, X qualifies for removal. If the aunt contains another lineage or an unlabelled gene, this configuration fails the test. A gene missing from `--input_taxa` is unlabelled and is never selected for removal. With no numeric supports in the whole tree, the program warns and judges nesting from topology alone.

A nested group of two or more genes is reported by default. With `--remove_clusters` it must be smaller than its host and either separated from the rest of its own lineage or smaller than the neighbouring host genes. A split inserted to resolve a polytomy cannot supply positive support.

**Alternative method · dominant-lineage purity**

For `--method purity`, let `N` be the number of labelled tips in the focal clade, `T` the number from the dominant lineage and `k` the size of a candidate foreign group. The algorithm ranks candidate groups using both trees.

- `D` measures how many levels the species-tree MRCA moves toward the root when the candidate species join the target species.
- `H` measures how many gene-tree edges separate the candidate node from the root of the dominant clade.
- `k/N` measures the candidate's share of the clade. Small, deeply nested, distantly related groups rank higher when other factors are equal.

```text
purity      = T / N
scale(x)    = (x − min(x) + 1) / (max(x) − min(x) + 1)
rank score  = scale(D) × scale(H) × [−log₁₀(k/N + 0.0001)]
removal cap = max(1, floor(max_remove_fraction × N))
```

**Selection and stopping rules**

1. Identify a dominant clade with at least two target tips and an initial purity of at least 0.90. The requested final purity is a separate threshold (0.95 by default).
2. Rank candidates by decreasing score, using the smallest gene name to break ties. The first pass preserves at least one tip from every non-target lineage. If purity remains too low, a second pass may remove the last tip of such a lineage.
3. In either pass, skip a group that would exceed the remaining allowance and consider smaller groups later in the ranking. Stop when the target purity is reached, the allowance is exhausted or no eligible candidates remain. A separate cap based on the original tree size limits removals across rounds.

Use `removal_rank` to read candidate priority and `removed_flag` to see which candidates were actually removed.

**Why the methods can disagree.** With 19 target genes and one foreign tip, purity is already 0.95. The default purity threshold therefore allows the tip to remain. The nested method can still flag it if both local neighbours support the same host lineage.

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
- `--input_taxa` · Gene ID and independently defined lineage. Supply a label for each tip to be evaluated.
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
- `--output_dir` · Default `orthofilter_mono/`. The example writes directly to `demo/07/`.

---

### Ortho_Retriever

**14 · Which single-copy groups can I recover?**

**Method**

When daughter clades share species, set aside the side with fewer species. For ties, keep the side with more genes, then the side with greater total gene length divided by its species count. If still tied, keep the side containing the lexicographically smallest original gene ID. Process the set-aside clades recursively. Each reported group contains at least two species.

Unrooted trees are midpoint-rooted here. An internal polytomy causes a skip. When using anchors, a group of n genes has n(n − 1)/2 possible pairs. A missing species-pair file reduces the supported fraction.

**Trace a split.** In `(((A_1,B_1),C_1),(A_2,B_2));` the left side has three species and the right has two. A and B occur on both sides. The three-species side stays in the current group. Reconsidering the two-species side yields a second group. If only a singleton remained, it would fail the minimum size rule.

**Check the optional synteny filter.** A four-species group has six possible pairs. Two accepted anchor pairs give `2/6 = 0.333` and pass the default 0.2 cutoff. One gives `1/6 = 0.167` and fails. Supply comparable anchor coverage across species pairs. A missing anchor file and a true lack of collinearity both reduce the observed fraction. Inspect the group before interpreting a rejection as evidence of paralogy.

```bash
ex=example_data/14_Ortho_Retriever
PhyloTracer Ortho_Retriever \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --input_gene_length "$ex/gene2length.imap" \
  --output_dir demo/14
```

**Read the output**

`ortho_retriever_summary.txt` contains one Newick tree per group. `ortholog_trees.tsv` has one row per family with at least one retained group. Each populated OG column lists the ingroup gene IDs for that group, separated by commas. The principal group is T1. Minor groups follow in decreasing size, with ties resolved by sorted original gene IDs. OG_n always corresponds to Tn, so filtering can leave an empty column. For example, if T2 is removed and T3 remains, its genes stay in OG_3. With `--add_outgroup`, check `ortholog_outgroup_report.tsv` for the added genes. With anchors, `ortholog_synteny_report.tsv` gives the support fraction.

**Check** · The standalone example yields 770 groups from 100 supplied families. Reciprocal loss can leave different paralogs in different species even when a group has one sequence per species.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_gene_length` · Gene ID and length. Supply lengths for all genes in the same unit.

**Options and defaults**

- `--input_synteny_blocks` · File of syntenic gene pairs or a directory of species-pair anchor files.
- `--synteny_threshold` · Minimum supported fraction of all cross-species pairs in a group. Default 0.2 with anchors. Requires `--input_synteny_blocks`.
- `--add_outgroup` · Attach eligible genes from a sister clade whose species do not overlap the ingroup.
- `--output_dir` · Default `ortho_retriever/`. The example writes directly to `demo/14/`.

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

**Method**

Replace gene IDs with species names and count identical rooted topologies. For relative groups, start with the most complete remaining tree and assign compatible trees with Robinson–Foulds distance zero on shared species. Repeat with the next unassigned tree.

Supply rooted single-copy trees. Families containing a repeated species or only one species are skipped.

**Why the representative matters**

```text
Seed       ((A,B),(C,D))
Tree 2     ((A,B),C)
Tree 3     ((A,B),D)
```

Each partial tree agrees with the seed after restriction. Both can join it. Now consider two complete trees `(((A,B),C),D);` and `(((A,B),D),C);`. The partial tree `((A,B),C);` agrees with both after D is removed. It joins the first compatible seed. The algorithm orders seeds by decreasing species count, then topology string and tree ID. Each input belongs to only one group.

**What to report.** Use absolute counts for identical rooted topologies with a fixed species set. With differing taxon coverage, report relative counts as assignments to a representative. In the example, the largest absolute class contains 158 trees and the largest relative group contains 298. Those counts can refer to different representatives.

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
- `--output_dir` · Default `tree_topology_summarizer/`. The example writes directly to `demo/08/`.

---

### Tree_Visualizer

**09 · Where do gene annotations fall on the tree?**

**Method**

Join each tip to its annotation layers by gene ID and draw the layers in input order. Numerical values are binned in steps of ten up to 100. Missing cells appear white. An optional duplication overlay applies the same overlap tests as GD_Detector.

**Map the tracks before reading the colours.** For the example below, the two categorical layers are family and order. The numerical layer then adds one cell per sample, matched by gene ID. A value of 10 belongs to the first bin, 10.1 to the second and 100 to the last regular bin. Negative values and values above 100 share an overflow colour. Inspect the range of log-transformed or standardized data before plotting.

```text
gene ID       family       order        sample_1    sample_2
A_1           Fabaceae     Fabales         10          43
A_2           Fabaceae     Fabales         11          43
```

This is a reading example. Supply family and order as separate two-column maps, and numerical data as a matrix with its own header. Aligned tips make categorical patterns easy to compare. Use `--keep_branch 1` if the branch lengths themselves are part of the interpretation.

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
- `--output_dir` · Default `tree_visualizer/`. The example writes directly to `demo/09/`.

---

## Gene duplication and loss

**Worked workflow · Follow one duplication from a tree to a figure**

Run the next four blocks in order. The detector and loss tracker each infer duplications from the trees. The two commands use the same support thresholds here. The visualizers take the numbered tree and outputs from their respective analyses.

### GD_Detector

**10 · Where did a gene family duplicate?**

**Method**

**1 · Locate the event and measure overlap.** Let `L` and `R` be the species sets of the two gene-tree daughters. Count each species once within each daughter. Map the parent to species-tree node `M`. Let `desc(M)` contain every sampled species under that reference node, including species absent from this family.

```text
M          = MRCA(L ∪ R)
shared     = L ∩ R
overlap    = |shared| / |desc(M)|
depth gap  = depth(MRCA(shared)) − depth(M)
```

**2 · Apply the filters together.** The daughters must overlap and M must span more than one species. The node and daughter supports, shared-species count and overlap proportion must each reach their respective lower limits. The depth gap must be at most `--deepvar`. For a duplication at the root, the program uses support on the rooted edge. A zero support cutoff disables that check.

**3 · Work through one event.** For reference `((A,B),(C,D));`, take `L = {A,B,C}` and `R = {A,B}`. M is the root. The shared species are A and B, the overlap is 2/4 and the depth gap is 1. With adequate support the event passes `--dup_species_num 2 --dup_species_proportion 0.5 --deepvar 1`. Increasing the overlap threshold to 0.6 or reducing the maximum gap to 0 rejects it.

**4 · Classify retention.** In the next four codes, A and B denote the two descendant **lineages** of M in Newick order. They can each contain several species. In the worked example, the first lineage is {A,B} and the second is {C,D}. The first is represented in both daughters, the second only in L. The relaxed label is `AABX`.

- `AABB` means both descendant lineages have evidence for both copies.
- `AXBB` means lineage A has evidence for only one copy.
- `AABX` means lineage B has evidence for only one copy.
- `Complex` covers other patterns.

Reversing the children of M swaps `AXBB` and `AABX`. Use `single_copy_lineage` and the matching numbered tree to identify the affected descendant group.

**Relaxed versus strict.** Relaxed mode counts a lineage as represented by a daughter when at least one species occurs there. Strict mode additionally measures the distance from that lineage root to the MRCA of its represented species in that daughter. It must be within `--deepvar`. This second use of the threshold can change the type even for an event that passed the initial depth check.

**What can mimic a loss?** Incomplete lineage sorting can place both copies of a species on the same side. In relaxed mode, `--ils_check` adds a second assessment. It treats monophyletic groups from one species as a single copy and looks for additional copies within or near the event. Nested events with the same mapping may become `uncertain`. The original classification remains available. A duplication shared across several species can also produce extra copies, so report disagreement between the two assessments.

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
- `--output_dir` · Default `gd_detector/`. The example writes directly to `demo/10/`.

---

**Compare the same split across runs.** In `gd_lineages.json` each node lists the species on sides A and B. AXBB places the single-copy lineage on A and AABX on B. Rotating a species-tree node can switch these codes. Match the two species sets and the single-copy lineage before comparing runs.

**Match duplications across runs**

GD_Detector, GD_Loss_Tracker and both Hybrid_Tracer modes write two lookup files. Keep the original gene, species and family IDs consistent across inputs.

| File | How to use it |
|---|---|
| `duplication_ids.jsonl` | One JSON record per reported event. Join `family` and `local_id` to the module's GD ID, ordinary `gd_event_id`, or integrated `gd`. Match `event_key` across runs. It identifies a family and the two complete daughter gene sets, independent of their order. |
| `lineage_ids.json` | Look up each local S number. `clade_key` identifies the descendant species set. Compare `sides` as well to check the same split. |

The first side in each comparison is the one whose sorted list of original IDs comes first alphabetically. The two axes have different meanings.

- **Gene copies.** `copy_1` identifies the local gene-tree child A (gene1) or B (gene2) that comes first. If it is B, exchange the two copy labels consistently when comparing loss paths, retained genes and lost copies.
- **Species lineages.** `lineage_1` identifies the local species-tree side A or B that comes first. GD_Detector reports `stable_type` and, when requested, `stable_ils_type` in this orientation. For example, an AXBB event becomes AABX in this comparison if lineage B comes first.

These keys describe membership. A change in taxon sampling or gene naming can prevent a match. A shared key does not imply a shared historical origin.

### GD_Visualizer

**11 · How are duplication types distributed across the reference tree?**

**Method**

Group the event records by their mapped species-tree node and draw the type composition at each node. Repeated gene pairs from one duplication belong to the same event.

**From rows to a plotted count.** The detector example produces 11,556 pair rows representing 234 duplications. The first two rows share family `OG0000622_254`, event `1` and level `S1`. One row pairs BRA genes and the other ORY genes. They contribute a single `AABB` event to S1.

In the PDF, red numbers give event counts and blue numbers identify reference nodes. At S1, all 36 detected events have the same type. The composition of the chart therefore differs from the fraction of mapped clades with a duplication, 28/162. To reproduce a panel, retain the detector run, classification mode and matching numbered tree together. Independent runs can reuse event IDs.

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

- `--output_dir` · Default `gd_visualizer/`. The example writes directly to `demo/11/`.
- `--output` · Write to a specific PDF path. This option issues a deprecation warning. Prefer `--output_dir` and do not combine the two.

---

### GD_Loss_Tracker

**12 · Where does the evidence for a copy lineage disappear?**

**Method**

**What the states count.** For each species below an accepted duplication, inspect the two gene-tree daughters. Three genes from daughter 1 and one from daughter 2 give state 2. Four genes from daughter 1 alone give state 1. Descendant presence of each daughter contributes at most one to an internal path state.

```text
Path states       Recorded decreases     Terminal class
2 → 2 → 1         2_1                    2_1
2 → 1 → 0         2_1 and 1_0            2_0
2 → 0 → 0         2_0                    2_0
```

A direct `2_0` contributes one transition record. Its resolution does not establish that the two biological losses happened simultaneously.

**Where the transition is counted**

- **Parsimony.** For each duplication, group affected species by transition type and by the daughter copy lost. Find the largest clades in which every species is affected in the same way. Count a qualifying clade once. A candidate internal clade below the support requirement is skipped. The algorithm does not subdivide a rejected clade into terminal losses.
- **Accumulate.** Count each decrease on every exported species path at its destination node. A shared decrease appearing on 19 paths contributes 19 counts. These records share ancestry.

For example, event 12 in family `OG0000629_253` has a `2_1` assignment at S10 affecting GLY and PHA. The report identifies lost daughter A and retained daughter B. Losing opposite daughters in those species would prevent this shared assignment.

**Missing observations.** Check `Species in family` when a species appears in neither daughter. Under the default policy a missing family can contribute a terminal `2_0`. Repeat with `--no-include_unobserved_species` to assess dependence on missing families. The `--target_species` filter restricts the export after inference.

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
- `--output_dir` · Default `gd_loss_tracker/`. The example writes directly to `demo/12/`.

---

### GD_Loss_Visualizer

**13 · Which branches carry the inferred decreases?**

**Method**

Draw the tracker counts on its numbered reference tree. The visualizer first looks for the node summary beside `gd_loss.csv` and can reconstruct counts from the event table if the summary is absent.

**Reconstruct one plotted total.** In `gd_loss_node_summary.tsv`, `Node loss count` is the sum of `P2_0`, `P2_1` and `P1_0`. The ACT row of the example contains 0, 18 and 0, respectively. Its 18 assigned decreases can coexist with zero duplications originating at ACT because the duplications occurred deeper in the tree. A loss count divided by the number of duplications originating at the same node would therefore have the wrong denominator.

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

- `--output_dir` · Default `gd_loss_visualizer/`. The example writes directly to `demo/13/`.
- `--output` · Write to a specific PDF path. This option issues a deprecation warning. Prefer `--output_dir` and do not combine the two.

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

**Integrated focal analysis · exploratory**

Choose one ancestor and supply rooted, bifurcating gene trees and aligned nucleotide FASTA files. The program rotates the three species through the candidate hybrid role (H). It compares origin models for each direction without requiring a proposed H or a parental pair. The other two species are sampled relatives (P1 and P2). Their historical identity as donors remains an open question.

```bash
ex=example_data/15_Hybrid_Tracer
PhyloTracer Hybrid_Tracer --integrated \
  --input_GF_list "$ex/gf.txt" \
  --input_Seq_GF_list "$ex/gf_aln.txt" \
  --input_sps_tree "$ex/sptree.nwk" \
  --input_imap "$ex/gene2sps.imap" \
  --mrca_node ard,ari --outgroup_species MED \
  --split_groups 5 --threads 4 --visualize \
  --output_dir demo/15-integrated
cat demo/15-integrated/hybrid_summary.txt
```

This five-family example illustrates the output. It has too few families to infer an origin. Use a fresh output directory. Tree and alignment lists must have matching family IDs. Each tree gene must occur in its alignment, and gene IDs must be unique across families. Each alignment must have equal-length sequences. Only columns with A, C, G or T in all four selected sequences contribute.

**Options and defaults**

- `--integrated` · Enable the focal analysis. Supply exactly one `--mrca_node`. The default settings in this mode are one shared species, unrestricted depth and five family groups. Use `--split_groups 1` for one concatenation without a replication check.
- `--lineage_map` · For larger clades, assign every focal species to one of three monophyletic groups, one `species<TAB>lineage` per line without a header. Each trio takes one species from each group.
- `--gene_blocks` · Optional `gene_id<TAB>block_id` file. Families connected by any shared block stay together in both grouping and origin resampling. Unlinked families remain separate.
- `--threads` · Worker processes. Default 1.
- `--seed` · Seed for grouping, optimisation and resampling. Default 1.
- `--n_boot` · Origin resamples. Default 500, minimum 100.
- `--visualize` · Save SVG and PDF heatmaps and group plots for sampled trios when there are valid HyDe estimates. Off by default.

**Outgroup choice.** Prefer a species that diverged before the shared duplications under study. If `--outgroup_species` is omitted, the nearest mapped species outside the node is fixed for all tests, with ties resolved by name. Check its coverage and evolutionary position. Automatic selection cannot establish either.

**Sequence evidence.** Use duplications mapped exactly to the selected node, without the whole-tree count and asymmetry screen. Each trio must occur in one recursively resolved single-copy subtree. In `((A,B1),(B2,C))`, neither daughter contains all three species. This event provides no complete HyDe quartet. Nested events contributing the same three genes are counted once, at the deepest usable duplication. The same outgroup gene can serve multiple daughter sets within a family. Whole families or linked units are assigned to groups, largest first, to balance total complete quartet sites across trios. A fixed seed resolves equal sizes.

**Replication across groups.** For each ordered hypothesis, set r to a strict majority of the K planned groups. Sort the one-sided HyDe P values and calculate `P_rep = min(1, (K − r + 1) × P_(r))`, a Bonferroni partial conjunction test. A missing group, invalid estimate or nonpositive Z contributes P = 1. If fewer than r groups have valid estimates, the result is untestable. Holm adjustment includes all planned directions across all trios in the run. The screening threshold is 0.05. For a valid positive Z with a rounded zero in `Pvalue`, `P_tail` recovers the one-sided normal tail with erfc for use in the group test. The raw column is retained. Invalid estimates have a blank tail probability. Median γ and its interquartile range describe valid estimates in fixed alphabetical parent order. The count of groups with nominal P < 0.05 is descriptive. This procedure assumes valid within-group tests. Linkage, shared selection of duplications and systematic copy loss can still affect the results.

**Outgroup copies and filtering.** Among copies within 10⁻¹² of the shortest tree distance, prefer the most A, C, G and T bases in the alignment. Resolve any remaining tie by the original gene ID. This rule applies to both modes. Inspect the log for ties and `gd_filters.json` for candidate and accepted duplication counts plus the first reason for each exclusion. A single shared species or deeply nested overlap can fail the default screen. Zero eligible duplications leave the question unresolved.

**Workload.** Three lineages with a, b and c species give a × b × c trios. With K groups each trio needs up to 3K HyDe tests and 33 model fits. Family extraction and concatenation run in batches. All trios share the family partition and Holm correction. Memory still grows with retained fragments and combinations.

**Origin evidence.** For each H, Hybrid_Event uses all qualifying original families, including those without a usable HyDe quartet. It requires two or more H copies and at least one copy of each relative and outgroup, with at most four copies per species. Below 20 resampling units it reports `insufficient_data`. Otherwise it compares the 11 origin hypotheses described under Hybrid_Event. Compare support within a direction only. Different H choices may use different families.

**Read the results.** Start with `hybrid_summary.txt` and `hybrid_results.tsv`. A `concordant_candidate` combines a Holm-adjusted signal with an allopolyploid origin model for that direction. `signal_only` and `origin_only` indicate support from just one analysis. `hyde_untestable` indicates missing usable evidence. Multiple supported directions remain ambiguous. Shared data make these analyses dependent. A signal in some members of a clade cannot establish an ancestral event. The procedure has no calibrated error rate for inferring historical hybrid origins.

| File | Contents |
|---|---|
| `hyde/hyde_group_results.tsv`, `hyde/hyde_combined.tsv` | Sites, status and raw statistics per group, then summary estimates and corrected P values |
| `event/fit_diagnostics.tsv` | Converged and failed starts, total iterations and tied resamples per direction |
| `event/family_support.tsv`, `event/origin_models.tsv` | Family eligibility, quintet counts, model fits and resampling support |
| `details/family_groups.tsv`, `details/gd_assignments.tsv` | Group assignments, quartet genes, complete sites and exclusions |
| `details/lineage_coverage.tsv` | Sampled, testable and signal-bearing species per lineage |
| `details/gd_diagnostics.tsv` | Every binary split mapped to the target, its overlap, filters and contribution to the alignment |
| `details/member_sensitivity.tsv` | HyDe signals remaining after omitting each member of a multispecies lineage |
| `figures/` | Optional group heatmaps and consistency plots |

**Why did a duplication contribute no sites?**

1. In `details/gd_diagnostics.tsv`, look up the family and `event_key`. Each split appears **three times**, once per possible H lineage. Count splits and sum fragments or sites only once per family and event key. An accepted split has a local `gd` for joining to `gd_assignments.tsv`.
2. Compare `actual_failures` with `ordinary_failures`. The first lists all failed GD checks under the settings in `hybrid_summary.txt`. The second applies the ordinary GD defaults only, before the node count and asymmetry screen. A blank list means that these checks passed. Support values are percentages. A blank support is unknown. With no shared species the split is `not_gd`, its depth difference is undefined and it does not enter `gd_filters.json`.
3. Check `shared_count` across all species and `H_shared_members` within the candidate lineage. Divide `H_shared` by `H_total` for coverage. The denominator includes every species assigned to that lineage, even if only `H_observed` appeared in this family. A single shared member cannot establish an event at the ancestor of the entire lineage.
4. Read `complete_trio_possible` and `outgroup_gene` separately. The former requires a recursively resolved subtree with a species from each lineage. The latter records the available external copy even for excluded splits. Neither guarantees usable sites. In `extraction`, multiple outcomes can coexist. A blank fragment count means extraction was skipped. Zero means it produced no usable quartet. Site counts sum contributions across trios and can reuse positions.

For example, in `((P1,H1),(H2,P2))`, H1 and H2 are copies from a single species H. If the shared species lies four levels below the mapped node, the ordinary defaults fail both `shared_species` and `deepvar`. The integrated defaults allow the duplication. With an outgroup present, it still yields `incomplete_daughters` because neither copy occurs with both relatives. Inspect the independent family eligibility check in `event/family_support.tsv`. Missing HyDe evidence leaves the question open.

**Sensitivity to individual members.** For each species in a multispecies lineage, remove every trio containing that species in any role, then recompute Holm across the remaining directions. The trees, fragments, family partition and group P values stay fixed. The table lists testable and signal-bearing H species as JSON arrays. Compare them with the original results. A signal can appear when fewer directions are tested. This descriptive check does not refit origin models or provide additional confirmatory tests. With three singleton lineages the table has only a header.

**Default HyDe screen**

The following method and peanut example apply when `--integrated` is omitted.

**Method**

**1 · Select a reference node.** A candidate event must pass the duplication filters described under GD_Detector. The screen groups events by their mapped species-tree node. For each node, count relaxed copy patterns and calculate the fraction with asymmetric retention.

```text
N = count(AABB) + count(AXBB) + count(AABX)
F = [count(AXBB) + count(AABX)] / N

Continue when N ≥ 10 and F ≥ 0.10.
```

`Complex` events contribute to neither term. With 18 AABB and two AXBB events, F = 0.10 and the node qualifies. With 19 AABB and one AXBB it fails. These are screening rules. They do not measure the probability of hybridization. Supplying `--mrca_node` restricts the search to the specified ancestor and leaves both rules in force.

**2 · Split a duplication into single-copy sets.** Starting at the duplication node, descend through any subtree in which a species occurs more than once. Stop at the first subtree on each path with at most one gene per species. Each stopped subtree forms a candidate column. If a daughter still contains paralogs, the event can yield more than two columns.

```text
Duplication
├─ daughter 1   ((A_1,B_1),C_1)       → column 1
└─ daughter 2   ((A_2,B_2),(A_3,C_2))
                 ├─ (A_2,B_2)          → column 2
                 └─ (A_3,C_2)          → column 3

Species         column 1    column 2    column 3
A               A_1         A_2         A_3
B               B_1         B_2         -
C               C_1         -           C_2
O               O_1         O_1         O_1
```

Each column represents a set of genes from a family alignment. Each row represents a species. With A, B and C as the focal clade and O as the outgroup, only column 1 has all four species. Combining the B gene of column 2 with the C gene of column 3 would join different copy histories.

**3 · Choose the outgroup gene.** By default, the program considers species from the sister branch of the focal reference node, nearest first by topological distance. For each event it searches the sister clades encountered while moving up the gene tree. For the first candidate species with a usable gene, it chooses the gene closest to the duplication node by tree distance and adds it to the event's columns.

When you specify an outgroup with `--outgroup_species`, the species must lie outside the focal clade and occur in the map and reference tree. A more distant outgroup can change which families contribute and how many sites are informative. Compare event IDs, outgroup genes and retained columns before attributing a change in γ to a biological difference.

**4 · Assemble one alignment per node, batch and outgroup.** Split the events into batches, group by the actual outgroup used and remove identical gene-ID columns within each group. For `k` focal species in the reference and `r` species rows in the assembled matrix, the minimum number of occupied rows per column is

```text
minimum occupied rows = min(r, max(4, k + 1))
```

Occupancy here means a gene ID is present. It says nothing about the number of informative nucleotide sites. Concatenate the surviving alignment blocks in the same order for all species. A missing sequence is padded with gaps to that block's length. Inspect the original alignment if a warning reports unequal sequence lengths.

**5 · Test species triplets.** HyDe compares nucleotide site patterns for an ordered triplet `(P1, H, P2)` and an outgroup. Each set of three focal species gives three choices for H. The parental order follows the sorted species names. The estimate γ depends on this order. H is a proposed hybrid in this test and can represent a different species in the next test.

Benjamini-Hochberg correction covers all tests of the run, including every node, outgroup and batch requested with `--split_groups`. Sort the P values from smallest to largest. For m tests, find the largest rank i satisfying `P(i) ≤ 0.05 × i/m`. Retain ranks through i only when their γ is strictly between 0 and 1 and their Z-score is neither NaN nor the error code ±99999.9. If no rank qualifies, the filtered table contains no signals.

**Peanut example · Which of the three species is the candidate hybrid?**

Use the five bundled gene families to test cultivated peanut and two wild relatives. The orange dot marks the selected ancestor. The reference tree shows only the four species used here, with schematic branch lengths.

![The common ancestor of Arachis duranensis and Arachis ipaensis also includes cultivated peanut, Arachis hypogaea. Medicago truncatula is the outgroup.](docs/figures/peanut-hyde.svg)

Use `--mrca_node ard,ari` to select the common ancestor of *A. duranensis* (`ard`) and *A. ipaensis* (`ari`). This includes *A. hypogaea* (`arh`). Each species takes a turn as the candidate hybrid. The outgroup is *Medicago truncatula* (`MED`).

```bash
ex=example_data/15_Hybrid_Tracer
PhyloTracer Hybrid_Tracer \
  --input_GF_list "$ex/gf.txt" \
  --input_Seq_GF_list "$ex/gf_aln.txt" \
  --input_sps_tree "$ex/sptree.nwk" \
  --input_imap "$ex/gene2sps.imap" \
  --mrca_node ard,ari \
  --outgroup_species MED \
  --output_dir demo/15
cut -f1-7 demo/15/hyde_filtered_out.txt
```

**Read the output**

Only one of the three tests passes the filter. The first seven columns are shown here with rounded values.

```text
Outgroup   P1    Hybrid   P2    Zscore   Pvalue    Gamma
MED        ard   arh      ari   2.2211   0.01317   0.16505
```

**Interpretation.** The retained row identifies cultivated peanut as the candidate hybrid, with *A. duranensis* and *A. ipaensis* as possible parental relatives. The estimate γ ≈ 0.165 applies to these five families and this parental order. It cannot establish exact historical parents or a genome-wide ancestry fraction.

**Check** · In `demo/15/hyde_summary.txt`, the peanut node (`S13` in this tree) has 272 duplication events, three tests and one retained signal. Those events come from five families and can share sequences. Use `hyde_out.txt` to see all three tests.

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
- `--split_groups` · Number of event batches. Default 1. For multiple batches, order events within each node by family ID and the two sorted sets of original daughter gene IDs, then split into batches differing by at most one event. Batches can share families and sequences. For replication across families or blocks, use `--integrated`.
- `--output_dir` · Default `hybrid_tracer/`. The example writes directly to `demo/15/`.

**Trace an ordinary batch.** With `--split_groups` greater than 1, look up the one-based data row of `hyde_out.txt` in `hyde_batches.tsv`. A blank `filtered_row` means that the test did not pass the run-wide filter. Use `gd_node`, `batch` and `outgroup` to find the events in `hyde_event_assignments.tsv`. The assignments include events even when a batch yields no test.

**If the log says “HyDe not run”** · Check the `note` field in `hyde_summary.txt`. For the peanut example, a complete column needs `ard`, `arh`, `ari` and `MED` together. An event marked `used` in `hyde_event_assignments.tsv` can still yield no eligible column. Match its `gd_event_id` to `hyde_gene_matrices_unified.csv` to see which species are missing.

**Limits of the inference** · A focal node can contain several species per lineage. HyDe tests individual species triplets and does not estimate a pooled γ for an entire clade. If only the candidate hybrid occurs in both daughter clades, the default two-species overlap rule excludes the event. Tightening `--deepvar` cannot by itself rule out ancient duplication followed by differential loss. A signal is not evidence of hybrid origin on its own.

**Default screen simulation check** · In a pre-registered simulation (1,000 families, base condition), applying the current correction to the raw tests yielded signals in 17/50 replicates without allopolyploid origin and 17/20 with it. Some replicates in the first group included introgression, so 17/50 does not estimate a false-positive rate under a strict no-gene-flow model.

The pre-registered Bonferroni analysis of the same data yielded 22/50 = 0.44 (95 % interval 0.300-0.587) and 17/20 = 0.85 (0.621-0.968), respectively. These frequencies describe the simulated scenarios. They do not give the probability of hybrid origin for a particular lineage.

---

### Hybrid_Visualizer

**16 · Which tested combinations contribute to the heatmap?**

**Method**

Group HyDe results by candidate hybrid species and place the parental pairs in species-tree order. The program uses 1 − γ when it reverses the parental order. It omits rows with missing or nonnumeric P values, γ outside the open interval (0, 1), or the HyDe error code |Z| = 99999.9.

**Read a cell.** Suppose two records for the same proposed hybrid and parental pair have γ = 0.20 and 0.70, with the parents reversed in the second record. Orient both to the first record before averaging. The two values become 0.20 and 0.30, giving a count of two and a mean of 0.25. The complementary orientation gives 0.75. Match the row and column parents to the source table when reporting a value.

In node mode each eligible record contributes once. A species with ten records therefore contributes ten times as much as one with a single record. An empty cell has no usable estimate. Do not replace it by zero when comparing panels.

**Before running** · Run Hybrid_Tracer above. This example reuses its unfiltered output and the matching species tree.

```bash
PhyloTracer Hybrid_Visualizer \
  --hyde_out demo/15/hyde_out.txt \
  --input_sps_tree example_data/15_Hybrid_Tracer/sptree.nwk \
  --output_dir demo/16
```

**Read the output**

Open `demo/16/arh.png` to see the retained peanut signal for the `ard`–`ari` pair. The unfiltered input also produces `ard.png` for a nonsignificant result. The test with `ari` as the candidate hybrid has an invalid Z-score and a negative γ, so it produces no plot.

**Check** · The plot can show configurations that failed the significance filter. A blank cell can reflect an untested combination or an unusable estimate. The node view summarizes species-level tests. It does not test a clade for hybrid origin.

**Required inputs**

- `--hyde_out` · Use `hyde_out.txt` for eligible estimates regardless of significance or `hyde_filtered_out.txt` for retained signals only.
- `--input_sps_tree` · Reference species tree in Newick format.

**Options and defaults**

- `--node` · Pool eligible records across candidate hybrid species within each clade. Each parental pair is summarized by its record count and mean γ. The default view separates hybrid species.
- `--output_dir` · Default `hybrid_visualizer/`. The example writes directly to `demo/16/`.

---

### Hybrid_Event

**18 · Which origin models fit a proposed polyploid?**

**Method**

**1 · Enumerate rooted quintets.** Choose a proposed polyploid H, two proposed parental relatives P1 and P2 and an external species E. A family must supply two distinct H genes and at least one gene from each of P1, P2 and E. The optional rooting species O orients the tree before extraction. E remains a member of every quintet.

With no subgenome labels, all unordered H pairs are eligible. With labels, use pairs containing one gene of each label. Prune the remaining genes from the rooted tree for each combination and count the resulting topologies. The command evaluates one supplied parent pair per run. It cannot search all unsupplied relatives.

**2 · Balance contributions across families.** With h eligible H genes and p, q and e genes from P1, P2 and E, a family without labels contributes `h(h−1)/2 × p × q × e` quintets. Write `n(f,t)` for the count of topology t in family f and `N(f)` for its total.

```text
weight(f,t) = n(f,t) / N(f)
score(M)    = Σ over f,t  weight(f,t) × ln Pr(t | M, fitted lengths)
```

In the example `F00008` contributes six quintets and `F00019` contributes one. Each quintet of the first family has weight 1/6. The single quintet of the second has weight 1. Each family contributes a total weight of one even when a large family produces many overlapping quintets.

**3 · Fit competing histories.** The multispecies coalescent supplies rooted topology probabilities for each proposed history. The program fits positive branch lengths by maximizing the weighted composite log likelihood, using six starting points for the Nelder–Mead search. The 11 base hypotheses comprise one two-parent model, four unsampled-parent or stem alternatives, two focal-duplication models and four alternatives with shared older duplications. Subgenome labels distinguish orientations for the asymmetric hypotheses.

**Four classes of origin**

- `allopolyploid_P1xP2` · Each sampled parental lineage contributes a copy.
- `one_parent_unsampled` · One contributor is unsampled or represented by an ancestral stem.
- `autopolyploid` · The duplication occurs on the focal lineage after divergence.
- `no_hybrid_specific_event` · A shared older duplication history explains the copies.

**4 · Decide how specific a call the data support.** Resample families or supplied blocks with replacement. Keep the fitted parameters fixed and recompute the score from the resampled contributions. Each replicate contributes one vote, divided equally among tied best scores. Sort by support and then fitted score. Retain all tied hypotheses at the 95% cumulative support boundary. A single represented class determines the call. Multiple classes yield `undetermined`.

For example, supports 0.72 and 0.25 reach 0.97 together. If the first hypothesis is an allopolyploid model and the second is a shared older duplication, the call remains unresolved even though one model wins most replicates. These frequencies describe stability under resampling. They are not posterior probabilities.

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

Read `hybrid_event_call.txt` first. Check `families_used` and `resampling_units`. The program warns that calls based on fewer than 20 resampling units are unreliable. Compare model fits in `hybrid_event_hypotheses.tsv` and check `hybrid_event_fits.tsv` for failed starts, iteration totals and the number of resamples with ties. Only converged finite fits compete. A model with no successful start stops the comparison. For each family, `hybrid_event_families.tsv` gives its status, quintet count and resampling unit.

**Check** · The example uses 200 families, 200 resampling units and 500 resamples. The `allo` hypothesis wins 495 of 500 resamples (support 0.990). It alone reaches the 95% threshold, giving `allopolyploid_P1xP2`. E supplies the outgroup gene in the quintet. O orients the input trees. The analysis assumes that you supplied H and both proposed parents.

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
- `--output_dir` · Default `hybrid_event/`. The example writes directly to `demo/18/`.

**If only one parent is known** · A second candidate is still required. The unsampled-parent class describes a possible history. It cannot discover the missing species. An old duplication followed by losses in the sampled parents can generate the same distribution as an unsampled parent attached at that point. Preserve an unresolved result when the data cannot separate the alternatives.

---

### HaploFinder

**17 · Where do gene-tree relationships change along a chromosome?**

**Method**

**1 · Classify gene pairs on rooted trees.** A supported speciation relationship gives a red raw pair. Opposite children of a supported duplication give a blue raw pair. For nested duplications the main analysis selects the independent innermost ones. Both the duplication and its children must meet the support cutoff. A structurally rejected tree contributes no gene-tree votes to either microsynteny comparison.

**2 · Establish chromosome correspondence.** The program checks explicit compatible chromosome suffixes, then numerical offsets for regularly numbered chromosome sets, and otherwise uses normalized anchor coverage with one-to-one matching. Suffix and offset rules check support across donor chromosomes. In the matching fallback a primary match is red. An unmatched B chromosome is assigned a blue homeologous link only to its strongest A partner when support reaches at least 1.15 times the runner-up. Ambiguous pairs keep their raw colour.

**3 · Compare raw and projected relationships.** Read `Raw_pair_color` and `Pair_color` independently. The former comes from the gene tree and the latter is used in the dot plot. These are the four combinations in the bundled output.

```text
Raw colour    Projected colour    Pairs
red           red                   236
blue          blue                  235
red           blue                   13
blue          red                    17
                                    ───
Total                               501
```

Thirty pairs change colour. That count describes disagreements between two classifications. Several pairs can arise from the same duplication or belong to one continuous region.

**4 · Look for local runs.** A confidently projected chromosome pair must have enough pairs for a scan. Consecutive anchors in a collinear chain can be at most 50 genes apart on each genome. The signal is raw blue on a primary projection or raw red on a homeologous projection. A qualifying run must reach the minimum gene count and have background pairs on both sides in the same chain. Near a chromosome end in B, background on the inner side can suffice.

With the default minimum of five, a run involving six distinct A genes and only four distinct B genes has length four and fails. A reported zone is a follow-up candidate. Missing parental genes, assembly errors or differential loss can produce a similar pattern. Check independent sequence and read evidence before inferring conversion or exchange direction.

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
- `--output_dir` · Default `haplofinder/`. The example writes directly to `demo/17/`.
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

**Why the regional view can differ from the dot plot.** Microsynteny requires a supported duplication with B in both daughters and with its species inside the reference clade defined by B and the specified parents. A pair whose common ancestor is that duplication is blue. A supported speciation below a qualifying duplication can give a red link. A speciation outside all such duplications gets no red link here. Conflicting tree votes use the majority colour. Ties remain uncoloured.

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

## Reporting a reproducible analysis

Keep the source fingerprint (`source_sha256`) and Git revision when available in `run_info.json`. Record the version, the reference tree and rooting rule, the number of input and retained families, thresholds changed from their defaults, and the unit counted in each result. For a hybridization analysis also report taxon order, the outgroup and any shared families or resampling blocks. Keep the original inputs, command log, run record and skip report together.

**Support** · Report reproducible issues in YiyongZhao/PhyloTracer on GitHub. Include the command, `PhyloTracer --version`, operating system and a minimal example. Remove private paths and unpublished identifiers from shared logs.

**License** · MIT. The full license and copyright notice are included in the source distribution.
