<p align="center">
  <img src="logo/PhyloTracer_logo.png" width="92" alt="PhyloTracer logo">
</p>

# PhyloTracer: an integrative framework for gene tree-guided evolutionary genomics

![Version 1.1.2](https://img.shields.io/badge/Version-1.1.2-146B74)
![Python 3.12](https://img.shields.io/badge/Python-3.12-316998)
![MIT license](https://img.shields.io/badge/License-MIT-465873)

PhyloTracer connects gene copies to species through a gene-to-species map. Its 18 commands trace evidence from a branch in a gene tree to an evolutionary hypothesis on a reference tree.

| Research question | Analysis | Evidence to inspect |
|---|---|---|
| Which edge roots a family? | Phylo_Rooter and Tree_Comparator | Outgroup separation, score gap and shared clusters |
| Which genes form candidate ortholog groups? | OrthoFilter_LB, OrthoFilter_Mono and Ortho_Retriever | Removed tips and species retained per group |
| Where did a duplication occur, and which copies remain? | GD_Detector and GD_Loss_Tracker | Shared species, mapped node and daughter lineages |
| Which hybrid origin is consistent with the data? | Hybrid_Tracer, Hybrid_Event and HaploFinder | Site patterns, family support and chromosome assignments |

**Keep the original multi-copy families.** Selecting one gene per species removes the overlap needed to detect duplications. Use separate copies for filtering and ortholog retrieval.

Run examples from the source directory. Their numbers match the folders in `example_data/`.

## Installation

Use Bash on Linux or macOS. The examples on this page use **main**, including the optional GD loss check and multi-reference HaploFinder. Record the commit hash with your analysis. For the published [v1.1.2 release](https://github.com/YiyongZhao/PhyloTracer/tree/v1.1.2), use `--branch v1.1.2` and its matching README.

If you already have the source ZIP, extract it and start at `conda create` in the directory containing `pyproject.toml`.

```bash
git clone --branch main --depth 1 https://github.com/YiyongZhao/PhyloTracer.git
cd PhyloTracer
git rev-parse HEAD
conda create -n phylotracer python=3.12 -y
conda activate phylotracer
python -m pip install ".[viz]"
PhyloTracer --version
```

Expected output is `PhyloTracer 1.1.2`. The `viz` extra installs PyQt5 for tree figures. For analyses that need only tables and Newick output, use `python -m pip install .` instead. On a Linux server without a display, set `export QT_QPA_PLATFORM=offscreen` before plotting.

**Without Conda** · Use a Python 3.12 virtual environment in the source directory.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install ".[viz]"
PhyloTracer --version
```

**With Docker** · Build from the same checkout. Mount the complete directory to preserve relative paths.

```bash
docker build -t phylotracer:1.1.2 .
docker run --rm -v "$PWD":/data phylotracer:1.1.2 --version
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

The final log entry should include `Skipped trees: 0 of 100 listed gene trees.`

In the bundled run, 93 families used an outgroup edge and 7 used the empirical Bayes score. These counts describe how the roots were selected. They do not establish which roots are biologically correct.

**Read one result.** The first three fields of `root_basis.tsv` identify the family, the rooting rule and the outgroup layer.

| tree_id | root_basis | outgroup_layer |
|---|---|---:|
| OG0000622_254 | ebc | 1 |
| OG0000629_253 | ebc | 1 |
| OG0000630_253 | outgroup | 1 |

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

**1 · Identify the outgroup.** Starting at the species-tree root, descend until the family occurs on both sides of a split. Choose the side with fewer species in the reference tree, taking the first child on a tie. A supplied outgroup takes precedence if represented. Otherwise `manual_absent` records the return to this rule.

For families with more than three genes, a separating edge fixes the root directly when the outgroup is manual or comes from the reference root. With a fitted model, a split found only at a deeper layer still goes through scoring.

**2 · Learn from resolved families.** Empirical Bayes rooting (EBc) uses families of 4–300 genes with a clean reference root split. Map their nodes to species-tree ancestors and estimate branch-specific duplication, loss and fractionation rates. Five pooled pseudo-observations stabilize sparse estimates.

**3 · Rank the remaining edges.** For each edge *e*, let *R*(*e*) be the reconciliation log probability and *n* the tip count. Moving the root along the edge changes the variance of root-to-tip distances quadratically. Evaluate both endpoints and any interior minimum to obtain *V*(*e*).

![The clock term is minus n over two times the natural log of the minimum variance plus ten to the power minus twelve. The edge score sums the weighted reconciliation and clock terms.](docs/figures/method-root.svg)

Rank scores to nine decimal places, breaking ties by the sorted original gene names. The small constant keeps the logarithm finite at zero variance. A lower variance favours clock-like evolution, while a higher reconciliation score favours the learned duplication and loss history.

To learn the two nonnegative weights, remove the smaller side of known root splits and predict its attachment edge. Two folds supply rates for each other. A conditional logistic model fits the weights. With fewer than ten usable attachment examples the reconciliation weight is 1 and the clock weight is 0.

**4 · Check the fallback.** With fewer than 20 eligible families or a nonbinary reference root, try the separating edge for the selected outgroup, then the outgroup placement rule, then minimize twice the duplication count plus the loss count. A two- or three-gene tree uses its separating edge when available. A single-species tree or a small tree without such an edge keeps its root or receives a midpoint root.

**Interpret the margin.** In the bundled example the first EBc decision has `score_gap = 0.002738` and `ambiguous = 0`. The two edges have distinct but very similar scores. The output rounds the gap to six decimals. A second edge within 10<sup>−9</sup> of the winning score sets `ambiguous = 1`. Compare gaps within a fit. A gap has no universal probability interpretation. Missing branch lengths make the clock term depend on edge counts.

**Run on your own trees**

```bash
PhyloTracer Phylo_Rooter \
  --input_GF_list GF_ID2path.imap \
  --input_imap gene2sps.imap \
  --input_sps_tree sptree.nwk \
  --output_dir my_roots
```

**Output.** Each `<family_ID>.nwk` is a rooted tree. Open `root_basis.tsv` for the rule used per family and `stat_matrix.csv` for `root_method`, `score_gap` and `ambiguous`.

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

Mode 1 compares pairs of gene trees. Mode 2 compares each gene tree with the reference. For `species_rf`, restrict both trees to shared taxa. Let *G* and *S* be their sets of distinct rooted species clusters. Exclude singletons and the complete taxon set.

![Count clusters unique to either tree. Divide by the sum of the two cluster counts to normalize.](docs/figures/method-distance.svg)

**Example.** Two trees with 8 and 10 clusters, including 7 in common, give *d* = 8 + 10 − 14 = 4 and a normalized distance of 4/18 ≈ 0.222. A zero denominator gives `NA` in the command-line output. Check taxon overlap before ranking comparisons.

The gene tree `(C,((A_1,B_1),(A_2,B_2)));` and the reference `(C,(A,B));` each contain just one distinct cluster, {A, B}. Their species distance is zero despite the extra copies.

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

**Output.** Open `tree_comparator_mode2.tsv` or `tree_comparator_mode1.tsv`. Read `shared_species_count`, `distance`, `maximum_distance` and `normalized_distance` together.

**Check.** In the example, OG0004492_64 has 30 shared species and a distance of 0 out of 56. When the maximum is zero, the normalized value is `NA`. Check the denominator before comparing families.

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

Collapse internal branches below the cutoff and retain branches exactly at it. Unknown support fails a positive cutoff. The two children of a bifurcating root are protected.

A removed edge of length 0.02 adds 0.02 to each child edge. Root-to-tip lengths are preserved, but sibling distances can change. Re-expansion cannot recover the original split.

```bash
ex=example_data/03_PhyloTree_CollapseExpand
PhyloTracer PhyloTree_CollapseExpand \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --support_value 50 \
  --output_dir demo/03
```

**Output.** Each `<family_ID>.nwk` preserves the tips and may contain multifurcations. Check the branching pattern around a collapsed edge.

**Check.** Resolving a polytomy inserts arbitrary splits. Their zero supports distinguish these edges from supported relationships. Keep the original input for named internal nodes.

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

Convert support between 0–1 and 0–100. A non-root internal value above 1 selects the percentage scale for the entire tree. With both 0.8 and 95 present, the program reads 0.8 as 0.8%. A double label such as `80/95` contributes its first value.

```bash
ex=example_data/04_PhyloSupport_Scaler
PhyloTracer PhyloSupport_Scaler \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --scale_to 100 \
  --output_dir demo/04
```

**Output.** Inspect the internal support labels in `<family_ID>.nwk`. Keep the method that produced the labels in your analysis notes.

**Check.** Scaling retains the original meaning of a support value. A posterior probability remains a posterior probability after conversion.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--scale_to` · Target scale, 1 or 100.

**Options and defaults**

- `--threads` · Worker processes. Default 1.
- `--output_dir` · Default `support_scaler_tree/`. The example writes directly to `demo/04/`.

---

### BranchLength_NumericConverter

**05 · How can I export branch lengths as decimals?**

Set precision using the shortest meaningful branch. At seven decimal places `1.23e-05` becomes `0.0000123`. At four it becomes zero. Keep the original lengths for rooting and distance-based filters.

```bash
ex=example_data/05_BranchLength_NumericConverter
PhyloTracer BranchLength_NumericConverter \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --output_dir demo/05
```

**Output.** Open `<family_ID>.nwk` and check the shortest nonzero branches before passing the tree to another program.

**Check.** A value smaller than half the last decimal place rounds to zero. Increasing precision preserves shorter branches.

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

Let *d* be the focal root-to-tip distance, *m* the mean over all tips and *s*<sub>raw</sub> the mean over sister tips. A lower bound on the sister mean limits inflation from very short branches.

![Subtract the tree or sister mean from the focal distance and divide by that mean. Bound the sister mean below by one tenth of the tree mean.](docs/figures/method-branch.svg)

**Example.** With one tip at 0.30 and four at 0.05, *m* = 0.10. A sister at 0.05 gives RRBR = 2 and SRBR = 5. Only the sister rule passes because SRBR reaches 2.5 and RRBR reaches the 0.25 guard. The default `or` removes the tip, while `and` retains it in this round.

Skip a tip with no sister, zero distance or a zero tree mean. Recompute both ratios after each round. Stop before a round would leave fewer than two tips. Inspect flagged sequences for alignment errors, root uncertainty and genuine rate variation.

```bash
ex=example_data/06_OrthoFilter_LB
PhyloTracer OrthoFilter_LB \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --rrbr_cutoff 5 \
  --srbr_cutoff 2.5 \
  --output_dir demo/06
```

**Output.** Use `delete_gene/` to inspect the gene IDs and both ratios. The corresponding Newick files are in `pruned_tree/`.

**Check.** In the example, `DUN_0004390` from `OG0000622_254` has RRBR = 0.97 and SRBR = 18.69. It meets the sister criterion alone. Inspect nearby branches and the alignment before treating it as contamination.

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

The nested method examines the sister group of a gene and the sister group of its parent. If both contain only the same other lineage, the enclosing split has adequate support and the reference tree rules out that nesting, the gene is removed. The test repeats after pruning.

**Example.** For `((X,A1)92,(A2,A3));`, X belongs to lineage *b* and A1–A3 to *a*. The sister and the adjacent clade both contain only *a*. Support 92 passes the default 70 cutoff. X qualifies if the reference places *b* outside *a*. An unlabelled gene cannot be selected. Trees without numerical support use topology alone and produce a warning.

A nested group of two or more genes is reported by default. With `--remove_clusters` it must be smaller than its host and either separated from the rest of its own lineage or smaller than the neighbouring host genes. A split inserted to resolve a polytomy cannot supply positive support.

**Alternative method · dominant-lineage purity**

For `--method purity`, let `N` be the number of labelled tips in the focal clade, `T` the number from the dominant lineage and `k` the size of a candidate foreign group. The algorithm ranks candidate groups using both trees.

- `D` measures how many levels the species-tree MRCA moves toward the root when the candidate species join the target species.
- `H` measures how many gene-tree edges separate the candidate node from the root of the dominant clade.
- `k/N` measures the candidate's share of the clade. Small, deeply nested, distantly related groups rank higher when other factors are equal.

Purity is *T/N*. Rescale each of *D* and *H* over the candidates in the clade. A constant predictor receives weight 1 for every candidate.

![Scale D and H separately by adding one to each difference from the minimum and dividing by the range plus one. Multiply the scaled terms by minus log base ten of k over N plus 0.0001.](docs/figures/method-purity.svg)

The local cap is the larger of one tip and the integer part of `--max_remove_fraction` times *N*.

**Selection and stopping rules**

1. Identify a dominant clade with at least two target tips and an initial purity of at least 0.90. The requested final purity is a separate threshold (0.95 by default).
2. Rank candidates by decreasing score, breaking ties by the lexicographically smallest internal tip label in each candidate (species code and within-species index). The first pass preserves at least one tip from every non-target lineage. If purity remains too low, a second pass may remove the last tip of such a lineage.
3. In either pass, skip a group that would exceed the remaining allowance and consider smaller groups later in the ranking. Stop when the target purity is reached, the allowance is exhausted or no eligible candidates remain. A separate cap based on the original tree size limits removals across rounds.

Purity logs list only removed tips (`removed_flag = 1`). The candidate rank (`removal_rank`) can repeat for tips in one group or skip groups that were retained.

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

**Output.** In nested mode the `delete_gene/` report includes retained clusters (`removed_flag = 0`). Inspect `pruned_tree/` for the filtered tree.

**Check.** Use independent lineage definitions and rooted trees. Incomplete lineage sorting, gene loss and hidden paralogy can all create unexpected placements.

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

**Output.** `ortho_retriever_summary.txt` contains one Newick tree per group. `ortholog_trees.tsv` has one row per family with at least one retained group. Each populated OG column lists the ingroup gene IDs for that group, separated by commas. The principal group is T1. Minor groups follow in decreasing size, with ties resolved by sorted original gene IDs. OG_n always corresponds to Tn, so filtering can leave an empty column. For example, if T2 is removed and T3 remains, its genes stay in OG_3. With `--add_outgroup`, check `ortholog_outgroup_report.tsv` for the added genes. With anchors, `ortholog_synteny_report.tsv` gives the support fraction.

**Check.** The standalone example yields 770 groups from 100 supplied families. Reciprocal loss can leave different paralogs in different species even when a group has one sequence per species.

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

Replace gene IDs with species names and count identical rooted topologies. For relative groups, start with the most complete remaining tree and assign compatible trees with Robinson–Foulds distance zero on shared species. Repeat with the next unassigned tree.

Supply rooted single-copy trees. Families containing a repeated species or only one species are skipped.

**Representative choice.** Consider the seed `((A,B),(C,D));` and the partial trees `((A,B),C);` and `((A,B),D);`.

Each partial tree agrees with the seed after restriction. Both can join it. Now consider two complete trees `(((A,B),C),D);` and `(((A,B),D),C);`. The partial tree `((A,B),C);` agrees with both after D is removed. It joins the first compatible seed. The algorithm orders seeds by decreasing species count, then topology string and tree ID. Each input belongs to only one group.

**What to report.** Use absolute counts for identical rooted topologies with a fixed species set. With differing taxon coverage, report relative counts as assignments to a representative. In the example, the largest absolute class contains 158 trees and the largest relative group contains 298. Those counts can refer to different representatives.

```bash
ex=example_data/08_TreeTopology_Summarizer
PhyloTracer TreeTopology_Summarizer \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_imap "$ex/gene2sps.imap" \
  --output_dir demo/08
```

**Output.** `absolute_topology.txt` and `relative_topology.txt` give counts and contributing tree IDs. The two `merge_*.pdf` files show the leading groups.

**Check.** The example includes 9,630 trees. Its most frequent absolute topology occurs 158 times. Relative groups depend on the choice of representative tree. Two members of a group can disagree with each other.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--visual_top` · Number of leading topologies to plot. Default 10.
- `--output_dir` · Default `tree_topology_summarizer/`. The example writes directly to `demo/08/`.

---

### Tree_Visualizer

**09 · Where do gene annotations fall on the tree?**

Join each tip to its annotation layers by gene ID and draw the layers in input order. Numerical values are binned in steps of ten up to 100. Missing cells appear white. An optional duplication overlay applies the same overlap tests as GD_Detector.

Supply one two-column map per categorical track and a matrix with a header for numerical tracks. Match rows by gene ID. Values of 10 and 10.1 fall in adjacent bins. Negative values and values above 100 share an overflow colour. Use `--keep_branch 1` to retain branch lengths.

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

**Output.** Open one of the 20 family PDFs in `demo/09/`. Read the family and order columns from left to right, then inspect the sample values.

**Check.** A missing annotation can indicate an ID mismatch. Compare one labelled and one unlabelled gene with the source files. The plotting routine resolves polytomies for display. Treat any resulting extra splits as unresolved in the original tree.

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

**1 · Locate the event and measure overlap.** Let `L` and `R` be the species sets of the two gene-tree daughters. Count each species once within each daughter. Map the parent to species-tree node `M`. Let `desc(M)` contain every sampled species under that reference node, including species absent from this family.

![Map the union of daughter species to its MRCA. Divide the intersection size by the size of that clade. Measure the depth from the mapped node to the MRCA of shared species.](docs/figures/method-gd.svg)

Evaluate the depth difference only if *I* contains at least one species. Count edges on the species tree, irrespective of branch length.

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

**Output.** `gd_result_relaxed.txt` lists gene pairs. Count distinct events using `tree_ID` and `gd_id` together. `gd_type_relaxed.tsv` summarizes events by reference node. `numed_sptree.nwk` supplies the matching node labels. Strict mode writes the corresponding `strict` tables.

**Check.** With child support set to 50, the bundled run returns 234 candidate events. At S1, 36 events occur in 28 of 162 mapped clades. Use `GD_clades / NUM` for the fraction of clades with a duplication. This gives `GD_clade_ratio` = 28 / 162 ≈ 17.3 %. In contrast, `GD_ratio` counts events per mapped clade (36 / 162 ≈ 22.2 %). It can exceed 100 % when clades contain several events. Complementary loss can erase all overlap and leave a duplication undetected.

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

**Output.** Open `gd_visualizer.pdf` and match a node to the corresponding row of `gd_type_relaxed.tsv`.

**Check.** Node labels can change when a species tree is renumbered. Always use the numbered tree generated with the event table.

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

**Before running.** Supply rooted gene trees. If any root has fewer or more than two children, the whole run stops before analysis and identifies the family and file. Inspect the root or use `Phylo_Rooter`. Two children alone cannot establish that the root is biologically correct.

**What the states count.** For each species below an accepted duplication, inspect the two gene-tree daughters. Three genes from daughter 1 and one from daughter 2 give state 2. Four genes from daughter 1 alone give state 1. At each internal node, count a daughter once if any descendant species retains it. Labels A and B identify the two daughters within a single duplication. Use gene IDs to compare events.

| Path states | Recorded decreases | Terminal class |
|---|---|---|
| 2 → 2 → 1 | `2_1` | `2_1` |
| 2 → 1 → 0 | `2_1` and `1_0` | `2_0` |
| 2 → 0 → 0 | `2_0` | `2_0` |

A direct `2_0` contributes one transition record. Its resolution does not establish that the two biological losses happened simultaneously.

**Where a loss is counted.** For each duplication, group species by the transition and the daughter lost. Parsimony assigns one loss to the largest clade in which every descendant shares that change. An internal clade below the support threshold is skipped without splitting it into terminal losses.

**Missing observations.** A species missing from the entire family can contribute a `2_0` by default. Check `Species in family`. Use `--no-include_unobserved_species` to mark these species `NA` in the species table. Their numeric paths can still contribute to loss counts. The `--target_species` filter restricts the export after inference.

```bash
ex=example_data/12_GD_Loss_Tracker
PhyloTracer GD_Loss_Tracker \
  --input_GF_list "$ex/GF_ID2path.imap" \
  --input_sps_tree "$ex/sptree.nwk" \
  --input_imap "$ex/gene2sps.imap" \
  --subclade_support 50 \
  --ils_check \
  --output_dir demo/12
```

**Output.** `gd_loss.csv` records species states and paths. `gd_loss_events.tsv` locates inferred transitions. `gd_loss_node_summary.tsv` counts them by node. Keep all three files with `numed_sptree.nwk`.

**Read one shared loss.** In `gd_loss_events.tsv`, find family `OG0000629_253`, GD 12. At S10, GLY and PHA both lack daughter A and retain B. Parsimony assigns one `2_1` event to S10 with `N affected species` equal to 2. If the two species had lost opposite daughters, they would not share this assignment.

**Why is it flagged?** The example enables the optional `--ils_check`. In `gd_loss.csv`, GLY and PHA each have four genes in B. Even after counting each maximal single-species subtree once, both species have multiple lineages in B (`multiple_effective_copies`). Each also has a gene outside this duplication in the local tree (`outside_gene`). The search stops before crossing the next accepted ancestral duplication, or at the root. Both species show a conflict, so the shared event is marked `conflict` and still counts once.

| Loss check | Where it appears | Interpretation |
|---|---|---|
| `conflict` | Species and events | A species has conflicting evidence, or all observed affected species do for a shared event. Nesting within another accepted duplication mapped to the same species node also flags a loss. |
| `mixed` | Events | Only some observed affected species show a conflict. Compare their species rows. |
| `unobserved` | Species and events | The species, or every affected species for an event, is absent from the family. Check sampling and annotation. |
| `upstream_conflict` | Events | A preceding `2_1` was flagged. Review it together with the subsequent `1_0`. |
| `no_conflict` | Species and events | No checked conflict was found. A missed gene can still mimic a loss. |
| `not_applicable` | Species | Both daughters are represented. |

`Check note` lists the reasons for each flag. The check uses all affected species before `--target_species` restricts the export. Incomplete lineage sorting (ILS), additional duplications and tree error can produce similar patterns. Inspect the original tree before excluding an event, especially for direct or sequential losses of both copies.

**Required inputs**

- `--input_GF_list` · Tab-separated family ID and path to one rooted Newick gene tree per row.
- `--input_sps_tree` · Rooted, bifurcating reference species tree in Newick format.
- `--input_imap` · Gene ID and species code for every tree tip.

**Options and defaults**

- `--target_species` · Restrict reported paths to this species. Repeat for additional species.
- `--gd_node` · Select duplications originating at the MRCA of two species, e.g. `A,B`. Repeat for additional origins.
- `--include_unobserved_species` · Include species missing from the entire family by default. Use `--no-include_unobserved_species` to mark their terminal state as NA.
- `--ils_check` · Add `Loss check` and `Check note` to the species and event tables. Off by default. All assignments, node counts and plots stay unchanged.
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

Draw the tracker counts on its numbered reference tree. The visualizer first looks for the node summary beside `gd_loss.csv` and can reconstruct counts from the event table if the summary is absent.

**Reconstruct one plotted total.** In `gd_loss_node_summary.tsv`, `Node loss count` is the sum of `P2_0`, `P2_1` and `P1_0`. The ACT row of the example contains 0, 18 and 0, respectively. Its 18 assigned decreases can coexist with zero duplications originating at ACT because the duplications occurred deeper in the tree. A loss count divided by the number of duplications originating at the same node would therefore have the wrong denominator.

**Before running** · Run GD_Loss_Tracker above to create `demo/12/`.

```bash
PhyloTracer GD_Loss_Visualizer \
  --gd_loss_result demo/12/gd_loss.csv \
  --input_sps_tree demo/12/numed_sptree.nwk \
  --output_dir demo/13
```

**Output.** Open `gd_loss_visualizer.pdf` and compare the plotted counts with `gd_loss_node_summary.tsv`.

**Check.** Keep the output directory together. The terminal states alone cannot reconstruct all branch assignments. Verify the plotted counts against `gd_loss_node_summary.tsv`.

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

**15 · Which focal lineage shows a reproducible hybridization signal?**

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

**Expected result.** Two of the three directions are testable. Neither passes the replication test. Five families are insufficient for an origin call.

**Input checks.** Tree and alignment lists must have matching family IDs. Each tree gene must occur in its alignment, and gene IDs must be unique across families. Each alignment must have equal-length sequences. Only columns with A, C, G or T in all four selected sequences contribute.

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

**Replication across groups.** For each direction, order the one-sided HyDe probabilities from the *K* planned groups. The Bonferroni partial conjunction test asks whether a strict majority supports the same direction. Let *P*<sub>(r)</sub> denote the *r*th smallest probability.

![A strict majority requires floor of K over two plus one groups. Multiply the r-th smallest P value by K minus r plus one and cap at one.](docs/figures/method-groups.svg)

With five groups the third-smallest probability determines the test. A third-smallest value of 0.01 gives 0.03 before Holm correction across all planned directions and trios. The screening threshold is 0.05.

Missing or invalid results and nonpositive Z scores contribute *P* = 1. Fewer than *r* valid estimates make the direction untestable. For valid positive Z scores with a rounded zero, `P_tail` recovers the normal tail. Median γ and its interquartile range summarize valid estimates in alphabetical parent order. Linkage, selection of duplications and systematic copy loss can affect the result.

**Outgroup copies and filtering.** Among copies within 10<sup>−12</sup> of the shortest tree distance, prefer the most A, C, G and T bases in the alignment. Resolve any remaining tie by the original gene ID. This rule applies to both modes. Inspect the log for ties and `gd_filters.json` for candidate and accepted duplication counts plus the first reason for each exclusion. A single shared species or deeply nested overlap can fail the default screen. Zero eligible duplications leave the question unresolved.

With *a*, *b* and *c* species per lineage there are *abc* trios. Each requires up to 3*K* HyDe tests and 33 model fits. All trios share a family partition.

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

1. Find the family and `event_key` in `details/gd_diagnostics.tsv`. Each split has three rows, one per candidate hybrid. Count its fragments and sites only once.
2. Compare `actual_failures` with `ordinary_failures` to separate the applied GD filters from the ordinary defaults. With no shared species the depth difference is undefined.
3. Compare `H_shared` with `H_total` for lineage coverage. Check `complete_trio_possible`, `outgroup_gene` and `extraction` in turn. A blank fragment count means extraction was skipped. Zero means no usable quartet.

For example, in `((P1,H1),(H2,P2))`, H1 and H2 are copies from a single species H. If the shared species lies four levels below the mapped node, the ordinary defaults fail both `shared_species` and `deepvar`. The integrated defaults allow the duplication. With an outgroup present, it still yields `incomplete_daughters` because neither copy occurs with both relatives. Inspect the independent family eligibility check in `event/family_support.tsv`. Missing HyDe evidence leaves the question open.

**Sensitivity to individual members.** For each species in a multispecies lineage, remove every trio containing that species in any role, then recompute Holm across the remaining directions. The trees, fragments, family partition and group P values stay fixed. The table lists testable and signal-bearing H species as JSON arrays. Compare them with the original results. A signal can appear when fewer directions are tested. This descriptive check does not refit origin models or provide additional confirmatory tests. With three singleton lineages the table has only a header.

**Default HyDe screen**

The following method and peanut example apply when `--integrated` is omitted.

**1 · Select a reference node.** A candidate event must pass the duplication filters described under GD_Detector. The screen groups events by their mapped species-tree node. For each node, count relaxed copy patterns and calculate the fraction with asymmetric retention.

Let *N* count `AABB`, `AXBB` and `AABX` events together. The node qualifies when *N* ≥ 10 and the fraction *F* of `AXBB` and `AABX` events among these reaches 0.10.

`Complex` events contribute to neither term. With 18 AABB and two AXBB events, F = 0.10 and the node qualifies. With 19 AABB and one AXBB it fails. These are screening rules. They do not measure the probability of hybridization. Supplying `--mrca_node` restricts the search to the specified ancestor and leaves both rules in force.

**2 · Split a duplication into single-copy sets.** Starting at the duplication node, descend through any subtree in which a species occurs more than once. Stop at the first subtree on each path with at most one gene per species. Each stopped subtree forms a candidate column. If a daughter still contains paralogs, the event can yield more than two columns.

For daughters `((A_1,B_1),C_1)` and `((A_2,B_2),(A_3,C_2))`, the second daughter splits again because A occurs twice.

| Species | Column 1 | Column 2 | Column 3 |
|---|---|---|---|
| A | A_1 | A_2 | A_3 |
| B | B_1 | B_2 | — |
| C | C_1 | — | C_2 |
| O | O_1 | O_1 | O_1 |

Each column represents a set of genes from a family alignment. Each row represents a species. With A, B and C as the focal clade and O as the outgroup, only column 1 has all four species. Combining the B gene of column 2 with the C gene of column 3 would join different copy histories.

**3 · Choose the outgroup gene.** By default, the program considers species from the sister branch of the focal reference node, nearest first by topological distance. For each event it searches the sister clades encountered while moving up the gene tree. For the first candidate species with a usable gene, it chooses the gene closest to the duplication node by tree distance and adds it to the event's columns.

When you specify an outgroup with `--outgroup_species`, the species must lie outside the focal clade and occur in the map and reference tree. A more distant outgroup can change which families contribute and how many sites are informative. Compare event IDs, outgroup genes and retained columns before attributing a change in γ to a biological difference.

**4 · Assemble one alignment per node, batch and outgroup.** Split the events into batches, group by the actual outgroup used and remove identical gene-ID columns within each group. For *k* focal species and *r* species rows, require at least min(*r*, max(4, *k* + 1)) occupied rows per column.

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

**Output.** Only one of the three tests passes the filter. The table shows the first seven fields, rounded for display.

| Outgroup | P1 | Hybrid | P2 | Z | *P* | γ |
|---|---|---|---|---:|---:|---:|
| MED | ard | **arh** | ari | 2.2211 | 0.01317 | 0.16505 |

**Interpretation.** The retained row identifies cultivated peanut as the candidate hybrid, with *A. duranensis* and *A. ipaensis* as possible parental relatives. The estimate γ ≈ 0.165 applies to these five families and this parental order. It cannot establish exact historical parents or a genome-wide ancestry fraction.

**Check.** In `demo/15/hyde_summary.txt`, the peanut node (`S13` in this tree) has 272 duplication events, three tests and one retained signal. Those events come from five families and can share sequences. Use `hyde_out.txt` to see all three tests.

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

**Output.** Open `demo/16/arh.png` to see the retained peanut signal for the `ard`–`ari` pair. The unfiltered input also produces `ard.png` for a nonsignificant result. The test with `ari` as the candidate hybrid has an invalid Z-score and a negative γ, so it produces no plot.

**Check.** The plot can show configurations that failed the significance filter. A blank cell can reflect an untested combination or an unusable estimate. The node view summarizes species-level tests. It does not test a clade for hybrid origin.

**Required inputs**

- `--hyde_out` · Use `hyde_out.txt` for eligible estimates regardless of significance or `hyde_filtered_out.txt` for retained signals only.
- `--input_sps_tree` · Reference species tree in Newick format.

**Options and defaults**

- `--node` · Pool eligible records across candidate hybrid species within each clade. Each parental pair is summarized by its record count and mean γ. The default view separates hybrid species.
- `--output_dir` · Default `hybrid_visualizer/`. The example writes directly to `demo/16/`.

---

### Hybrid_Event

**18 · Which origin models fit a proposed polyploid?**

**1 · Enumerate rooted quintets.** Choose a proposed polyploid H, two proposed parental relatives P1 and P2 and an external species E. A family must supply two distinct H genes and at least one gene from each of P1, P2 and E. The optional rooting species O orients the tree before extraction. E remains a member of every quintet.

With no subgenome labels, all unordered H pairs are eligible. With labels, use pairs containing one gene of each label. Prune the remaining genes from the rooted tree for each combination and count the resulting topologies. The command evaluates one supplied parent pair per run. It cannot search all unsupplied relatives.

**2 · Balance contributions across families.** For family *f*, count the eligible quintets (*N*<sub>f</sub>) and those with topology *t* (*n*<sub>ft</sub>). Under model *M*, θ denotes branch lengths in coalescent units.

![Weight each topology by its frequency within its family. Sum weighted log probabilities over families and topologies.](docs/figures/method-quintets.svg)

In the example `F00008` contributes six quintets and `F00019` contributes one. Each quintet of the first family has weight 1/6. The single quintet of the second has weight 1. Each family contributes total weight one. For numerical stability, the code floors topology probabilities at 10<sup>−300</sup> before taking logarithms.

**3 · Fit competing histories.** The multispecies coalescent supplies rooted topology probabilities for each proposed history. The program fits positive branch lengths by maximizing the weighted composite log likelihood, using six starting points for the Nelder–Mead search. The 11 base hypotheses comprise one two-parent model, four unsampled-parent or stem alternatives, two focal-duplication models and four alternatives with shared older duplications. Subgenome labels distinguish orientations for the asymmetric hypotheses.

**Four classes of origin**

- `allopolyploid_P1xP2` · Each sampled parental lineage contributes a copy.
- `one_parent_unsampled` · One contributor is unsampled or represented by an ancestral stem.
- `autopolyploid` · The duplication occurs on the focal lineage after divergence.
- `no_hybrid_specific_event` · A shared older duplication history explains the copies.

**4 · Decide how specific a call the data support.** Resample families or supplied blocks with replacement. Keep the fitted parameters fixed and recompute the score from the resampled contributions. Each replicate contributes one vote, divided equally among tied best scores. Sort by support and then fitted score. At the 95% cumulative support boundary, retain additional hypotheses tied in both support and fitted score. A single represented class determines the call. Multiple classes yield `undetermined`.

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

**Output.** Read `hybrid_event_call.txt` first. Check `families_used` and `resampling_units`. The program warns that calls based on fewer than 20 resampling units are unreliable. Compare model fits in `hybrid_event_hypotheses.tsv` and check `hybrid_event_fits.tsv` for failed starts, iteration totals and the number of resamples with ties. Only converged finite fits compete. A model with no successful start stops the comparison. For each family, `hybrid_event_families.tsv` gives its status, quintet count and resampling unit.

**Check.** The example uses 200 families, 200 resampling units and 500 resamples. The `allo` hypothesis receives support 0.990, allowing for shared votes on ties. It alone reaches the 95% threshold, giving `allopolyploid_P1xP2`. E supplies the outgroup gene in the quintet. O orients the input trees. The analysis assumes that you supplied H and both proposed parents.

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

**1 · Classify gene pairs on rooted trees.** A supported speciation relationship gives a red raw pair. Opposite children of a supported duplication give a blue raw pair. For nested duplications the main analysis selects the independent innermost ones. Both the duplication and its children must meet the support cutoff. A structurally rejected tree contributes no gene-tree votes to either microsynteny comparison.

**2 · Establish chromosome correspondence.** The program checks explicit compatible chromosome suffixes, then numerical offsets for regularly numbered chromosome sets, and otherwise uses normalized anchor coverage with one-to-one matching. Suffix and offset rules check support across donor chromosomes. In the matching fallback a primary match is red. An unmatched B chromosome is assigned a blue homeologous link only to its strongest A partner when support reaches at least 1.15 times the runner-up. Ambiguous pairs keep their raw colour.

**3 · Compare raw and projected relationships.** Read `Raw_pair_color` and `Pair_color` independently. The former comes from the gene tree and the latter is used in the dot plot. These are the four combinations in the bundled output.

| Raw classification | Projected red | Projected blue | Total |
|---|---:|---:|---:|
| Red | 236 | 13 | 249 |
| Blue | 17 | 235 | 252 |
| **Total** | **253** | **248** | **501** |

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

**Output.** Start with `haplofinder_output.tsv`. The bundled run reports 501 pairs. `Raw_pair_color` records the gene-tree classification. `Pair_color` gives the plotted colour after chromosome projection. The dot plot is available as `haplofinder_pairs_dotplot.pdf` and `haplofinder_pairs_dotplot.png`.

**Check.** A red raw pair has a supported speciation relationship. A blue raw pair has a duplication relationship. Inspect `Projection_type` and `Gene_conversion_zone` before interpreting a run. Several pairs can come from one family. Confirm proposed exchange regions with independent evidence.

Choose either one reference (all three `--species_a` arguments) or a multi-reference panel. Both use the following target inputs.

**Required inputs**

- `--input_GF_list` · Family ID and path to one Newick tree per row.
- `--input_imap` · Gene ID and species code for every tree tip.
- `--input_sps_tree` · Reference species tree in Newick format.
- `--species_b` · Second species code, usually the proposed polyploid.
- `--species_b_gff` · Six-column position file for species B.
- `--species_b_lens` · Chromosome names and gene counts for species B.

**Options and defaults**

- `--species_a` · Reference species code, usually a diploid relative.
- `--species_a_gff` · Six-column position file for species A.
- `--species_a_lens` · Chromosome names and gene counts for species A.
- `--reference_panel` · Experimental panel file in place of the three species A arguments. Available on `main` only.
- `--evidence_support` · Panel support type. Default `unknown`. Choose `bootstrap`, `ufboot`, `fasttree` or `posterior` to grade unclustered genes.
- `--synteny` · Optional files of position links for the panel. Use `--micro_synteny` for a single-reference regional plot.
- `--panel_alignments` · Optional two-column file of family IDs and aligned DNA FASTA paths, tab-separated. Adds descriptive site counts for genes with directional evidence.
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

**Multi-reference analysis · experimental**

Use this mode to ask whether two corresponding positions in a polyploid show complementary changes in ancestry.

For example, to compare cultivated peanut (`ARH`) with two wild relatives, prepare the following tab-separated `refs.tsv` without a header. Use your own rooted trees and matching position files. The bundled single-reference example contains only one reference. Paths in the panel are relative to the panel file.

```text
ARD	ARD.gff	ARD.lens
ARI	ARI.gff	ARI.lens
```

```bash
PhyloTracer HaploFinder \
  --input_GF_list gf.txt --input_imap gene2sps.imap --input_sps_tree species.nwk \
  --species_b ARH --species_b_gff ARH.gff --species_b_lens ARH.lens \
  --reference_panel refs.tsv --evidence_support ufboot --output_dir peanut_panel
```

Use unique gene IDs without colons. Supply a single numeric support label per branch. Split compound labels such as `80/95` before analysis and select the statistic that matches `--evidence_support`. The panel treats compound labels as missing. Specify cutoffs on a 0–100 scale. Use the single-reference command for microsynteny plots, chromosome display filters and FASTA partitioning.

**How the panel tests a pair.** For references A and B and target genes a and b, the expected pairs are Aa and Bb. The crossed pairs are Ab and Ba. Both target positions must select one another and the same reference copies. Each match needs at least three other families as local anchors, with a lead of two when copies compete. Both defining branches must reach the larger of the two support cutoffs. The scan follows gene order in either orientation, with gaps of at most 50 ranks on both axes. A supported normal pair interrupts a crossed run. Five distinct families are required by default.

**Read the panel output.** `haplofinder_output.tsv` has one row per target gene. Start with `Pattern` and group rows by `Event_ID`. The PDF shows raw red and blue gene pairs above a separate pattern track.

| Pattern | Interpretation |
|---|---|
| `Replacement` | Directional affinity in a region. An existing chain needs at least two agreeing families and no conflicting direction. |
| `Crossed` | Complementary affinities on two chromosomes. The arms share an event ID and each has its own coordinates. |
| `Undirected` | A qualifying chain without a consistent direction. |
| `Singleton` | A high-support quartet outside a called region. Adjacent singletons may belong to the same process. |
| `Hint` | Evidence to inspect. Exclude these rows from event counts. |

`Direction` records a gene's own vote. `Event_direction` summarizes the region. For example, `ARD_to_ARI` means ARD-like affinity at an ARI-derived position. Count independent families with `N_votes`. Inspect `Chain_ID` and `Chain_max_gap` for gaps before interpreting boundaries. A dot marks an unavailable or inapplicable value.

Only complete, position-supported quartets can qualify as singletons. The support threshold is 70 for bootstrap and 95 for the other specified types. With `unknown`, unclustered evidence remains a hint. A crossed pattern can arise from differential retention of ancient duplicates or assembly errors. Confirm gene conversion or crossing over with independent evidence.

---

## Logs and troubleshooting

**Exit codes** · Read the exit code immediately. In Bash, `echo $?` reports the status of the last command. The first example saves that value before reading any files.

- **0 · Finished.** Check the number of skipped trees. A completed run can have partial results or no qualifying tests.
- **1 · Processing failure.** Check the log for an unexpected error, an empty usable set or another execution failure. Some outputs may already exist.
- **2 · Input or option error.** Correct the named option, path or line. A failed input check creates no new run record.

**Inspect counts from the first example**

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
