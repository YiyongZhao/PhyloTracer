<div align="center">
  
# <img src="logo/PhyloTracer_logo.png" width="80" height="80" align="center"> PhyloTracer </div> 

```
###############################################################################################
                                                                                             
 ██████╗ ██╗  ██╗██╗   ██╗██╗      ██████╗ ████████╗██████╗  █████╗  ██████╗███████╗██████╗  
 ██╔══██╗██║  ██║╚██╗ ██╔╝██║     ██╔═══██╗╚══██╔══╝██╔══██╗██╔══██╗██╔════╝██╔════╝██╔══██╗ 
 ██████╔╝███████║ ╚████╔╝ ██║     ██║   ██║   ██║   ██████╔╝███████║██║     █████╗  ██████╔╝ 
 ██╔═══╝ ██╔══██║  ╚██╔╝  ██║     ██║   ██║   ██║   ██╔══██╗██╔══██║██║     ██╔══╝  ██╔══██╗ 
 ██║     ██║  ██║   ██║   ███████╗╚██████╔╝   ██║   ██║  ██║██║  ██║╚██████╗███████╗██║  ██║ 
 ╚═╝     ╚═╝  ╚═╝   ╚═╝   ╚══════╝ ╚═════╝    ╚═╝   ╚═╝  ╚═╝╚═╝  ╚═╝ ╚═════╝╚══════╝╚═╝  ╚═╝                             
                                                                                             
   PhyloTracer: A Versatile Toolkit for Comparative Genomics and Phylogenomics Analysis.
                                                                                             
    Pypi: https://pypi.org/project/PhyloTracer                                               
    Github: https://github.com/YiyongZhao/PhyloTracer                                        
    License: MIT license                                                                     
    Release Date: 2023-7                                                                     
    Contacts: Tao Li(l948777439@gmail.com); Yiyong Zhao(yz3676@cornell.edu)
                                                                         
###############################################################################################
```
![Version](https://img.shields.io/badge/Version-1.1.0-blue)
[![CI](https://github.com/YiyongZhao/PhyloTracer/actions/workflows/ci.yml/badge.svg)](https://github.com/YiyongZhao/PhyloTracer/actions/workflows/ci.yml)
[![Documentation Status](https://readthedocs.org/projects/phylotracer/badge/?version=latest)](https://phylotracer.readthedocs.io)
[![PyPI](https://img.shields.io/pypi/v/PhyloTracer.svg)](https://pypi.python.org/pypi/PhyloTracer)
![Python](https://img.shields.io/badge/Python-3.12-blue)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

---
# PhyloTracer

An integrated phylogenomics toolkit designed for comprehensive post–gene-tree analysis, addressing systematic detection, quantification, and visualization of gene duplication, loss, hybridization-compatible (HyDe) signals, and subgenome fractionation from large-scale gene tree collections.

---
## What does PhyloTracer do?

`PhyloTracer` provides a reproducible workflow that bridges gene tree inference and biological interpretation. It roots gene trees on the outgroup at the species-tree root and all other gene trees by a duplication-loss and clock score learned from the gene trees of the run (EBc), identifies gene duplication events and classifies them into retention classes (AABB/AXBB/AABX/Complex), traces per-species copy-state trajectories (2→2, 2→1, 2→0) for lineage-specific loss profiling, summarizes HyDe tests on GD-derived gene sets (descriptive; not evidence of hybrid origin on its own), and assigns genes of allopolyploids to subgenomes, with chromosomal synteny dotplots and candidate conversion-like zones (not independently validated).
All 18 modules share a consistent data model (gene-to-species mapping, Newick trees, tab-delimited annotations) and can be used independently or combined in larger phylogenomic pipelines.

---
## Table of Contents

- [What does PhyloTracer do?](#what-does-phylotracer-do)
- [Module Features](#module-features)
- [Features](#features)
- [Getting started with PhyloTracer](#getting-started-with-phylotracer)
- [Advanced installation notes](#advanced-installation-notes)
- [Example input files](#example-input-files)
- [PhyloTracer Results Files](#phylotracer-results-files)
- [Input checks, skipped trees, exit codes and run records](#input-checks-skipped-trees-exit-codes-and-run-records)
- [Limits and conventions to know before interpreting results](#limits-and-conventions-to-know-before-interpreting-results)
- [Command line options](#command-line-options)
- [Bug Reports](#bug-reports)
- [Contributing](#contributing)
- [Version History](#version-history)
- [License](#license)

---
## Module Features

PhyloTracer integrates 18 modular tools covering phylogenetic preprocessing, rooting, orthology refinement, duplication/loss detection, and HyDe-based admixture screening. Each module can run independently or be incorporated into larger evolutionary pipelines.

1. **Phylo_Rooter:** Roots a gene tree on its outgroup branch when its genes span the species-tree root split; every other tree on the branch with the best EBc score (duplication-loss reconciliation with rates learned from the run, plus a molecular-clock term).
2. **Tree_Comparator** (called `SpeciesCluster_Distance`, and before that `MulRF_Distance`, in earlier versions): Measures how much a gene tree's topology conflicts with the species tree (or another gene tree), for single-copy and multi-copy gene families. `--metric species_rf` (default) compares species sets (copies of a species count once); `--metric mulrf` compares the gene copies (RF, MulRF, or an edge-side multiset distance for two multi-copy trees) and, against the species tree, splits MulRF into a species-level term and a duplication (copy-structure) term. Values are comparable between families only for `species_rf` and only at similar copy numbers.
3. **PhyloTree_CollapseExpand:** Collapses weakly supported internal branches into polytomies based on a user-defined threshold, and can optionally resolve the polytomies again into an arbitrary binary order (`--revert`; this is not the input tree).
4. **PhyloSupport_Scaler:** Recalibrates branch support values (bootstrap or posterior probability) to standardized scales ([0–1] or [1–100]) for consistent computational compatibility.
5. **BranchLength_NumericConverter:** Writes every branch length as a plain fixed-point decimal with a user-defined number of decimal places; scientific notation is converted.
6. **OrthoFilter_LB:** Removes abnormally long branches that may cause phylogenetic artifacts (e.g., long-branch attraction). Each tip is evaluated by two ratios: one measuring deviation from the tree-wide average (RRBR), the other measuring asymmetry relative to its sister lineage (SRBR). Users can require both or either to exceed the cutoff before removal.
7. **OrthoFilter_Mono:** Removes genes that sit inside another predefined lineage (e.g., a Brassicaceae gene nested inside Fabaceae). By default each gene is judged on its own: it is removed when its sister and aunt subtrees both belong to one other lineage and the nesting split is supported, whatever the size of that lineage. Nested clades of several genes are reported and removed only on request. The earlier dominant-lineage purity rule remains available as `--method purity`.
8. **TreeTopology_Summarizer:** Summarizes frequencies of absolute and relative topologies across gene trees or predefined clades. Visualization outputs are vector PDFs: each topology panel is rendered at A4 width and merged in a single-column, top-to-bottom layout (no PNG rasterization).
9. **Tree_Visualizer:** Renders multi-layer gene trees with tip annotations, optional expression heatmaps, and GD-node overlays; also maps duplication counts onto species trees. All outputs are publication-ready vector PDFs with deterministic, label-stable coloring.
10. **GD_Detector:** Identifies gene duplication events by reconciling gene trees with the species tree. Each duplication is further classified into a retention model—AABB (both child lineages retain genes from both sides of the species tree), AXBB or AABX (child lineage A or B of the mapped species-tree node keeps only one copy; the lineage is also named in the output), or Complex—providing insight into post-duplication evolutionary fate. Supports relaxed and strict detection modes.
11. **GD_Visualizer:** Displays detected duplication nodes in a species tree context.
12. **GD_Loss_Tracker:** Traces the two GD child lineages, exports numeric paths and mode-specific loss-transition counts, and supports GD-origin filtering with `--gd_node`. States 0/1/2 describe represented child lineages rather than individual gene counts. See the [English and Chinese guide](docs/gd_loss_tracker.rst).
13. **GD_Loss_Visualizer:** Renders pie charts of copy-state distributions (2-2/2-1/2-0) at each species tree node for visual identification of lineage-specific gene loss patterns.
14. **Ortho_Retriever:** Infers phylogenetically supported single-copy putative orthologs by recursively splitting paralogous clades from gene family trees, using gene length to resolve within-species paralog conflicts, optionally refining candidate ortholog sets with synteny block support, and optionally attaching strict sister-clade outgroup genes to the written trees.
15. **Hybrid_Tracer:** Summarizes HyDe tests on genes derived from detected duplication events (descriptive screening, not a test of hybrid origin). For each duplication node, relevant sequences are extracted and tested with HyDe's phylogenetic-invariant framework to summarize admixture-compatible triplets. Supports node-focused or genome-wide analysis with batch processing.
16. **Hybrid_Visualizer:** Displays admixture proportions (γ) and HyDe support summaries on the species tree in leaf-mode or node-mode heatmaps.
17. **HaploFinder:** A unified pipeline that extracts GD-derived gene pairs from gene family trees, preserves raw gene-tree pair colors, renders chromosome-level synteny dotplots with projection-aware coloring, and reports candidate conversion-like zones (not independently validated). When `--parental_sps` and `--hyb_sps` are provided, subgenome assignment (A/B/...) is performed inline via S-node sister-clade inference. Optional `--input_fasta` triggers FASTA partitioning of the hybrid proteome into per-subgenome files for downstream analysis of polyploid genome evolution.

18. **Hybrid_Event:** Asks where the duplicated genes of a candidate polyploid come from: fits eleven origin hypotheses (allopolyploid from the two candidate parents, one parent unsampled, autopolyploid, no event specific to the candidate) to the rooted gene trees by a composite likelihood under the multispecies coalescent, and calls a class only when the 95 % confidence set of hypotheses lies in one class (otherwise `undetermined`).

*Together, these modules provide a comprehensive workflow for constructing, refining, and interpreting large-scale phylogenomic data.*

---
## Features

- **Outgroup and EBc rooting** (via `Phylo_Rooter`):  
  Roots a gene tree on its outgroup branch when its genes span the species-tree root split; every other tree (no genes of the root-level outgroup, or outgroup genes split by duplications) on the branch with the best EBc score, learned from the trees of the run; the score margin is reported.

- **Topology statistics** (via `TreeTopology_Summarizer`):  
  Computes absolute and relative topology frequencies for single-copy gene trees, with optional clade-level grouping and merged vector PDF visualization.

- **GD detection with type classification** (via `GD_Detector`):  
  Identifies gene duplication events via species-overlap reconciliation and classifies each into retention classes (AABB, AXBB, AABX, Complex) in both relaxed and strict modes.

- **Per-species copy-state tracking** (via `GD_Loss_Tracker`):  
  Traces post-duplication lineage states and 2→1 / 1→0 / 2→0 transitions, with target-species filtering and GD-origin selection through `--gd_node`.

- **GD-informed hybridization screening** (via `Hybrid_Tracer`):  
  Extracts duplication-derived gene sets, constructs node-partitioned concatenated alignments, and runs HyDe to summarize admixture-compatible triplets for downstream interpretation of hybridization or introgression. The output is a summary of HyDe output, not evidence of hybrid origin on its own: in a pre-registered simulation test it made calls in 17/50 replicates without allopolyploid origin and 17/20 with a true allopolyploid origin (Benjamini-Hochberg filter; 22/50 with the earlier per-run Bonferroni filter) (see [Hybrid_Tracer](#hybrid_tracer)).

- **Haplotype analysis & subgenome assignment** (via `HaploFinder`):  
  Extracts GD-derived gene pairs, preserves raw pair colors, projects them onto chromosomal synteny dotplots, and scans for candidate conversion-like zones (not independently validated). Inline subgenome assignment uses S-node sister-clade logic; optional FASTA partitioning outputs per-subgenome proteomes.

---
## Getting started with PhyloTracer

### Option A (recommended): clone + conda + editable install

```bash
git clone https://github.com/YiyongZhao/PhyloTracer.git
cd PhyloTracer
conda env create -f environment.yml
conda activate PhyloTracer
python -m pip install -e .
```

Why this is recommended:
- `conda env create` installs dependencies.
- `python -m pip install -e .` installs the current source in editable mode and registers the `PhyloTracer` command.

Verify installation:
```bash
PhyloTracer -h
```

If `PhyloTracer` is not found in `PATH`, run via module entry:
```bash
PYTHONPATH=$(pwd) python -m phylotracer.Phylo_Tracer -h
```

### Option B: install released package from PyPI

```bash
python -m pip install PhyloTracer
PhyloTracer -h
```

### Quick start from GitHub ZIP (download + extract)

```bash
# 1) Download and unzip PhyloTracer-main.zip from GitHub
cd PhyloTracer-main

# 2) Create environment and install editable source
conda env create -f environment.yml
conda activate PhyloTracer
python -m pip install -e .

# 3) Run help
PhyloTracer -h

# 4) Example run
PhyloTracer GD_Detector \
  --input_GF_list example_data/10_GD_Detector/GF_ID2path.imap \
  --input_imap example_data/10_GD_Detector/gene2sps.imap \
  --input_sps_tree example_data/10_GD_Detector/sptree.nwk \
  --gd_support 50 \
  --subclade_support 50 \
  --dup_species_proportion 0 \
  --dup_species_num 2 \
  --deepvar 1
```

Optional (Linux headless visualization compatibility):
```bash
export QT_QPA_PLATFORM=offscreen
```
---
## Installation

> **PhyloTracer supports Python 3.12 only.** Its dependency `ete3` uses the `cgi` module, which was removed in Python 3.13, and the dependency `phyde>=1.0.2` needs Python 3.9 or later; the test suite and the examples are run on Python 3.12. The conda commands below create a Python 3.12 environment; with another Python version, `pip install` stops with a message.
> ```bash
> conda create -n phylotracer python=3.12 -y
> conda activate phylotracer
> conda install -c conda-forge pyqt=5 -y
> pip install PhyloTracer
> export QT_QPA_PLATFORM=offscreen  # Required for headless/server environments
> ```
> Without conda, `pip install "PhyloTracer[viz]"` installs PyQt5 from PyPI. PyQt5 is needed only by the commands that draw trees (Tree_Visualizer, GD_Visualizer, GD_Loss_Visualizer, Hybrid_Visualizer, and OrthoFilter_LB / OrthoFilter_Mono with `--visual`); without it these commands stop at once with this advice, and all other commands work.

### Required dependencies:

* Python 3.12 (the only supported version: Python 3.13+ cannot import ete3; the test suite and examples are run on 3.12)
* Core modules used by PhyloTracer:
  * ete3
  * numpy
  * pandas
  * scipy
  * matplotlib
  * seaborn
  * tqdm
  * biopython
  * pypdf>=3.0.0
  * pillow
  * pyqt5 (optional: `pip install "PhyloTracer[viz]"`; only for the commands that draw trees)
  * phyde>=1.0.2 (HyDe Python interface)
    
Note: PhyloTracer uses basic analysis and visualization functions from [ete3](https://etetoolkit.org/) and evaluates admixture-compatible triplets with [HyDe](https://github.com/pblischak/HyDe).

---
## Example input files
The following input file should have two columns and be separated by a tab key.
```
Provide a two-column file in TSV format: each line contains <gene_family_IDs><TAB><file_paths>
------------GF_ID2path.imap-------------------------------------------------------------------------------------------------------
OG_104001  example_data/Phylo_Rooter/OG_104001.treefile   
OG_104002  example_data/Phylo_Rooter/OG_104002.treefile    
OG_104003  example_data/Phylo_Rooter/OG_104003.treefile

Provide a two-column file in TSV format: each line contains <gene_id><TAB><sequence_length>
------------gene2length.imap------------------------------------------------------------------------------------------------------
AMTR_s00796p00010580  201
ATCG00500.1           1467
Glyma.07G273800.2     3417

Provide a two-column file in TSV format: each line contains <gene_id><TAB><species>
------------gene2sps.imap---------------------------------------------------------------------------------------------------------
AMTR_s00796p00010580  Amborella_trichopoda
ATCG00500.1           Arabidopsis_thaliana
Glyma.07G273800.2     Glycine_max

Provide a two-column file in TSV format: each line contains <gene_id><TAB><plant_family>
------------Family.imap------------------------------------------------------------------------------------------------------
AMTR_s00796p00010580  Amborellaceae
ATCG00500.1           Brassicaceae
Glyma.07G273800.2     Fabaceae

Provide a two-column file in TSV format: each line contains <gene_id><TAB><plant_order>
------------Order.imap-------------------------------------------------------------------------------------------------------
AMTR_s00796p00010580  Amborellales
ATCG00500.1           Brassicales
Glyma.07G273800.2     Fabales

Provide a two-column file in TSV format: each line contains <gene_id><TAB><higher-level_taxa>
------------gene2taxa.imap--------------------------------------------------------------------------------------------------------
AMTR_s00796p00010580  Angiosperm
ATCG00500.1           Malvids
Glyma.07G273800.2     Fabids

Provide a two-column file in TSV format: each line contains <gene_id><TAB><functional_clade>
------------Clade.imap-------------------------------------------------------------------------------------------------------
AMTR_s00796p00010580  Nitrogen-fixing
ATCG00500.1           Nitrogen-fixing
Glyma.07G273800.2     non-Nitrogen-fixing

Provide an expression matrix file (CSV/XLS/XLSX) with gene IDs as row index.
------------expression.csv---------------------------------------------------------------------------------------------------------
gene_id,SampleA,SampleB
AMTR_s00796p00010580,5.0,3.2
ATCG00500.1,12.0,9.4
Glyma.07G273800.2,0.0,0.8

#Note: You can add any number of imap files. They will sequentially provide annotations to the right of the gene tips according to the order of input.
```
---
## PhyloTracer Results Files

Most modules generate task-specific outputs in either the current working directory or module-specific subdirectories. Common outputs include:

- Rooted tree outputs: `rooted_trees/`
- Species-cluster distance outputs: `species_cluster_distance.tsv`
- Long-branch filter outputs: `orthofilter_lb/pruned_tree/`, `orthofilter_lb/delete_gene/`
- Monophyly filter outputs: `orthofilter_mono/pruned_tree/`, `orthofilter_mono/delete_gene/`
- GD detection tables: `gd_result_*.txt`, `gd_type_*.tsv`
- GD-loss table: `gd_loss.csv`
- Hybridization outputs: `hyde_out.txt`, `hyde_filtered_out.txt`
- Ortholog retrieval outputs: `ortho_retriever_summary.txt`, `ortholog_trees.tsv`
- Topology summaries: `absolute_*.txt`, `relative_*.txt`, merged PDF summaries
- HaploFinder: `haplofinder_output.tsv` (17-column unified table), `haplofinder_pairs_dotplot.pdf`, `haplofinder_pairs_dotplot.png`
- HaploFinder (with `--input_fasta`): additionally `split_assignment.tsv`, `split_subgenome_A.fasta`, `split_subgenome_B.fasta`, `split_summary.txt` (written directly to `--output_dir`)

---
## Input checks, skipped trees, exit codes and run records

**Output options.** A command that writes one file takes `--output FILE` (GD_Visualizer, GD_Loss_Visualizer); its `skipped_trees.tsv` is written next to that file as `<FILE>.skipped_trees.tsv`. Every other command writes several files and takes `--output_dir DIR` (default: a command-specific folder in the current directory).

**Version.** `PhyloTracer --version` prints one line, for example `PhyloTracer 1.1.0`.

**Checks before a run starts.** Every command first checks its inputs. A problem in a file that all gene trees share stops the run before anything is written, with one message that names the option, the file and the line:

- an input file is missing or empty;
- a line of the gene-tree list or of the gene-to-species map does not have two columns;
- a family ID is listed twice in the gene-tree list (both lines are named);
- a gene is mapped to two different species;
- a gene of a listed gene tree is not in the gene-to-species map (every command that reads a gene-tree list and a map, `Ortho_Retriever` included). All trees are checked first; the message names the number of affected trees, the first 10 trees and genes, and a file in the temporary directory that lists every tree and gene. PhyloTracer never guesses a species from a gene name. With `--skip_trees_with_unmapped_genes` these trees are skipped instead, listed in `skipped_trees.tsv`, and a warning at the start and at the end of the run gives their number;
- the species tree cannot be read, names a species twice, or shares no species with the map;
- the species tree is not strictly bifurcating (a polytomy, a root with three children, a node with one child) and the command reconciles gene trees with it: `Phylo_Rooter`, `OrthoFilter_Mono`, `GD_Detector`, `GD_Loss_Tracker`, `Hybrid_Tracer`, `HaploFinder`, and `Tree_Visualizer --visual_gd`. Resolve or root the species tree first. `Tree_Comparator` and the other visualizers accept polytomies;
- a species is named `S` followed by a number (`S1`, `S12`) and the command is one of those listed above (`Tree_Visualizer` with or without `--visual_gd`): these commands name the internal nodes of the species tree `S0`, `S1`, ... and would confuse the two. Rename such species;
- an option value cannot be used (for example `--mode 2` without `--input_sps_tree`, a `--gd_node` species that is not in the species tree).

**Skipped trees.** A problem of a single gene tree does not stop the run. The tree is skipped, the other trees are processed, and the tree is listed in `skipped_trees.tsv` in the output directory (columns `tree_id`, `tree_path`, `stage`, `category`, `reason`). The file is written by every run that takes a gene-tree list and holds only the header when nothing was skipped. The run ends with one summary line, for example `Skipped trees: 2 of 40 listed gene trees were skipped (tree_file_missing: 1, unrooted_gene_tree: 1); reasons are in ...` (or `Skipped trees: 0 of 40 listed gene trees.`), and `run_info.json` holds the same counts (`n_trees_skipped_by_category`). A tree is skipped when its file is missing, empty or not Newick, when a gene appears twice, when one of its species is not in the species tree (commands that reconcile with the species tree), when the command cannot use it (for example an unrooted tree in `GD_Detector`), when an error occurs while it is processed, and, only with `--skip_trees_with_unmapped_genes`, when a gene is not in the gene-to-species map. One exception keeps earlier behaviour: `HaploFinder` warns about species that are not in the species tree and keeps the trees. Lines starting with `#` in the gene-tree list are ignored.

The categories `tree_file_missing`, `tree_file_empty`, `not_newick`, `unnamed_leaf`, `duplicate_gene`, `unmapped_gene`, `species_not_in_species_tree`, `unrooted_gene_tree`, `polytomy_in_gene_tree`, `no_branch_lengths` (OrthoFilter_LB, a tree without branch lengths), `not_single_copy` (TreeTopology_Summarizer, more than one gene of a species) and `single_species` (TreeTopology_Summarizer, a tree with one species) are expected problems of the input. The category `unexpected_error` is a tree whose processing raised an error that PhyloTracer does not expect, most likely a bug or an input case it does not handle. Such a tree is skipped and the other trees are processed and written as before, but the exit code is then 1 and the last error message names the trees. Give `--skip_trees_with_errors` to accept these skips (exit code 0). The option exists for the commands that isolate the work of each tree: `PhyloTree_CollapseExpand`, `PhyloSupport_Scaler`, `BranchLength_NumericConverter`, `Phylo_Rooter`, `Tree_Comparator`, `OrthoFilter_LB`, `OrthoFilter_Mono`, `GD_Detector` and `GD_Loss_Tracker`; in the other commands an error stops the run. A non-zero exit code is the default because a pipeline should not treat a programming error as a normal skip, and it costs nothing: the outputs of the other trees are the same with or without the option.

**Exit codes.**

| Code | Meaning |
|---|---|
| 0 | The run finished. Trees may have been skipped: check the last log lines and `skipped_trees.tsv`. |
| 1 | The run failed, none of the listed gene trees could be processed, or a tree failed with an unexpected error (category `unexpected_error`; the other outputs are written) and `--skip_trees_with_errors` was not given. |
| 2 | An input or an option was refused. Nothing was written. |

**Run record.** Every run that passes the input checks writes `run_info.json` into its output directory (`<output file>.run_info.json` for the commands that write one file given by `--output`): PhyloTracer version, git commit of the source tree if it is a git checkout, the full command line, working and output directory, start and end time, status and exit code, number of listed and skipped trees (also per category), Python version, platform, versions of the installed dependencies, and the SHA-256 of every input file, including every file named in a gene-tree or alignment list. Keep this file with the results. A second run into the same output directory replaces it.

**Several processes.** `Phylo_Rooter`, `GD_Detector` and `Tree_Comparator` accept `--threads N`. Each gene tree (Tree_Comparator: each row of tree pairs) is processed independently and the results are collected in the order of the gene-tree list, so all output files are byte-identical for any `N`. The other commands run in one process.

**Row order.** Text outputs do not depend on `PYTHONHASHSEED`: the same input gives the same bytes.

---
## Limits and conventions to know before interpreting results

**What GD detection cannot see.** `GD_Detector` (and the commands that use the same rule: `Phylo_Rooter`, `GD_Loss_Tracker`, `Hybrid_Tracer`, `Tree_Visualizer --visual_gd`) calls a gene-tree node a duplication when its two child clades share species. This is a species-overlap rule, not a full duplication-loss reconciliation. It has blind spots that produce false negatives:

- *Complementary loss.* If, after a duplication, every species kept only one of the two copies (some kept copy 1, the others copy 2), the two child clades share no species and the duplication is never detected. Such a node looks like a speciation node. Old duplications followed by extensive reciprocal loss are therefore under-counted.
- *Few species with both copies.* A node is kept only if at least `--dup_species_num` species (default 2) occur in both child clades. With the default, a duplication for which a single species kept both copies, including every species-specific duplication, is not reported. A species-specific duplication (a node mapped to a species-tree leaf) is never reported by `GD_Detector`, `GD_Loss_Tracker` or `Hybrid_Tracer`, also with `--dup_species_num 1`: GD types and loss paths are defined on the descendant lineages of an internal species-tree node. `--dup_species_proportion` (default 0) adds a minimum fraction.
- *Ladder-like loss (`--deepvar`).* The species that kept both copies are mapped to their last common ancestor in the species tree. The node is kept only if this ancestor lies at most `--deepvar` levels (default 1) below the species-tree node to which the whole gene-tree clade maps. If one copy was lost in successive early-branching lineages, so that both copies survive only in a clade nested two or more levels deeper, the duplication is dropped with the default. Raising `--deepvar` keeps such nodes and also admits more nodes that are caused by tree error.
- *Support filters.* Nodes below `--gd_support` (and child clades below `--subclade_support`) are not reported.

Counts of duplications per species-tree node are therefore lower bounds under these rules, and they depend on the three thresholds. Report the thresholds with the counts.

**AXBB and AABX depend on how the species tree is written.** For a duplication mapped to a species-tree node, A is the child lineage written first in the species-tree Newick and B the second (the Tree2GD convention). `AXBB` means that lineage A kept one copy, `AABX` that lineage B kept one copy. Writing the same species tree with the two children of a node swapped exchanges the two labels at that node. The two types are therefore not two biological categories that can be compared across nodes or across studies; their sum (one lineage kept one copy) is independent of the writing order. The column `single_copy_lineage` of `gd_result_<mode>.txt` names the lineage that kept one copy: a species name, or the node label (`S<number>`) of that lineage in `numed_sptree.nwk` of the same run. The lineage it denotes does not depend on the writing order; its `S<number>` label does, because the nodes are numbered in the order in which the species tree is written. Use this column when the direction matters, and translate the label into its species set with `numed_sptree.nwk` before comparing runs that used differently written species trees.

**Relative topology groups are an assignment, not topology frequencies.** `TreeTopology_Summarizer` forms the groups of `relative_topology.txt` greedily. Trees are taken in a fixed order: more species first, then the topology string, then the tree ID. The first unassigned tree is the seed of a group; every unassigned tree that has the same rooted topology as the seed on the species they share (Robinson-Foulds distance 0) joins the group, and the seed is the representative shown. The groups therefore do not depend on the order of the gene-tree list (in earlier versions they did, and a group's representative could disagree with most of its members). On trees that all contain the same species the groups are the absolute topologies of `absolute_topology.txt`. When trees cover different species, a partial tree that agrees with several seeds joins the first of them in this order, so group sizes are a deterministic but arbitrary assignment of partial trees; do not report them as support for a topology. Topologies are compared as rooted trees: a single-copy tree whose root has more than two children is skipped and listed in `skipped_trees.tsv`. Only single-copy trees are summarized: a tree with more than one gene of a species (`not_single_copy`) or with one species only (`single_species`) is skipped and listed there as well, so the counts cover the listed trees minus those in `skipped_trees.tsv`.

**`Tree_Comparator --metric species_rf`** is a rooted species-cluster distance, not the MulRF distance; `--metric mulrf` gives MulRF (see `Tree_Comparator` below).

**Phylo_Rooter roots on the outgroup branch.** The six-criterion score of earlier versions departed from an available outgroup root in 3,635 of 8,829 plant gene families (41 %), always at a higher duplication + loss cost, and in simulation it lost 12-14 % of identifiable roots when the outgroup species was absent from a family (outgroup rooting: 0.999-1.000); see "Rooting principle". In this version a tree without a clean outgroup branch at the species-tree root split is rooted by the EBc score (see "Rooting principle"); the outgroup rule of OrthoFinder (S_IO/S_AD, Emms & Kelly 2019) of 1.1.0 is used only in runs with too few trees to learn from. The score (`--root_mode composite`/`score`, `--weights`) was removed in 1.1.0: on held-out simulations it was less accurate than outgroup rooting in every tested class of trees, also with weights re-fitted on separate training trees.

**HaploFinder assigns subgenomes from gene trees; with a chromosome-level assembly, chromosome position is more accurate.** In peanut (*Arachis hypogaea* Tifrunner), scored against 12.1 million A/B diagnostic SNPs (Bertioli et al. 2019, *Nat. Genet.*), HaploFinder assigned 56 % of annotated genes, and 92.7 % of these correctly; assigning every gene by the subgenome of its chromosome gave 97.5 %, and on the genes HaploFinder assigned, 98.7 %. A rule that takes the diploid progenitor with the higher BLASTN identity gave 91.6 % on the same genes. HaploFinder is intended for polyploids without a chromosome-level assembly or with uncertain subgenome labels; agreement with chromosome labels is not a measure of its accuracy.

**Placement of duplications on the species tree is affected by incomplete lineage sorting and gene-tree error.** `GD_Detector` maps each duplication to the last common ancestor of the species below it. In simulations with one known whole-genome duplication (msprime locus trees at four levels of incomplete lineage sorting, about 350 families with a detectable duplication per level; 5_revision/24_untested_modules_smoke), every duplication in a family whose gene tree shows it cleanly was mapped to the expected node (558/558), but over all detectable families only 46-82 % of the reported duplications were mapped to the branch of the true event (48-82 % on IQ-TREE trees), fewer with more incomplete lineage sorting. The others were mapped above it (up to 12 %) or below it (18-41 %, for example when one copy was lost in every species on one side of the first split below the event). Counts per species-tree branch are therefore not counts of events on that branch.

**The filters remove tips by fixed rules; inspect what was removed before downstream use.** `OrthoFilter_LB` (branch-length ratios) was tested by injection into simulated families (IQ-TREE trees, default cutoffs; 5_revision/24_untested_modules_smoke): it removed none of 8,299 clean tips and every grafted contaminant whose branch was at least 4 times the mean root-to-tip distance (507/507), but only 29 % of terminal branches stretched 10-fold (82 % at 20-fold); every removal came from SRBR (RRBR cutoffs 3, 5 and 8 gave identical results), and `--lb_mode and` removed almost nothing (recall at most 0.2 %). On 200 real gene trees the defaults removed 1.6 % of the tips. `OrthoFilter_Mono` (`--method nested`) removes a single misplaced gene whose sister and aunt subtrees belong to one other lineage; clusters of misplaced genes are reported but removed only with `--remove_clusters`. `Ortho_Retriever` was compared family by family with OrthoSNAP (`-o 4`) on simulated families: precision 0.978 vs 0.968, recall 0.675 vs 0.333 (5_revision/15_module_truth_smoke). Its synteny filter keeps or drops a whole candidate group by the fraction of the group's gene pairs found in synteny blocks; it cannot remove a single non-syntenic gene, and at the default threshold 0.2 it barely changed precision in simulation (gene-pair precision 0.9585 without the filter, 0.9588 with it; 369 of 399 groups holding a planted non-syntenic gene passed; 5_revision/24_untested_modules_smoke).

**The format tools rewrite support labels.** `PhyloSupport_Scaler`, `BranchLength_NumericConverter` and `PhyloTree_CollapseExpand` write support values with 6 significant digits (ete3's support format; 0.123456789 is written as 0.123457) and keep only the first value of a multi-value label such as the IQ-TREE `SH-aLRT/UFBoot` label `80/95` (a warning says so). Keep the input trees if all digits or the other values are needed. Trees without support values are written without supports (5_revision/24_untested_modules_smoke).

---
## Command line options

This section follows an OrthoFinder-like CLI reference style with compact layout and explicit parameter meanings.

### Rooting principle (for `Phylo_Rooter`)

`Phylo_Rooter` roots a gene tree on its outgroup branch when the outgroup is the species-tree root split (or `--outgroup`), and every other tree by the EBc score learned from the trees of the run (5_revision/45). The six-criterion composite score of earlier versions (`--root_mode composite`/`score`, `--weights`) was removed in 1.1.0 (see 3).

**1. The outgroup of a gene tree (outgroup layers)**

Going down the species tree, each split spanned by the family's species gives its smaller side as one outgroup layer, outermost first (for the species tree `(((A,B),O2),O1)`: L1 = O1, L2 = O2, L3 = A; a family without O1 starts with L1 = O2). L1 is the outgroup. L2 is used as a consistency check: `outgroup_conflict` = 1 marks a tree whose L2 genes do not split off from the rest of the non-L1 genes (an L2 gene nested among ingroup genes, or one copy of a duplication without an L2 gene). `--outgroup FILE` (one species per line) replaces L1 by the listed species in every family that contains any of them; a family without them is rooted on its own L1 (`outgroup_source` = `manual_absent`).

**2. Flow**

1. A tree with at most three genes is rooted on its outgroup genes when one branch separates them (`outgroup`). A tree of one species, or with at most three genes and no such branch, is not scored: a rooted input keeps its root (`kept_input_root`), an unrooted one is midpoint-rooted (`midpoint_skipped`).
2. If the tree has genes of the outgroup at the species-tree root split (L1 is the smaller side of the root split; or the `--outgroup` species) and one branch separates exactly these genes from all other genes, the tree is rooted on it, as in plain outgroup rooting (`outgroup`).
3. Every other tree (no gene of the root-level outgroup, so that L1 is a deeper split; or outgroup genes in several clades) is rooted on the branch with the highest EBc score (`ebc`):

   score = w_rec x log P(LCA reconciliation rooted on the branch) + w_clock x clock

   The reconciliation probability multiplies, over the branches of the species tree, the probabilities of the duplications, of the losses of single gene lineages and, for two or more lineages entering a branch, of none / some / all of them being lost (fractionation after a duplication). These rates are learned per species-tree branch from the "confident" trees of the run (genes on both sides of the species-tree root split and one branch separating them exactly, reconciled at that branch), shrunk towards the rates pooled over all branches (5 pseudo-observations). `clock` is -(n/2) log of the smallest variance of the root-to-tip distances with the root on that branch (the MinVar criterion). The weights w_rec, w_clock >= 0 are learned from the same trees: the genes of the smaller root side are removed from each confident tree and the weights that best recover the branch where they were attached are chosen (conditional logit; the rates for this step come from the other half of the confident trees). A tree with a root-level outgroup branch is therefore rooted as before; what changes is the root of trees without one, which 1.1.0 rooted on the outgroup branch of a deeper layer, by the outgroup rule or by the fewest duplications x 2 + losses.
4. A run with fewer than 20 confident trees, or with a species tree whose root has more than two children, cannot learn the score; its trees are rooted by the rules of 1.1.0 (a warning says so): the outgroup branch of L1 when one branch separates exactly the L1 genes (`outgroup`), otherwise as follows.

   - Otherwise the outgroup genes fall into several clades (outgroup paralogs from a duplication before the outgroup split, or gene-tree error), and the tree is rooted by the outgroup rule of OrthoFinder (`outgroup_rule`), re-implemented from its description (Emms & Kelly 2019, *Genome Biol.* 20:238; OrthoFinder 2.3.8 behaviour, no OrthoFinder code). Genes are labelled outgroup or ingroup. At a node whose three sides are pure outgroup, pure ingroup and mixed, the branch to the mixed side is a candidate root; at a node with two or more mixed sides, the branch to each mixed side is a candidate. Each candidate is scored with max(S_AD, S_IO), which measure how well the branch fits a duplication older than the outgroup split (S_AD) or the outgroup/ingroup split itself (S_IO). Ties go to the lower duplication + loss cost (2D+L of the LCA reconciliation), then to the sorted gene names, and the tree is flagged `ambiguous` = 1. An ingroup gene nested inside the outgroup clade is therefore read as part of an old duplication with losses, not as a misplaced gene (an ingroup gene just outside the outgroup clade leaves a clean outgroup branch, step 2). Branch lengths are not used.
   - Only a tree in which the rule finds no candidate (in practice a tree whose outgroup genes sit at polytomies: the rule scores only nodes with three sides) is rooted on the branch with the fewest duplications x 2 + losses (2D+L of the LCA reconciliation with the species tree; `duplication_loss`); ties go to the sorted gene names and set `ambiguous` = 1. Branch lengths are not used.

Remaining ties between candidate roots (in all steps) go to the sorted input gene names of the side without the smallest gene name, and the children of every node of the written tree are ordered by their smallest gene name, so the output does not depend on the order of the lines of `--input_imap` or on the child order in the input Newick files. Nodes with a single child are removed when a tree is read.

**3. The removed six-criterion composite score**

Versions before 1.1.0 chose every root by a weighted score of six criteria (outgroup depth, branch-length variance, duplication count, species overlap, duplication consistency, species-cluster distance) over outgroup, duplication-node, TipDev and MinVar candidates. In the 30-species plant data set of the PhyloTracer paper it chose another root than the clean outgroup branch in 3,635 of 8,829 trees, always at a higher duplication + loss cost. A pre-registered held-out test (5_revision/41: SimPhy and an independent duplication-loss simulator, two species trees, low/high duplication and incomplete lineage sorting, new seeds; 1,600 families, each with and without branch lengths and with and without its outgroup genes; true gene trees) gave these fractions of correctly rooted trees:

| | with outgroup genes, branch lengths | no branch lengths | outgroup genes removed | removed, no lengths |
|---|---|---|---|---|
| outgroup rooting (1.1.0) | 0.773 | 0.773 | 0.742 | 0.742 |
| composite score, default weights | 0.572 | 0.654 | 0.585 | 0.667 |
| composite score, weights re-fitted on separate training trees | 0.688 | 0.706 | 0.703 | 0.710 |
| as fallback (outgroup not used): composite score | 0.436 | 0.195 | 0.506 | 0.429 |
| as fallback: fewest duplications x 2 + losses (1.1.0) | 0.759 | 0.759 | 0.734 | 0.734 |

The composite score was not better than outgroup rooting in any pre-registered class of trees (simulation condition, outgroup type, root next to a duplication or not, true-root class), with the default or re-fitted weights; even weights chosen on the test trees themselves reached only 0.70 overall (outgroup rooting 0.76). Where the true root is not at the outgroup split although the outgroup genes form a clade (incomplete lineage sorting, or an old duplication followed by loss of an outgroup copy), every outgroup-based rule is wrong; the composite score found 4-19 % of these roots (re-fitted weights: 3-7 %), but such trees cannot be recognised from the input.

**4. Accuracy on simulated gene trees**

SimPhy 1.0.2 gene trees with known roots (2026-12-12; species tree of 8 ingroup species and two outgroup lineages; low/high duplication-loss rate x low/high incomplete lineage sorting, 2 replicates, 1,600 families; true gene trees, unrooted, with branch lengths). Fraction of trees rooted on the true root (95 % Wilson interval):

| Mode | true root at the outgroup split (n = 1,021) | outgroup duplication older than the outgroup split (n = 198) | one root side with outgroup and ingroup genes (n = 381) | all (n = 1,600) |
|------|------|------|------|------|
| `composite` (earlier default, removed in 1.1.0) | 0.733 [0.70, 0.76] | 0.374 [0.31, 0.44] | 0.129 [0.10, 0.17] | 0.544 [0.52, 0.57] |
| `outgroup_first`, outgroup candidates scored (1.1.0 development) | 1.000 | 0.374 [0.31, 0.44] | 0.026 [0.01, 0.05] | 0.691 [0.67, 0.71] |
| `outgroup_first`, outgroup rule (1.1.0) | 1.000 | 0.742 [0.68, 0.80] | 0.000 [0.00, 0.01] | 0.730 [0.71, 0.75] |
| OrthoFinder 2.3.8 | 1.000 | 0.722 [0.66, 0.78] | 0.000 [0.00, 0.01] | 0.728 [0.71, 0.75] |

Without branch lengths `outgroup_first` gives the same roots; with the oldest outgroup lineage removed from every family (1,236 families) it recovers 0.693 (`composite` 0.557). In the third class (incomplete lineage sorting, or a duplication followed by loss, puts outgroup and ingroup genes on one side of the true root) no outgroup-based rule finds the root; 299 of these 381 trees even have a clean outgroup branch. A wrong root still implied the same duplications as the true tree in most trees of the second class (0.985 of the class equivalent downstream) but not of the third (0.304). Of the 280 trees rooted by the outgroup rule, 0.47 had a wrong root (0.26 of those with an old outgroup duplication): 0.61 of the 72 tied trees (`ambiguous` = 1), 0.71 of the 72 untied trees with a second candidate and 0.28 of the 136 trees with a single candidate. No `score_gap` threshold gave at most 2 % wrong roots. `root_method` = `outgroup_rule` is therefore the main warning sign; `ambiguous` = 1 only says that the choice among tied candidates was arbitrary.

**5. Accuracy of this version (EBc) on simulated gene trees with whole-genome duplications**

Pre-registered confirmatory test (5_revision/45, `README_confirmatory.md`; new seeds; IQ-TREE trees from simulated alignments; 8,499 families in runs of about 200 families each): the simulator of folder 45 (two species trees; WGD shared with the sister lineage or specific to one clade, 10-50 % of the copies retained; cells with small-scale duplications only), the msprime WGD simulator of folder 35, and SimPhy with small-scale duplications only. Fraction of families rooted on the true root:

| Families | n | this version | 1.1.0 | MinVar (not used) |
|---|---|---|---|---|
| all | 8,499 | 0.894 | 0.803 | |
| WGD visible, no outgroup genes (folder-45 simulator) | 451 | 0.769 | 0.450 | 0.667 |
| of these: WGD shared with the sister lineage, which kept one copy | 159 | 0.767 | 0.094 | 0.761 |
| WGD visible, no outgroup genes (msprime simulator) | 590 | 0.920 | 0.363 | 0.917 |
| WGD visible, with outgroup genes (folder-45 / msprime simulator) | 451 / 702 | 0.876 / 0.937 | 0.865 / 0.937 | 0.778 / 0.973 |
| small-scale duplications only (folder-45 simulator / SimPhy) | 748 / 1,193 | 0.880 / 0.891 | 0.802 / 0.873 | 0.834 / 0.710 |

The WGD was placed on the true species-tree node (GD detection on the rooted tree) in 0.636 vs 0.503 (1.1.0) of the WGD-visible families without outgroup genes of the folder-45 simulator (sister kept one copy: 0.843 vs 0.088) and in 0.624 vs 0.210 for the msprime simulator. No pre-registered population was rooted worse than by 1.1.0 (smallest difference +0.000). Trees rooted on a root-level outgroup branch keep the root of 1.1.0. Of the trees rooted by EBc, those with `score_gap` < 0.5 (11 %) were correct in 0.48, 0.5-2 in 0.75, 2-5 in 0.95 and >= 5 in 1.00; in SimPhy trees with `score_gap` < 0.5 (n = 74) 1.1.0 was right more often (0.50 vs 0.30). A small `score_gap` is the warning sign. Runs of about 200 families were tested; with fewer trees to learn from the score is less reliable, and below 20 confident trees it is not used. Wall time was 1.1-1.3 times that of 1.1.0.

**6. Outputs**

`root_basis.tsv` records for every tree whether its root came from the outgroup branch (`outgroup`), the EBc score (`ebc`), the outgroup rule (`outgroup_rule`), the fewest duplications x 2 + losses (`duplication_loss`), was not chosen by a rule (`unscored`: one species or at most three genes, written midpoint-rooted) or the tree was skipped (`skipped`), and the columns `outgroup_layer` (species-tree depth of the outgroup split, 1 = root split; `manual` for `--outgroup`), `outgroup_source` (`dynamic`, `manual`, `manual_absent`) and `outgroup_conflict` (0, 1, or NA without a second layer).

`stat_matrix.csv` has exactly one row per input tree, sorted by tree ID: `Tree`, `root_method` (`outgroup`, `ebc`, `outgroup_rule`, `duplication_loss`, `kept_input_root` / `midpoint_skipped` = one species or at most three genes without an outgroup branch, input root kept / midpoint-rooted, `not_rooted` = skipped, see `skipped_trees.tsv`), `outgroup_type` (`single_copy`, `monophyletic_multi`, `non_monophyletic`, `absent`), `outgroup_species` (`;`-separated), `outgroup_layer`, `outgroup_conflict`, `score_gap` (`ebc`: best minus second-best EBc score, a log-likelihood difference; in simulations EBc roots with a gap below 0.5 were correct in 0.48 of trees, with a gap of 2 or more in 0.95-1.00; outgroup rule: best minus second-best S_IO/S_AD score; `duplication_loss`: second-lowest minus lowest 2D+L; 0 for a tie, NA with one candidate or for a clean outgroup branch) and `ambiguous` (1 when the best candidate is tied: the root was then chosen by 2D+L and gene names, or by gene names). The six criterion columns and `score` of earlier versions are gone. Missing values are `NA`.

### Phylo_Rooter
```
Description:
    Roots a gene tree on its outgroup branch when its genes span the species-tree root split, and every other tree on the branch with the best EBc score (duplication-loss reconciliation and clock, learned from the trees of the run). Runs with fewer than 20 trees to learn from use the outgroup rules of 1.1.0.
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --input_sps_tree        Species tree file in Newick format
Optional parameters:
    --outgroup              Outgroup species, one name per line (names as in --input_imap or the species tree). Families containing any of them are rooted on these species instead of their first outgroup layer; a family with none of them uses its own layer (outgroup_source = manual_absent)
    --threads               Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value.
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer Phylo_Rooter --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk
```
Branch lengths: the outgroup branch and the 1.1.0 rules do not use them; the EBc score does (clock term). A tree without branch lengths is read with length 1 on every branch, so give all trees of a run with or all without lengths. Polytomies: roots are existing branches, but a polytomy left in the rooted tree is resolved arbitrarily in the written tree; the inserted splits carry support 0 and length 0 (a warning gives the number of such trees). In a run that uses the 1.1.0 rules, a tree whose outgroup genes sit at polytomies may get no outgroup-rule candidate and is then rooted by duplication + loss (`duplication_loss`), which is often wrong for such trees (held-out simulation with short branches collapsed: 7 of 59 such trees correct; the removed composite score: 9 of 59).
### Tree_Comparator
```
Description:
    Topological distance between gene trees (mode 1: every pair of the list) or between every gene tree
    and the species tree (mode 2). The algorithm is chosen with --metric:
      species_rf (default)  rooted species-cluster distance. Every internal node except the root gives the
                            set of species below it (all copies of a species count once; only the species
                            present in both trees are kept). Sets with more than one and fewer than all shared
                            species are the "species clusters"; the distance is the number of clusters found
                            in only one of the two trees. It is NOT the MulRF distance.
      mulrf                 every gene copy is a leaf. RF for two single-copy trees; MulRF (Chaudhary,
                            Burleigh & Fernandez-Baca 2013) for a multi-copy tree against a single-copy tree
                            (mode 2: always against the species tree); for two multi-copy trees the edge-side
                            multiset distance. Unrooted unless --rooted.
    Note: these are topology distances, not sequence or genetic distances.
    Earlier versions called this command SpeciesCluster_Distance (and before that MulRF_Distance);
    both names are removed. --metric species_rf gives the same numbers.
    Supported modes:
      Mode 1 — Gene Tree vs Gene Tree: all pairs of one GF list (self-comparisons excluded)
      Mode 2 — Gene Tree vs Species Tree
    Practical uses:
      1) Quantify gene-tree/species-tree conflict (higher distance = stronger discordance or more
         complex history; with mulrf also more duplications, see copy_structure_term); values are
         comparable between families only for species_rf and only at similar copy numbers
      2) Compare topologies of gene families for clustering/filtering
      3) species_rf is used internally by Phylo_Rooter (metric RF) to prefer roots with lower conflict
Required parameters:
    --mode                  Comparison mode: 1=Gene Tree vs Gene Tree, 2=Gene Tree vs Species Tree
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
Optional parameters:
    --input_sps_tree        Species tree file in Newick format (required when --mode 2; polytomies allowed)
    --metric                species_rf (default) or mulrf
    --rooted                mulrf: compare rooted clusters instead of unrooted splits; species_rf is always rooted
                            (a rooted comparison skips gene trees whose root has > 2 children: unrooted_gene_tree;
                            root them first, e.g. with Phylo_Rooter)
    --threads               Number of worker processes, default = 1; the output is byte-identical for any value
    --output_dir            Output directory, default = tree_comparator/ (files tree_comparator_mode1.tsv, tree_comparator_mode2.tsv)
Usage:
    PhyloTracer Tree_Comparator --mode 1 --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap
    PhyloTracer Tree_Comparator --mode 2 --metric mulrf --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk
Output columns, both metrics (tree_comparator_mode1.tsv; mode 2 has tre_id and gene_tree_* instead):
    tre_id_1, tre_id_2                 Tree IDs (mode 2: tre_id)
    metric                             species_rf or mulrf
    rooted                             true / false (species_rf: always true)
    gene_tree_1_leaf_count             Leaves of tree 1 (before restriction to the shared species); also tree 2
    gene_tree_1_species_count          Species in tree 1; also tree 2
    shared_species_count               Species in both trees (mode 2: in the gene tree and the species tree)
    distance                           Distance (integer)
    maximum_distance                   Number of clusters (species_rf, rooted mulrf) or nontrivial splits
                                       (unrooted mulrf) of both trees together, after restriction
    normalized_distance                distance / maximum_distance, 6 decimals
Then for --metric species_rf:
    shared_species_cluster_count            Species clusters found in both trees
    gene_tree_1_only_species_cluster_count  Species clusters found only in tree 1 (mode 2: gene_tree_only_...)
    gene_tree_2_only_species_cluster_count  Species clusters found only in tree 2 (mode 1 only)
Then for --metric mulrf, mode 1:
    pair_type                          single/single, MUL/single, single/MUL or MUL/MUL (after restriction)
    distance_definition                RF, MulRF, edge_side_multiset (unrooted MUL/MUL) or cluster_multiset (rooted MUL/MUL)
    gene_tree_1_multicopy_species_count, gene_tree_2_multicopy_species_count
                                       Shared species with more than one copy in that tree
    gene_tree_1_split_count, gene_tree_2_split_count
                                       Nontrivial splits (rooted: non-root clusters) after restriction and extension
    shared_split_count                 Splits (clusters) found in both trees; NA for unrooted MUL/MUL rows
    shared_side_count                  Unrooted: edge sides found in both trees (distance = split counts - this)
mulrf, mode 2:
    pruned_gene_count                  Genes of species that are not in the species tree (removed)
    multicopy_species_count            Species with more than one copy in the gene tree
    pair_type, distance_definition     MUL/single (MulRF) or single/single (RF)
    gene_tree_split_count              Nontrivial splits (rooted: non-root clusters) of the gene tree
    extended_species_tree_split_count  The same for the species tree restricted and extended by copy stars
    shared_split_count                 Splits (clusters) found in both
    species_level_rf                   RF between the species tree and the gene tree reduced to one leaf per species (not zero for every conflict-free tree with duplications; see the caveat)
    copy_structure_term                distance - species_level_rf; depends on the gene tree only
```
**What `species_rf` measures.** Agreement of the *species sets* below the nodes of the two trees. Copies are invisible: a duplicated subtree `((A,B),(A,B))` gives the cluster {A,B} twice and agrees with a species tree that has {A,B}. Use it to ask whether the species groupings of a gene tree conflict with the species tree, whatever the duplications.

**What `mulrf` measures.** Topology on the gene copies. Both trees are first restricted to the shared species; a species with one copy in one tree and k > 1 copies in the other is replaced, in the first tree, by a star of k copies (the MulRF extension). Edge sides (unrooted) or clusters (`--rooted`) are then compared as multisets of species-count vectors. For two single-copy trees this is the Robinson-Foulds distance; for a multi-copy tree against a single-copy tree it is MulRF (equal to MulRFScorer on 153 test cases); for two multi-copy trees it is the edge-side multiset distance, a polynomial lower bound of the Robinson-Foulds distance between multi-labelled trees (that exact distance is NP-hard). The edge-side multiset distance is symmetric and 0 for identical trees but can be 0 for two different multi-copy trees, and after restriction to shared species the triangle inequality does not hold in general; do not call it a metric. There is no published rooted MulRF; the rooted variant is checked against hand cases and an explicit construction only.

**Caveat: MulRF counts duplications, not only conflict.** A gene tree that agrees perfectly with the species tree but has one duplication still has MulRF > 0, because the duplication creates splits with copies of one species on both sides, which the extended species tree does not have. Example: species tree `(((A,B),C),D)`, gene tree `((((A1,B1),(A2,B2)),C1),D1)`: MulRF 4 of 6 (normalized 0.67), species_rf 0. Mode 2 therefore splits MulRF into `species_level_rf` (RF between the species tree and the gene tree reduced to one leaf per species, here 0; the reduction contracts every edge that has a species on both sides, so after a duplication whose copies share species the reduced tree is less resolved and `species_level_rf` is above 0 even without any conflict) and `copy_structure_term` (here 4), which depends on the gene tree only (FastMulRFS, Molloy & Warnow 2020, Lemma 13). A copy placed in a wrong clade raises both terms: gene tree `((((A1,B1),(A2,C1)),B2),D1)` gives MulRF 6 of 6 = 1 + 5 (species_rf 1 of 5). A resolved clade of copies of one species also costs one split each (`((((A1,A2),A3),B1),(C1,D1))` against `((A,B),(C,D))`: 1 of 5). In simulated conflict-free families with about two copies per species, `species_level_rf` was above 0 in 93 % of families: it separates conflict from copy structure only when duplicated copies rarely occupy the same species.

**Comparing values across pairs.** `normalized_distance` divides by the number of clusters or splits of the two restricted trees, so it lies between 0 (same) and 1 (none shared). In simulations of single-copy rooted trees it was comparable between pairs of different size once roughly 50 or more species are shared; with 10-20 shared species a single change moves it in large steps (5_revision/25_tree_comparator_normalization). Report `shared_species_count` with the value. A chance-corrected version was tested and is not provided: the expected normalized distance of two random trees is already above 0.96 from 10 species. **Do not compare `--metric mulrf` values between gene families as a measure of conflict.** In simulations of gene families with duplications and losses inside a known species tree, mulrf `normalized_distance` was 0.6-0.95 with no conflict at all, grew with the number of gene copies, and ranked families by their true conflict poorly (Spearman 0.19 pooled over copy numbers). The same holds for `species_level_rf` divided by its maximum, for (distance - copy_structure_term) / (maximum - copy_structure_term), and for mode 1 between two multi-copy trees. Use mulrf to compare trees of the same genes or of the same copy structure, and use its columns to describe a tree, not to rank families. `--metric species_rf` was the least affected (Spearman 0.90; 0.02-0.05 with no conflict at about two copies per species), but it also reads duplications followed by different losses as conflict (up to 0.2 at four to seven copies per species), so it is comparable only between families with similar copy numbers. Report the leaf and species counts with the values.

**Rows and NA values.** Every pair (mode 1) and every gene tree (mode 2) gets a row; there is no filter on the number of shared species. No shared species: `distance`, `maximum_distance` and `normalized_distance` are NA and `shared_species_count` is 0. Shared species but no common cluster or split: `distance` = `maximum_distance` and `normalized_distance` = 1. `maximum_distance` 0 (too few shared species or copies for any cluster or split, for example one shared species, or fewer than four shared leaves for unrooted splits): `normalized_distance` is NA, not 0. A tree that fails with an unexpected error gives NA rows and is listed in `skipped_trees.tsv`. Mode 2 rows are sorted by distance (NA last), mode 1 rows follow the order of the gene-tree list.
### PhyloTree_CollapseExpand
```
Description:
    To transform a phylogenetic tree in Newick format into a 'comb' structure based on a predefined support value threshold. With `--revert` the comb is then resolved into an arbitrary binary tree (inserted branches: length 0, support 0); this is not the original tree
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --support_value         Support cutoff in percent; internal branches with support BELOW it are collapsed (default = 50). Supports are read on each tree's own scale (0-1 or 0-100, decided once per tree), and a value strictly between 0 and 1 is read as a fraction (0.5 = 50). The collapsed branch length is added to each child branch, so root-to-tip distances are unchanged.
Optional parameters:
    --revert                If set, after collapsing, resolve every polytomy into an arbitrary binary order (inserted branches: length 0, support 0). This does not restore the original topology or supports, default = False
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer PhyloTree_CollapseExpand --input_GF_list GF_ID2path.imap
```
### PhyloSupport_Scaler
```
Description:
    To recalibrate support value from bootstrap or posterior probability in a phylogenetic tree, scaling them between [0,1] and [1,100] ranges for computational compatibility, and vice versa to meet various analytical needs
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --scale_to              Target support value range: "1"   → rescale to [0, 1] (posterior probability format), "100" → rescale to [0, 100] (bootstrap percentage format)
Optional parameters:
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer PhyloSupport_Scaler --input_GF_list GF_ID2path.imap --scale_to 100
```
### BranchLength_NumericConverter
```
Description:
    Writes branch lengths as plain decimals. Some phylogenetic software outputs branch lengths in scientific notation (e.g., 1.23e-05) or with inconsistent decimal places, which can cause parsing errors in downstream tools. This module always writes every branch length as a fixed-point decimal with --decimal_place digits; scientific notation is converted (1.23e-05 with 7 decimals -> 0.0000123). A non-zero length shorter than half the last decimal place becomes 0 (1e-05 with 4 decimals -> 0.0000); the run then logs a warning naming the tree and the number of such branches. Trees without support values are written without supports.
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
Optional parameters:
    --decimal_place         Number of decimal places to keep for branch lengths, default = 10
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer BranchLength_NumericConverter --input_GF_list GF_ID2path.imap
```
### OrthoFilter_LB

**Description:** Prunes phylogenomic noise from both single-copy and multi-copy gene family trees by removing tips with abnormally long branches. This module helps eliminate potential artifacts such as Long Branch Attraction (LBA).

**Required parameters (CLI):** `--input_GF_list`, `--input_imap`, `--rrbr_cutoff`, `--srbr_cutoff`

**1. Root Relative Branch Ratio (RRBR)**

**Concept:** Measures the deviation of a specific gene's **root-to-tip path length** relative to the **global average** of root-to-tip distances in the same gene tree.

* **Purpose:** Detects outlier sequences evolving significantly faster or slower than the family norm.
* **Formula:**

$$
\text{RRBR} = \frac{\text{Root-to-tip distance} - \text{Average root-to-tip distance}}{\text{Average root-to-tip distance}}
$$

**2. Sister Relative Branch Ratio (SRBR)**

**Concept:** Measures the evolutionary distance of a gene relative to its **nearest neighbor** (sister subtree) using root-to-tip distances.

* **Purpose:** Identifies local branch length asymmetry. A gene significantly longer than its "sister" is a high-risk candidate for phylogenetic noise, even in fast-evolving families.
* **Formula:**

$$
\text{SRBR} = \frac{\text{Root-to-tip distance} - \text{Sister root-to-tip distance}}{\text{Sister root-to-tip distance}}
$$

**Where:**

* **Root-to-tip distance:** Path length from the tip to the root.
* **Average root-to-tip distance:** Mean root-to-tip path length across all tips in the same gene tree.
* **Sister root-to-tip distance:** For a leaf sister, the root-to-tip distance of the sister tip. For an internal sister node, the mean root-to-tip distance across all descendant leaves of the sister subtree.

**3. Long-branch decision mode**

**Concept:** Controls how RRBR and SRBR are combined during pruning.

* `or` (lenient): remove a tip when `RRBR >= rrbr_cutoff` **OR** `SRBR >= srbr_cutoff`.
* `and` (strict): remove a tip only when `RRBR >= rrbr_cutoff` **AND** `SRBR >= srbr_cutoff`.

```
Description:
    To prune phylogenomic noises from both single-copy and multi-copy gene family trees by removing the tips with long branch length
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --rrbr_cutoff           RRBR threshold for flagging outlier tips. Default = 5 (tip must deviate >500% from the tree-wide mean) For datasets with high divergence between lineages, consider relaxing to 8-10. For conserved gene families, tighten to 3
    --srbr_cutoff           SRBR threshold for flagging locally asymmetric tips. Default = 2.5 (tip must be >250% longer than its sister subtree)
Optional parameters:
    --lb_mode              Long-branch decision mode: or|and, default = or
    --visual                If set, export before/after tree visualization PDFs, default = False
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer OrthoFilter_LB --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --rrbr_cutoff 5 --srbr_cutoff 2.5
```
### OrthoFilter_Mono

**Required parameters (CLI):** `--input_GF_list`, `--input_taxa`, `--input_imap`, `--input_sps_tree`

**Default rule (`--method nested`):** a gene X of lineage b is removed when the rest of its parent clade (sister set) and the rest of its grandparent clade (aunt set) both contain lineage a only (a != b), the parent split has support >= `--support_cutoff` (default 70; 0-1 supports are read as fractions; splits added to resolve polytomies count as unsupported), and the species tree does not place lineage b inside lineage a. The test is repeated on the pruned tree until nothing changes. A clade of two or more genes that sits inside another lineage the same way is written to `delete_gene/` with `removed_flag` 0, and removed only with `--remove_clusters` (and only when it is smaller than the host lineage and either displaced from the rest of its own lineage or smaller than the host genes beside it): a nested clade cannot be told apart from genuine gene-tree discordance (incomplete lineage sorting, hidden paralogy) by topology alone. Gene trees should be rooted with an outgroup (e.g. `Phylo_Rooter`); the rule reads nesting from the rooted tree.

Injection test (5_revision/12_mono_prototype_compare): one gene moved into another lineage was removed in 97-99 % of cases whatever the host lineage size, against 0-53 % for the purity rule, which removes a single misplaced gene only when the host lineage has 9-18 genes. Several misplaced genes in one small lineage are found less often (about 0.3-0.4).

**Legacy rule (`--method purity`), scoring logic:**

**1. Dominant Lineage Purity**

**Concept:** Measures how strongly a lineage is dominated by target taxa labels.

* **Formula:**

$$
\text{Purity}=\frac{\text{N}_{\text{target}}}{\text{N}_{\text{dominant tips}}}
$$

**Where:**

- $N_{\text{target}}$ = number of target taxa tips  
- $N_{\text{dominant tips}}$ = total tips in dominant lineage 

**2. Phylogenetic Distance Score**

**Concept:** Alien lineages mapped deeper and farther from the target lineage in the species tree are more likely to be removed.

* **Formula:**

$$
\text{PhyloDist}=\text{Depth}(\text{MRCA}(\text{target}))-\text{Depth}(\text{MRCA}(\text{target}\cup\text{alien}))
$$

**3. Alien Coverage Score**

**Concept:** Alien lineages occupying fewer tips within a dominant lineage are more likely to be noise.

* **Formula:**

$$
\text{AlienCov}=\frac{\text{N}_{\text{alien}}}{\text{N}_{\text{dominant tips}}}
$$

**4. Alien Depth-Variation Score**

**Concept:** Alien lineages inserted more deeply relative to the dominant lineage root are more likely to be removed.

* **Formula:**

$$
\text{AlienDepth}=\text{Depth}(\text{alien})-\text{Depth}\left(\text{MRCA}(\text{dom})\right)
$$

**5. Combined Ranking Score**

**Concept:** Candidates are ranked by a multiplicative score using normalized components.

* **Formula:**
  
$$
\text{Combined}=\text{Norm}(\text{PhyloDist})\times\text{Norm}(\text{AlienDepth})\times\left(-\log_{10}\left(\text{AlienCov} + 10^{-4}\right)\right)
$$

**6. Removal Stopping Rules**

**Concept:** The iterative pruning stops as soon as the dominant-lineage purity reaches `purity_cutoff`, or when the removal cap `max_remove` is reached (including cases where removing the next candidate would exceed the cap).
 
* **Formula:**
  
$$
\text{max remove}=\max\left(\lfloor\text{max remove fraction}\times\text{N}\_{\text{dominant tips}}\rfloor,1\right)
$$

The same fraction also caps the whole tree: over all pruning rounds, target clades and lineages,
at most $\max(\lfloor\text{max remove fraction}\times\text{N}\_{\text{tree tips}}\rfloor,1)$ tips are removed
(N counted before pruning). Before 1.1.0 the lineage cap was recomputed on the pruned tree in every round,
so the total could exceed the fraction.

```
Description:
    To prune phylogenomic noise from both single-copy and multi-copy gene family trees. It removes outliers and paralogs based on predefined taxonomic constraints (e.g., ensuring members from taxa such as families or orders form monophyletic groups). Caution: Groupings should be selected with care, prioritizing well-established relationships unless otherwise required for specific objectives
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_taxa            Two-column mapping file (gene_id<TAB>clade_or_lineage_label)
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --input_sps_tree        Species tree file in Newick format
Optional parameters:
    --method                nested: remove a gene whose sister and aunt subtrees both belong to one other lineage (per gene, independent of lineage size); purity: legacy dominant-lineage purity rule, default = nested
    --support_cutoff        nested only: minimum support (0-100) of the split that nests a gene, default = 70
    --remove_clusters       nested only: also remove nested clades of two or more genes (smaller than the host lineage and displaced from their own lineage, or smaller than the host genes beside them); they are always reported; default = False
    --purity_cutoff         purity only: target purity for dominant lineage, default = 0.95
    --max_remove_fraction   purity only: maximum fraction of tips removed, per dominant lineage and in total per tree over all rounds (at least one tip), default = 0.5
    --visual                If set, export before/after pruning visualization PDFs, default = False
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer OrthoFilter_Mono --input_GF_list GF_ID2path.imap --input_taxa Clade.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk
```
### TreeTopology_Summarizer
```
Description:
    To enumerate and visualize the frequency of both absolute and relative topologies for single-copy gene trees or interested predefined clades. Visualization outputs are vector PDFs: each topology panel is rendered at A4 width and merged in a single-column, top-to-bottom layout (no PNG rasterization).
    Relative groups: trees are taken in a fixed order (more species first, then topology string, then tree ID); each unassigned tree with RF = 0 to the seed on the shared species joins the seed's group. The groups do not depend on the input order (see "Limits and conventions").
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
Optional parameters:
    --visual_top            Number of top-ranked topologies to visualize, default = 10
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer TreeTopology_Summarizer --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap
```
### Tree_Visualizer
```
Description:
    To mark tips of gene trees with provided tags, identify GD nodes, and integrate gene duplication results onto the species tree
    Tree figures are exported as vector PDFs. Category colors are assigned consistently by label across output files.
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
Optional parameters:
    --keep_branch           Whether to preserve branch lengths in plotting: 1=yes, 0=no
    --tree_style            Tree layout style: r=rectangular, c=circular
    --gene_categories       One or more two-column files (gene_id<TAB>category_label) for color annotations
                            Format: each line is "gene_id<TAB>label" (no header required)
                            Optional header naming rule: first line can be "gene_id<TAB>HeaderName";
                            HeaderName is used as the displayed column title (recommended: Family, Order, Clade; avoid spaces/special chars)
                            Meaning: each file is one categorical layer (family/order/clade)
                            Example files in 09_Tree_Visualizer: Family.imap, Order.imap, Clade.imap
                            Note: for species-tree family-duplication mapping, the first file in --gene_categories is used as the family map;
                            a family is marked at a species-tree node only for a gene duplication (GD rule of GD_Detector, thresholds
                            --gd_support ... --deepvar below) at which the family has genes in both GD child clades
    --input_sps_tree        Species tree file in Newick format
    --heatmap_matrix        Gene-associated numeric matrix file (recommended: .txt/.tsv tab-delimited; also supports .csv/.xls/.xlsx), genes as row index.
                            Rows are matched to genes by exact ID; a gene that is not a row gets empty cells.
                            Values should be in the range [0, 100]; normalize your data before input if needed.
    --visual_gd             If set, overlay predicted GD nodes on gene-tree figures, default = False
    --gd_support            Minimum support of a GD candidate node used by --visual_gd and the species-tree family map (range: 0-100), default = 50
    --subclade_support      Minimum support required in GD child subclades used by --visual_gd and the species-tree family map (range: 0-100), default = 0
    --dup_species_proportion  Minimum number of shared species divided by the number of species under the mapped species-tree node, used by --visual_gd and the species-tree family map (range: 0-1), default = 0
    --dup_species_num       Minimum number of overlapping duplicated species under a GD node used by --visual_gd and the species-tree family map, default = 2
    --deepvar               Maximum depth difference used by --visual_gd and the species-tree family map (same meaning as in GD_Detector), default = 1
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer Tree_Visualizer --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap
```
### GD_Detector
```
Description:
    To identify gene duplication events by reconciling gene trees with a species tree
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --gd_support            Minimum support of a GD candidate node (accepted range: 0-100; typical: 50-100), default = 50
    --subclade_support      Minimum support required in GD child subclades (accepted range: 0-100), default = 0
    --dup_species_proportion  Minimum number of shared species divided by the number of species under the mapped species-tree node (range: 0-1), default = 0
    --dup_species_num       Minimum number of overlapping duplicated species under a GD node, default = 2
    --input_sps_tree        Species tree file in Newick format
    --deepvar               Maximum depth difference, in species-tree levels, between the species-tree node to which the GD clade maps and the last common ancestor of the species found in both child clades. 0 requires the two to be the same node; higher values keep GD nodes whose doubly retained species form a more deeply nested clade. Default = 1. This is a difference of node depths, not a variance (see 'Limits and conventions').

Optional parameters:
    --gdtype_mode           GD type assignment mode, default = relaxed.
                            relaxed: a child lineage (A or B) of the mapped species-tree node is covered by a GD copy
                            when the copy contains at least one species of that lineage.
                            strict: as relaxed, and the covered species must reach the lineage: their LCA may lie at most
                            --deepvar nodes below the lineage node, otherwise that slot counts as not covered.
                            Without gene loss both modes give identical types.
                            Types: AABB (both lineages carry both copies), AXBB (lineage A carries one copy),
                            AABX (lineage B carries one copy), Complex (other patterns). As in Tree2GD, A is the child
                            written first in the species-tree Newick, so AXBB and AABX swap if the species tree is
                            written the other way round; column single_copy_lineage names the lineage that kept one
                            copy (a species, or its node label S# in numed_sptree.nwk of the same run). The lineage
                            does not depend on that order; its S# label does. Output columns gd_node (gene-tree node, N#) and
                            single_copy_lineage are appended; Tree ID + gd_node identifies a GD across modules.
    --threads               Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value.
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer GD_Detector --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk --gd_support 50 --subclade_support 50 --dup_species_proportion 0 --dup_species_num 2 --deepvar 1
Output columns of gd_type_<mode>.tsv (one row per internal species-tree node):
    Newick_label            Species-tree node (S# in numed_sptree.nwk)
    GD                      Number of GD events mapped to the node, over all gene trees
    NUM                     Number of gene-tree clades mapped to the node; a chain of nested clades with the
                            same mapping (for example a clade and the duplication inside it) counts once
    GD_ratio                GD / NUM as a percentage: GD events per mapped clade, not the share of clades
                            with a GD. It can exceed 100 % when duplications are nested at one node
                            (two successive duplications in one clade give GD 2, NUM 1, GD_ratio 200 %).
    GD_clades               Number of the NUM clades that hold at least one GD event
    GD_clade_ratio          GD_clades / NUM as a percentage: the share of mapped clades with a duplication
                            (at most 100 %; the measure used to place WGDs, e.g. MAPS, Li et al. 2015)
    AABB, AXBB, AABX, Complex   GD events of each type at the node
```
### GD_Visualizer
```
Description:
    To visualize gene duplication detection results and integrate findings onto the species tree
Required parameters:
    --input_sps_tree        Numbered species tree file in Newick format (use the numbered tree output from GD_Detector, e.g., numed_sptree.nwk).
                            The run stops with an error if a GD level of --gd_result is not a node of this tree.
    --gd_result             GD result table produced by GD_Detector
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
Optional parameters:
    --output                Output PDF path, default = <gd_result_basename>.pdf
Usage:
    PhyloTracer GD_Visualizer --input_sps_tree numed_sptree.nwk --gd_result gd_result_relaxed.txt --input_imap gene2sps.imap
```
### GD_Loss_Tracker

Trace inferred lineage states and loss transitions after gene duplication.

```bash
PhyloTracer GD_Loss_Tracker \
  --input_GF_list GF_ID2path.imap \
  --input_sps_tree sptree.nwk \
  --input_imap gene2sps.imap \
  --gd_node "SpeciesA,SpeciesB" \
  --node_count_mode parsimony \
  --output_dir loss_parsimony
```

- `--gd_node SP1,SP2`: select events whose **GD origin is exactly the MRCA** of two input species, then trace their descendants. Repeat for multiple origin nodes. It does not filter the location of loss. The old `--mrca_node` spelling remains a compatible alias. Pass species names, not `S20` or another generated node ID.
- `--target_species SP`: retain output paths ending in the specified species; repeat for multiple species. This filtering happens after per-event transition inference.
- `--node_count_mode parsimony` (default): assign shared transition types to fully affected clades, then count once per `Tree ID + GD ID + node + type` in the node summary.
- `--node_count_mode accumulate`: count every descendant-species path transition, including repeated ancestral steps. These counts are not independent biological loss events.
- `--parsimony_min_support_species` (default `2`): minimum affected species at an internal candidate node. Rejected clades are skipped, not re-expanded; terminal assignments are exempt. Ignored in accumulate mode. (The former `--parsimony_min_support_ratio` was removed: the clade cover selects only fully affected clades, so the fraction was always 1.) On simulated families with one WGD a gate of 3 instead of 2 lowered event-level recall from 0.93 to 0.58 at about the same precision; re-expanding rejected clades instead of skipping them was worse (precision 0.47), so the default 2 and skipping are kept.
- `--include_unobserved_species` (default on): species absent from the entire family are classified by GD-child presence like any other species, and `gd_loss.csv` marks them with `Species in family` = `no` (in `gd_loss_events.tsv` they are listed under `Affected species absent from family`). Their loss is inferred from absence: with incomplete genomes or transcriptomes, filter on that column or use `--no-include_unobserved_species`, which gives them `Species final loss type` `NA` (internal reason `missing_data`), the behaviour before 1.1.0. Numeric paths and GD detection do not change. In simulation without missing data the default found all true losses in cleanly resolved families, against 72.5 % with the option off.
- `--gd_support`, `--subclade_support`, `--dup_species_proportion`, `--dup_species_num`, `--deepvar`: GD detection thresholds, same meaning as in GD_Detector (defaults 50, 0, 0, 2, 1). Use the same values as in GD_Detector so that both outputs describe the same GD events; join the two tables on `Tree ID` + `GD node` (gene-tree node name), not on `GD ID`, which is a running number in each module.
- `--output_dir DIR`: write directly in DIR; otherwise use the command-specific output folder.

Outputs: `gd_loss.csv`, `gd_loss_events.tsv`, `gd_loss_node_summary.tsv`, and `numed_sptree.nwk`.
The node summary contains `P2_0/P2_1/P1_0` or `C2_0/C2_1/C1_0`, but no retention (`2_2`) column. Neither mode directly exports cumulative inherited-state histories.

**Transition definitions:** `2_1` means 2→1, `1_0` means 1→0, and `2_0` means 2→0 between adjacent numeric path nodes. Each is one transition record; `2_0` is not counted twice. Terminal `2_0` instead means absence from both GD child subclades and does not distinguish direct from sequential loss. See the [detailed guide and Chinese translation](docs/gd_loss_tracker.rst) for examples, output fields, missing-data limits and cumulative-history summaries.

### GD_Loss_Visualizer
```
Description:
    Renders pie charts of copy-state distributions (2→2 / 2→1 / 2→0) at each node
    of the species tree, enabling visual identification of lineage-specific gene loss patterns.
Required parameters:
    --gd_loss_result        CSV table generated by GD_Loss_Tracker (gd_loss.csv)
    --input_sps_tree        Numbered species tree in Newick format (numed_sptree.nwk from GD_Detector)
Optional parameters:
    --output                Output PDF path, default = gd_loss_pie_visualizer.PDF
Usage:
    PhyloTracer GD_Loss_Visualizer --input_sps_tree numed_sptree.nwk --gd_loss_result gd_loss.csv
```
Example data layout:
    `example_data/13_GD_Loss_Visualizer/parsimony/` and
    `example_data/13_GD_Loss_Visualizer/accumulate/` each contain the rendered
    PDF plus the exact `gd_loss.csv`, `gd_loss_node_summary.tsv`, and
    `numed_sptree.nwk` files used for that mode.
    Keep `gd_loss_node_summary.tsv` next to `gd_loss.csv`: node-loss counts are read from it.
    Without it they are rebuilt from `gd_loss_events.tsv` of the same run (same counts, terminal
    branches included). Without both, parsimony counts come from the `GD loss pattern` column,
    which lists internal nodes only, so losses on terminal branches are not drawn (a warning is
    logged).
### Ortho_Retriever
```
Description:
    To infer single-copy putative orthologs by splitting paralogs from large-scale gene family trees for multiple species, using gene length to resolve within-species paralog conflicts and optional synteny blocks to further refine candidate ortholog sets. When requested, Ortho_Retriever can also attach strict sister-clade outgroup genes to each written tree
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --input_gene_length     Two-column mapping file (gene_id<TAB>gene_length)
Optional parameters:
    --input_synteny_blocks  Raw synteny file or directory of SpeciesA.SpeciesB.anchors files; the optional third anchors column is the raw pair score
    --synteny_threshold     Minimum supported fraction of all cross-species gene pairs in each single-copy candidate tree (0-1, default = 0.2; requires --input_synteny_blocks)
    --add_outgroup          Attach closest sister-clade outgroup genes to output trees. Outgroup species must not overlap with ingroup species and must be single-copy within the candidate sister clade
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer Ortho_Retriever --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_gene_length gene2length.imap

Outputs include `ortho_retriever_summary.txt` and `ortholog_trees.tsv`. With `--input_synteny_blocks`, each candidate single-copy subtree with n tips has `n * (n - 1) / 2` cross-species gene pairs. The filtering `synteny_rate` is the number of explicitly supported pairs divided by that full count; pairs absent from the anchors data, including missing species-pair files, count as unmatched. `ortholog_synteny_report.tsv` records `total_pairs`, `matched_pairs`, `unmatched_pairs`, `synteny_rate`, and the separately named raw `mean_matched_anchor_score` (which can exceed 1 and is not compared with the rate threshold). Trees containing multiple genes from the same species are rejected as invalid single-copy candidates. Directory inputs build a reusable SQLite index under `${XDG_CACHE_HOME:-~/.cache}/phylotracer/synteny` as files are queried; changed files are reindexed on the next run. When `--add_outgroup` is enabled, `ortho_retriever_summary.txt` contains the rooted ingroup+outgroup combined trees and an additional `ortholog_outgroup_report.tsv` file records the selected outgroup genes and per-tree status (`ok` or `skip_no_valid_outgroup`), with only a header if no trees pass filtering.
```
### Hybrid_Tracer
```
Description:
    To screen GD-derived gene sets with HyDe on species-tree mapped GD nodes and summarize admixture-compatible triplets
    Not evidence of hybrid origin on its own: in a pre-registered simulation test (1,000 families, base condition) it made calls in 22/50 replicates without allopolyploid origin and 17/20 with a true allopolyploid origin (see below).
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line
    --input_Seq_GF_list     Tab-delimited mapping file (GF_ID<TAB>alignment_path), aligned with --input_GF_list IDs
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --input_sps_tree        Species tree file in Newick format
Node selection uses fixed thresholds: at least 10 classified GD events and an AXBB + AABX fraction of at least 0.1 (not configurable).
Optional parameters:
    --mrca_node             Restrict Hybrid_Tracer to the MRCA of SP1 and SP2. Format: SpeciesA,SpeciesB (comma-separated, no space). If multiple are provided, only the first valid pair is used.
    --outgroup_species      Outgroup species for the GD node chosen with --mrca_node: only genes of this species are used as outgroup genes. Requires --mrca_node (without it the run stops with exit 2).
    --split_groups          Number of partitions for HYDE batch processing, default = 1
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer Hybrid_Tracer --input_GF_list gf.txt --input_Seq_GF_list gf_aln.txt --input_sps_tree sptree.nwk --input_imap gene2sps.imap

Hybrid_Tracer keeps one outgroup species per HyDe matrix. For a GD node, candidate outgroup species are searched on the sister branch in topological-distance order; GD events are then grouped by the first candidate species that has a valid outgroup gene, and each outgroup-specific group is analyzed separately.

Outputs include `hyde_out.txt`, `hyde_filtered_out.txt`, and a run summary file `hyde_summary.txt` (its node table has a `note` column naming why a node gave no HyDe test, for example no matrix column with enough species). The HyDe tables include an `Outgroup` column indicating which outgroup species was used for each tested batch. Of the two candidate parents, `P1` is the one whose species name sorts first (independent of the Newick order of the species tree); `Gamma` is HyDe's estimate of the fraction of the hybrid's genome from `P1` (weight of the ((P1, Hybrid), P2) topology), the `P2` fraction is 1 - `Gamma`.
`hyde_filtered_out.txt` keeps the tests that the Benjamini-Hochberg procedure rejects at a false discovery rate of 0.05 over all tests of the run (every GD node, `--split_groups` batch and outgroup species together) and that have |Z| different from HyDe's sentinel 99999.9 and 0 < gamma < 1. The correction therefore no longer depends on how many `--split_groups` batches the events are cut into (the tests themselves still do). Earlier versions used P < 0.05 / m with m the triples of the same HyDe run (a Bonferroni correction per HyDe run, as HyDe's own `run_hyde.py` does); re-filtering the raw outputs of the simulation test below, Benjamini-Hochberg over the run made calls in 17/50 replicates without and 17/20 with an allopolyploid origin, against 22/50 and 17/20 with the per-run Bonferroni filter. `hyde_out.txt` keeps every test with its raw P-value, so another correction can be applied to it. `hyde_summary.txt` names the filter used.

**Simulation test of Hybrid_Tracer (2026-12-10).** In a pre-registered simulation test (7 scenarios, 10 replicates each, 1,000 families, base condition; PhyloTracer commit 3dfdf4fd, phyde 1.0.2), Hybrid_Tracer made a call (a row of `hyde_filtered_out.txt` naming one of the two tested species as a hybrid of the two candidate parent lineages) in 22/50 = 0.44 (95 % interval 0.300-0.587) replicates without allopolyploid origin (autopolyploidy, a diploid with one or two ancestral WGDs, introgression into a diploid) and in 17/20 = 0.85 (0.621-0.968) replicates with a true allopolyploid origin. Its output is a summary and visualisation of HyDe output on GD-derived gene sets, not evidence of hybrid origin on its own. Hybrid_Tracer has changed since that commit only in one import for Python 3.9.
```
### Hybrid_Event
```
Description:
    To test where the duplicated genes of a candidate polyploid H come from, given two candidate parents P1, P2
    and an outgroup species E. Eleven hypotheses (four classes) are fitted to the rooted gene trees:
      allopolyploid_P1xP2       allo      one copy from the P1 lineage, the other from the P2 lineage
      one_parent_unsampled      ghost1/2  one copy from P1 (P2), the other from an unsampled lineage
                                p1stem/p2stem  as ghost, the other copy from the stem of P1 (P2)
      autopolyploid             auto1/2   duplication on the H lineage after its split from P1 (P2)
      no_hybrid_specific_event  dip1/2    H sister to P1 (P2); copies from one duplication shared with P1 and P2
                                dip1_2w/dip2_2w  as dip, two nested shared duplications
    Families are chosen by copy number only (>= 2 H genes, >= 1 gene of P1, P2 and E). Every quintet
    (two H genes, one gene of P1, P2 and E) of a family is used with weight 1/(number of quintets), so every
    family weighs 1. The probability of each rooted quintet topology is computed exactly under the multispecies
    coalescent on the hypothesis (branch lengths fitted by maximum composite likelihood, 6 starts). Support =
    fraction of bootstrap resamples of families (or of --gene_blocks blocks) in which a hypothesis has the
    highest composite likelihood at its fitted lengths. The confidence set is the smallest set of hypotheses
    with support >= 0.95; the call is its class when all its members share one class, else "undetermined".
    Not identifiable in principle: a duplication shared by P1, P2 and H whose second copy was lost in P1 and P2
    is the same model as an unsampled parent attached at that point (classes no_hybrid_specific_event and
    one_parent_unsampled can then not be separated); without --subgenome_labels, which H copy came from which
    parent.
Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path)
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --hybrid                Candidate polyploid species
    --parents               The two candidate parent species (P1 P2)
    --outgroup_species      Outgroup species E, outside (H, P1, P2)
Optional parameters:
    --root_species          Root every tree on the genes of this species (they must be monophyletic); without
                            it the trees must be rooted (bifurcating root), unrooted trees are skipped
    --subgenome_labels      gene_id<TAB>label for H genes, exactly two label values (e.g. from synteny);
                            only pairs with different labels are used and oriented hypotheses ([A=X], [B=X]) are added
    --gene_blocks           gene_id<TAB>block_id; a family goes to the block of its first H gene, blocks are
                            resampled instead of families (linkage)
    --max_copies            Skip a family with more genes than this of H, either parent or the outgroup,
                            default = 4 (the number of quintets grows as the product of the copy numbers)
    --skip_trees_with_unmapped_genes  Skip trees with genes missing from the imap instead of stopping
    --n_boot                Bootstrap resamples, default = 500 (minimum 100)
    --seed                  Random seed, default = 1
    --threads               Processes for the fits, default = 1 (results do not depend on it)
    --output_dir            Output directory, default = hybrid_event/
Usage:
    PhyloTracer Hybrid_Event --input_GF_list gf.txt --input_imap gene2sps.imap --hybrid Ha --parents P1a P2a --outgroup_species E --root_species O

Outputs: `hybrid_event_call.txt` (call, confidence set, best hypothesis, families used and skipped, bootstrap),
`hybrid_event_hypotheses.tsv` (per hypothesis: rank, class, support, in_confidence_set, composite_loglik,
delta_loglik, fitted lengths in coalescent units, description), `hybrid_event_families.tsv` (per family:
used or the reason for skipping, number of quintets, block).

Tested (pre-registered, folder 5_revision/55_hybrid_event_cl, 15 simulated histories x 20 replicates x
1,000 families, true and IQ-TREE trees, with and without subgenome labels):
    wrong calls <= 1/20 in 14 of 15 histories in every mode; exception: allopolyploid with heavy loss and
    biased fractionation (2-15 usable families per replicate): 2/20 wrong in every mode.
    Correct allopolyploid calls (unlabelled / labelled, IQ-TREE trees): 18-20/20 and 20/20 at default
    ILS; 3/20 and 19/20 when all branches are halved. Unlabelled runs often end "undetermined" where
    labelled runs make the right call (two shared WGDs: 2/20 vs 20/20).
    Introgression P2 -> H (30 %, not modelled): 1/20 wrong (unlabelled), 0/20 (labelled).
    Peanut (A. hypogaea, parents A. duranensis and A. ipaensis, outgroup Medicago or Glycine):
    allopolyploid_P1xP2, support 1.000; labelled [A=X] (A subgenome from A. duranensis).
    Runtime: 200 families (example 18), 987 s on 1 thread, 330 s on 8 threads, 0.3 GB.
    Families with fewer than ~20 usable families: treat any call as unreliable (see docs/limitations.rst).
```
### Hybrid_Visualizer
```
Description:
    To visualize HyDe-derived admixture summaries, highlighting gene-tree context and gamma-supported triplets
Required parameters:
    --hyde_out              HYDE output table file
    --input_sps_tree        Species tree file in Newick format
Optional parameters:
    --node                  Use node-mode heatmaps (monophyletic clade stacking) instead of leaf-mode output
    --output_dir            Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory
Usage:
    PhyloTracer Hybrid_Visualizer --hyde_out hyde_filtered_out.txt --input_sps_tree sptree.nwk

The combined image legend uses red for the focal hybrid/clade, blue for the target internal node label in `--node` mode, yellow for γ values, and white labels for tested HyDe combinations.
```
### HaploFinder

**Description:** A unified pipeline that extracts GD-derived gene pairs from rooted gene family trees, writes raw gene-tree pair colors, projects those pairs onto chromosome-level dotplots, and reports candidate conversion-like zones (not independently validated) via color-pattern scanning. When `--parental_sps` and `--hyb_sps` are provided, subgenome assignment (A/B/...) is performed inline using S-node sister-clade logic. Optional `--input_fasta` partitions the complete in-memory assignment set into per-subgenome FASTA files; assignment is not limited to genes that also occur in the GD-pair output table.

In `haplofinder_output.tsv`, `Raw_pair_color` preserves the original gene-tree classification, whereas `Pair_color` is the chromosome-projection color used for dotplot interpretation (`primary` projection = red, `homeologous` projection = blue). Projection inference is genome-wide: explicit A/B/D suffixes are used first when both genomes share a suffix letter (disjoint suffixes such as 1S vs 1A/1B are treated like names without suffixes), numeric `N -> kN` chromosome systems are scored by whole-genome offsets, and other labels use normalized anchor coverage with global one-to-one matching. Explicit suffix mapping requires support from at least 60% of donor chromosomes. Density-based mapping additionally requires a top/runner-up score ratio of at least 1.15. Otherwise `Projection_type` is `ambiguous`, `Pair_color` retains `Raw_pair_color`, and the pair is excluded from conversion-zone scanning. Dotplots use `Pair_color`; local conversion-zone scanning uses `Raw_pair_color` only on confident chromosome-pair projections so local gene-tree deviations are not erased by chromosome-level recoloring.

**Candidate conversion-like zones (not independently validated).** For each chromosome pair with a confident projection and at least `--min_conv_pairs` pairs, the pairs are split into collinear chains: genes are ranked along each chromosome, and consecutive pairs of a chain are at most 50 genes apart on both genomes (either orientation on species_b). Within a chain, a zone is a run of signal-colour pairs (`Raw_pair_color` blue on a primary projection, red on a homeologous one) at least `--min_conv_run` genes long (default 5; counted as the smaller of the numbers of distinct species_a and species_b genes, so one gene with several partners counts once), with background-colour pairs of the same chain on both sides; a run whose chain ends within 50 genes of a species_b chromosome end, and runs away from it, needs background on the inner side only. No significance test is made. `Gene_conversion_zone` gives the zone id and `Gene_conversion_signal_run` the run length in genes. `Homeologous_exchange_direction` is written only for the signal-colour pairs of a zone (`B_to_A` on a primary projection, `A_to_B` on a homeologous one): a direction needs a segment, not a single pair (Chalhoub et al. 2014, *Science*; Bertioli et al. 2019), so single pairs and chromosome pairs without a confident projection get `.`. Blind spots: a run that ends at a break in collinearity away from a chromosome end, chromosome pairs without a confident projection (for example non-homologous chromosome pairs after a translocation), regions without gene pairs, and tracts shorter than `--min_conv_run` genes are not reported. In peanut (*Arachis hypogaea* Tifrunner against *A. duranensis*), compared with tracts of genes whose subgenome origin, from A/B diagnostic SNPs (Bertioli et al. 2019, *Nat. Genet.*), differs from that of their chromosome, the default settings reported 13 zones, all overlapping such a tract (13/13; Wilson 95 % CI 0.77–1.00; 0.19 for zones placed at random), and found 6 of the 10 tracts of at least 10 genes that the scan can see (0.60; 0.31–0.83); 7 of the 16 tracts of at least 5 genes lie at chromosome ends. In simulations on the same pair table, 10-gene tracts were found in 95 % of runs, with 0.03 false zones per genome when no tract was present (1 when the background colours were taken from the observed table); with gene-tree colour noise inside the tract, 80 %. The default of 5 genes, the 50-gene chain gap and the chromosome-end rule were chosen on this same peanut data set, so these numbers are not an independent validation; check zones with SNP or read-level evidence before calling them conversions.

**Subgenome assignment logic**

For each hybrid-species gene, the algorithm walks upward from the leaf to the nearest S (speciation) node. Nodes added only to resolve a polytomy are skipped, so the sister clade of a gene in a polytomy is every other member of that polytomy (a polytomy holding the gene and both parents leaves it unassigned, whatever the input order). At that S-node, it inspects the sister clade:
- If the sister clade contains exactly **one** parental species tag and **no** other hybrid genes → assign the corresponding subgenome label (A, B, ...).
- If the sister clade contains multiple parental tags or hybrid genes → the assignment is ambiguous; the gene is left unassigned.

Labels follow the parental species names sorted as text (Python string order: case-sensitive, upper-case letters before lower-case), not the order in which they are given in `--parental_sps`: the name that sorts first gets "A", the second "B", etc. For example, `--parental_sps "ARI ARD"` and `--parental_sps "ARD ARI"` both give ARD = A and ARI = B. A gene receiving conflicting assignments across trees is flagged as "unknown".

**Microsynteny plot of one hybrid region (optional)**

    PhyloTracer HaploFinder --input_GF_list gf.txt --input_imap gene2sps.imap --input_sps_tree sptree.nwk --species_a ARD --species_b ARH --species_a_gff ARD.gff --species_b_gff ARH.gff --species_a_lens ARD.lens --species_b_lens ARH.lens --micro_region chr10:1.0-1.5Mb --micro_parent2 ARI --micro_parent2_gff ARI.gff --micro_synteny ARD_ARH.collinearity ARI_ARH.anchors

This adds `microsynteny_chr10_1000000_1500000.pdf` (species_a region on top, the species_b region in the middle, the optional `--micro_parent2` region below; genes as boxes coloured by strand, links as filled ribbons from one gene box to the other), a `.tsv` listing every drawn link, the link counts per parent (`# summary` lines) and how each parent region was chosen, and the same plot as JCVI input files `.blocks`, `.bed` and `.layout` (`python -m jcvi.graphics.synteny <stem>.blocks <stem>.bed <stem>.layout`; JCVI is not a PhyloTracer dependency). `--micro_scale gene` draws one equal-width slot per gene in position order instead of physical positions (default `bp`); links, colours and the `.tsv` are the same in both scales. Links:

* red: GD ortholog, a parent gene and a hybrid gene whose lowest common ancestor is a speciation node (supported at `--pair_support`) inside a GD node;
* blue: GD paralog, a parent gene and a hybrid gene whose lowest common ancestor is a GD node;
* grey: a syntenic pair from `--micro_synteny` (MCScanX `.collinearity`, JCVI `.anchors`, WGDI blocks or two-column gene pairs; pairs are matched to a parent by gene ID, so one file may hold both parents), drawn underneath.

A GD node is a supported duplication node (node and both children at `--gd_support`) of the gene tree whose two children both contain the hybrid and whose species all lie within the species-tree clade of the hybrid and the parents (species_a, `--micro_parent2` and `--parental_sps` if given), so older duplications shared with species outside that clade are not used; with one parent that is the hybrid's closest relative, name the other parent with `--micro_parent2` or `--parental_sps`, otherwise the polyploidy GD (which also holds the other parent) is excluded. Every pair is decided at its own lowest common ancestor, so nested duplications need no extra rule; a pair whose lowest common ancestor is another duplication (for example one of the parent lineage only) or an unsupported node gets no colour, and speciation pairs outside every GD node (for example in a single-copy family) are not red, so the red links are not the dotplot's red pairs. A pair coloured differently in different gene trees takes the majority colour; a tie leaves it uncoloured (counted in the `# summary` lines). Unless `--micro_parent_region` / `--micro_parent2_region` is given, a parent region is the span of the longest collinear chain (pairs at most 50 genes apart on both genomes) on the parent chromosome with the most partners of the region's genes: syntenic partners when `--micro_synteny` pairs the region with that parent, otherwise the red and blue partners. Without `--micro_synteny` no grey links are drawn.

```
Description:
    Unified pipeline for GD-pair extraction, projection-aware dotplot rendering, candidate conversion-like zone scan,
    subgenome assignment, and optional FASTA partitioning.

Required parameters:
    --input_GF_list         Tab-delimited mapping file (GF_ID<TAB>gene_tree_path)
    --input_imap            Two-column mapping file (gene_id<TAB>species_name)
    --input_sps_tree        Species tree file in Newick format
    --species_a             Name of species A (the diploid parent/donor; a warning is logged when it looks polyploid relative to species B, or equals --hyb_sps)
    --species_b             Name of species B (typically the polyploid/hybrid)
    --species_a_gff         Gene position table for species A, WGDI style: chr, gene_id, start, end, strand, order (6 columns; not raw GFF3)
    --species_b_gff         Gene position table for species B, same 6-column WGDI style
    --species_a_lens        Chromosome file for species A: chr<TAB>number of genes (WGDI lens)
    --species_b_lens        Chromosome file for species B: chr<TAB>number of genes (WGDI lens)

Optional parameters:
    --gd_support            Minimum support of GD nodes used for pair extraction (range: 0-100, default = 50)
    --pair_support          Minimum support of ortholog/speciation pair nodes (range: 0-100, default = 50)
    --parental_sps          Parental species names for subgenome assignment; space-separated, quoted string
                            (e.g., "ARD ARI"). Subgenome labels A, B, ... follow the names sorted as text,
                            not the order given (ARD = A, ARI = B). If provided, --hyb_sps must also be set.
    --hyb_sps               Hybrid species name for subgenome assignment (e.g., ARH).
                            If provided, --parental_sps must also be set.
    --input_fasta           Input FASTA file (.fa/.fasta). If provided, triggers FASTA partitioning
                            of the hybrid proteome into per-subgenome files using assignments
                            from haplofinder_output.tsv.
    --visual_chr_a          Optional chromosome list file (one name per line): draw only these species A
                            chromosomes in the dotplot. Plotting only: haplofinder_output.tsv and the other
                            analysis outputs are the same with and without it. May be given alone
                            (species B then shows all chromosomes).
    --visual_chr_b          Same for species B; may be given without --visual_chr_a.
    --size                  Point size in dotplot rendering (positive float, default = 0.0005)
    --output_dir            Output directory. If provided, write results directly in DIR.
                            Default: command-specific subfolder in current working directory

Conversion-like zone scan parameters:
    --min_shared_pairs      Minimum gene pairs between two chromosomes to infer a supported chromosome-pair projection
                            by collinear coverage (default = 5).
    --min_conv_pairs        Minimum gene pairs on a chromosome pair to scan it for conversion-like zones
                            (default = 10).
    --min_conv_run          Minimum length, in genes (the smaller of the distinct species_a and species_b
                            gene counts), of a run of signal-colour pairs reported as a candidate
                            conversion-like zone (integer >= 1, default = 5).
Usage:
    PhyloTracer HaploFinder --input_GF_list gf.txt --input_imap gene2sps.imap --input_sps_tree sptree.nwk --species_a ARD --species_b ARH --species_a_gff ARD.gff --species_b_gff ARH.gff --species_a_lens ARD.lens --species_b_lens ARH.lens

Output files:
    haplofinder_output.tsv    17-column unified table including raw pair color,
                               projection color/type, inferred exchange direction,
                               subgenome labels, and candidate conversion-like zone annotations
    haplofinder_pairs_dotplot.pdf   Vector dotplot of GD pairs
    haplofinder_pairs_dotplot.png   Raster dotplot of GD pairs

    When --input_fasta is provided, additionally:
      split_assignment.tsv        Per-gene subgenome assignments
      split_subgenome_A.fasta     Subgenome-A FASTA sequences
      split_subgenome_B.fasta     Subgenome-B FASTA sequences
      split_summary.txt           Partitioning statistics

Bundled HaploFinder example data live under `example_data/17_Haplofinder/`.
```

---
## Bug Reports

You can report bugs or request features through our [GitHub Issues page](https://github.com/YiyongZhao/PhyloTracer/issues). If you have any questions, suggestions, or issues, please do not hesitate to contact us.

## Contributing

If you're interested in contributing code or reporting bugs, we welcome your ideas and contributions to improve PhyloTracer! Please read [CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md).

## Version History

See [CHANGELOG.md](CHANGELOG.md) for changes between versions.

## License

PhyloTracer is licensed under the [MIT LICENSE](LICENSE).
