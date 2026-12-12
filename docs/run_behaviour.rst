.. _RunBehaviour:

Input checks, skipped trees, exit codes and run records
=======================================================

Version
-------

``PhyloTracer --version`` prints one line, for example ``PhyloTracer 1.1.0``.

Checks before a run starts
--------------------------

Every command first checks its inputs. A problem in a file that all gene trees
share stops the run before anything is written, with one message that names the
option, the file and the line:

- an input file is missing or empty;
- a line of the gene-tree list or of the gene-to-species map does not have two columns;
- a family ID is listed twice in the gene-tree list (both lines are named);
- a gene is mapped to two different species;
- a gene of a listed gene tree is not in the gene-to-species map (every command
  that reads a gene-tree list and a map, ``Ortho_Retriever`` included). All trees
  are checked first; the message names the number of affected trees, the first
  10 trees and genes, and a file in the temporary directory that lists every tree
  and gene. A species is never guessed from a gene name. With
  ``--skip_trees_with_unmapped_genes`` these trees are skipped instead, listed in
  ``skipped_trees.tsv``, and a warning at the start and at the end of the run
  gives their number;
- the species tree cannot be read, names a species twice, or shares no species with the map;
- the species tree is not strictly bifurcating and the command reconciles gene
  trees with it (``Phylo_Rooter``, ``OrthoFilter_Mono``, ``GD_Detector``,
  ``GD_Loss_Tracker``, ``Hybrid_Tracer``, ``HaploFinder``, ``Tree_Visualizer
  --visual_gd``). ``Tree_Comparator`` and the other visualizers accept
  polytomies;
- a species is named ``S`` followed by a number (``S1``, ``S12``) and the command
  is one of those listed above (``Tree_Visualizer`` with or without
  ``--visual_gd``): they name the internal nodes of the species tree ``S0``,
  ``S1``, ... and would confuse the two. Rename such species;
- an option value cannot be used (for example ``Tree_Comparator --mode 2`` without
  ``--input_sps_tree``, or ``GD_Detector --ils_check`` with ``--gdtype_mode strict``).

Skipped trees
-------------

A problem of a single gene tree does not stop the run. The tree is skipped, the
other trees are processed, and the tree is listed in ``skipped_trees.tsv`` in the
output directory (columns ``tree_id``, ``tree_path``, ``stage``, ``category``,
``reason``). The file is written by every run that takes a gene-tree list and
holds only the header when nothing was skipped. The run ends with one summary
line, for example ``Skipped trees: 2 of 40 listed gene trees were skipped
(tree_file_missing: 1, unrooted_gene_tree: 1); reasons are in ...`` (or
``Skipped trees: 0 of 40 listed gene trees.``), and ``run_info.json`` holds the
same counts (``n_trees_skipped_by_category``). A tree is skipped when its file is missing,
empty or not Newick, when a gene appears twice, when one of its species is not
in the species tree (commands that reconcile with the species tree), when the
command cannot use it (for example an unrooted tree in ``GD_Detector``), when an
error occurs while it is processed, and, only with
``--skip_trees_with_unmapped_genes``, when a gene is not in the gene-to-species
map. ``HaploFinder`` keeps its earlier behaviour for species that are not in the
species tree (warning; trees are kept). Lines starting with ``#`` in the gene-tree list are ignored.

The categories ``tree_file_missing``, ``tree_file_empty``, ``not_newick``,
``unnamed_leaf``, ``duplicate_gene``, ``unmapped_gene``,
``species_not_in_species_tree``, ``unrooted_gene_tree``,
``polytomy_in_gene_tree``, ``no_branch_lengths`` (OrthoFilter_LB, a tree
without branch lengths), ``not_single_copy`` (TreeTopology_Summarizer, more than
one gene of a species) and ``single_species`` (TreeTopology_Summarizer, a tree
with one species; Ortho_Retriever, a tree with one gene) are expected problems of the input. The category
``unexpected_error`` is a tree whose processing raised an error that PhyloTracer
does not expect, most likely a bug or an input case it does not handle. Such a
tree is skipped and the other trees are processed and written as before, but
the exit code is then 1 and the last error message names the trees. Give
``--skip_trees_with_errors`` to accept these skips (exit code 0). The option
exists for the commands that isolate the work of each tree
(``PhyloTree_CollapseExpand``, ``PhyloSupport_Scaler``,
``BranchLength_NumericConverter``, ``Phylo_Rooter``, ``Tree_Comparator``,
``OrthoFilter_LB``, ``OrthoFilter_Mono``, ``GD_Detector``,
``GD_Loss_Tracker``); in the other commands an error stops the run. A non-zero
exit code is the default because a pipeline should not treat a programming
error as a normal skip, and it costs nothing: the outputs of the other trees are
the same with or without the option.

Exit codes
----------

- ``0``: the run finished. Trees may have been skipped: check ``skipped_trees.tsv``.
- ``1``: the run failed, none of the listed gene trees could be processed, or a
  tree failed with an unexpected error (category ``unexpected_error``; the other
  outputs are written) and ``--skip_trees_with_errors`` was not given.
- ``2``: an input or an option was refused. Nothing was written.

Run record
----------

Every run that passes the input checks writes ``run_info.json`` into its output
directory (``<PDF>.run_info.json`` when ``GD_Visualizer`` or ``GD_Loss_Visualizer`` is run
with the deprecated ``--output PDF``):
PhyloTracer version, git commit of the source tree if it is a git checkout, the
full command line, working and output directory, start and end time, status and
exit code, number of listed and skipped trees (also per category), Python version, platform,
versions of the installed dependencies, and the SHA-256 of every input file,
including every file named in a gene-tree or alignment list. A second run into
the same output directory replaces the file.

Several processes
-----------------

``Phylo_Rooter``, ``Tree_Comparator``, ``PhyloTree_CollapseExpand``,
``PhyloSupport_Scaler``, ``BranchLength_NumericConverter``, ``OrthoFilter_LB``,
``OrthoFilter_Mono``, ``GD_Detector`` and ``GD_Loss_Tracker`` accept ``--threads N``
(default 1). Each gene tree is processed independently and results are collected in
the order of the gene-tree list, so all output files are byte-identical for any ``N``.
``Tree_Visualizer --threads N`` draws trees in parallel, one file per tree. The other
commands run in one process.

Output directory
----------------

Each command writes into its own folder in the current directory (for example
``gd_detector/``; the names are given in :doc:`analyze`). ``--output_dir DIR`` writes
all files directly into ``DIR`` instead.
