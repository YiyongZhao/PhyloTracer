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
  --visual_gd``). ``SpeciesCluster_Distance`` and the other visualizers accept
  polytomies;
- an option value cannot be used (for example ``--weights`` that do not sum to 1).

Skipped trees
-------------

A problem of a single gene tree does not stop the run. The tree is skipped, the
other trees are processed, and the tree is listed in ``skipped_trees.tsv`` in the
output directory (columns ``tree_id``, ``tree_path``, ``stage``, ``reason``). The
file is written by every run that takes a gene-tree list and holds only the
header when nothing was skipped. A tree is skipped when its file is missing,
empty or not Newick, when a gene appears twice, when one of its species is not
in the species tree (commands that reconcile with the species tree), when the
command cannot use it (for example an unrooted tree in ``GD_Detector``), when an
error occurs while it is processed, and, only with
``--skip_trees_with_unmapped_genes``, when a gene is not in the gene-to-species
map. ``HaploFinder`` keeps its earlier behaviour for species that are not in the
species tree (warning; trees are kept). Lines starting with ``#`` in the gene-tree list are ignored.

Exit codes
----------

- ``0``: the run finished. Trees may have been skipped: check ``skipped_trees.tsv``.
- ``1``: the run failed, or none of the listed gene trees could be processed.
- ``2``: an input or an option was refused. Nothing was written.

Run record
----------

Every run that passes the input checks writes ``run_info.json`` into its output
directory (``<output file>.run_info.json`` for ``SpeciesCluster_Distance``):
PhyloTracer version, git commit of the source tree if it is a git checkout, the
full command line, working and output directory, start and end time, status and
exit code, number of listed and skipped trees, Python version, platform,
versions of the installed dependencies, and the SHA-256 of every input file,
including every file named in a gene-tree or alignment list. A second run into
the same output directory replaces the file.

Several processes
-----------------

``Phylo_Rooter`` and ``GD_Detector`` accept ``--threads N``. Each gene tree is
processed independently and results are collected in the order of the gene-tree
list, so all output files are byte-identical for any ``N``.
