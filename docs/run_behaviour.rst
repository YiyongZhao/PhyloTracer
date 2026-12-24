.. _RunBehaviour:

Input checks, skipped trees, exit codes and run records
=======================================================

Version
-------

Run ``PhyloTracer --version`` to check the active installation. This manual covers version |release|.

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
- a gene tree supplied to ``GD_Loss_Tracker`` has a root with other than two children.
  Check the family and file in the message and root the tree before rerunning.
  The skip options do not override this input requirement.
- an ``Ortho_Retriever`` gene tree has more than two children at the root after removal
  of single-child nodes. The message lists the affected families and files. Root the
  trees before rerunning, for example with ``Phylo_Rooter``. Skip options do not
  override this requirement.
- the species tree cannot be read, names a species twice, or shares no species with the map;
- the species tree is not strictly bifurcating and the command reconciles gene
  trees with it (``Phylo_Rooter``, ``OrthoFilter_Mono``, ``GD_Detector``,
  ``GD_Loss_Tracker``, ``Hybrid_Tracer``, ``HaploFinder``, ``Tree_Visualizer
  --visual_gd``). ``Tree_Comparator`` and the other visualizers accept
  polytomies;
- a species is named ``S`` followed by a number (``S1``, ``S12``) and the command
  is one of those listed above except ``Phylo_Rooter`` (``Tree_Visualizer`` with or without
  ``--visual_gd``): the numbered species tree (``numed_sptree.nwk``) and the node
  columns name internal nodes ``S0``, ``S1``, ..., and the two would be confused
  (Phylo_Rooter does not number the species tree and accepts them). Rename such species;
- an option value cannot be used (for example ``Tree_Comparator --mode 2`` without
  ``--input_sps_tree``, or ``GD_Detector --ils_check`` with ``--gdtype_mode strict``).

One warning at the start (the run continues) names species of the species tree
that are not in ``--input_imap``: no gene is assigned to them, which is often a
spelling difference. Input tables may carry a UTF-8 byte-order mark.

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
command cannot use it (for example an unrooted tree in ``GD_Detector``,
``OrthoFilter_LB`` or ``OrthoFilter_Mono``; root it first, e.g. with
``Phylo_Rooter``), when an
error occurs while it is processed, and, only with
``--skip_trees_with_unmapped_genes``, when a gene is not in the gene-to-species
map. ``HaploFinder`` warns about species outside the species tree and retains their trees. Lines starting with ``#`` in the gene-tree list are ignored.

The categories ``tree_file_missing``, ``tree_file_empty``, ``not_newick``,
``unnamed_leaf``, ``duplicate_gene``, ``unmapped_gene``,
``species_not_in_species_tree``, ``unrooted_gene_tree``,
``polytomy_in_gene_tree``, ``unary_node_in_gene_tree`` (HaploFinder, kept as a guard:
nodes with a single child are removed when a tree is read, so it does not
occur), ``no_branch_lengths`` (OrthoFilter_LB, a tree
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
PhyloTracer version, source fingerprint, Git revision when recorded at build time or available locally, the
full command line, working and output directory, start and end time, status and
exit code, number of listed and skipped trees (also per category), Python version, platform,
versions of the installed dependencies, and the SHA-256 of every input file,
including every file named in a gene-tree or alignment list. Choose a new or empty
folder for each run. A nonempty target or an output symlink is refused with
exit code 2. A previous run record remains unchanged. Keep redirected shell
logs outside the output directory.

Several processes
-----------------

``Phylo_Rooter``, ``Tree_Comparator``, ``PhyloTree_CollapseExpand``,
``PhyloSupport_Scaler``, ``BranchLength_NumericConverter``, ``OrthoFilter_LB``,
``OrthoFilter_Mono``, ``GD_Detector``, and ``GD_Loss_Tracker`` accept
``--threads N`` (default 1). Each gene tree is processed
independently and results are collected in a fixed order, so all output files are
byte-identical for any ``N``.
``Tree_Visualizer --threads N`` draws trees in parallel, one file per tree. The
integrated Hybrid_Tracer workflow also accepts ``--threads N`` for family
extraction and grouped tests. All batches use the same family
assignment and a single correction over planned directions. The other commands
run in one process.

Output directory
----------------

Each command writes into its own folder in the current directory (for example
``gd_detector/``; the names are given in :doc:`analyze`). ``--output_dir DIR`` writes
all files directly into ``DIR`` instead.

Row order
---------

Phylo_Rooter, Tree_Comparator, TreeTopology_Summarizer, GD_Detector,
GD_Loss_Tracker, Ortho_Retriever and Hybrid_Tracer process families in
lexicographic family-ID order. Minor ortholog groups of the same size are
ordered by their original genes. Filtered groups can leave gaps between
OG columns. Removed genes in OrthoFilter_LB are sorted within each pass.

The numbered tree remains the reference for local S and N labels. To
compare GD_Detector, GD_Loss_Tracker or Hybrid_Tracer runs, read
``duplication_ids.jsonl`` one line at a time. Use family and local_id
to identify the original row. The event_key hashes the family and the two
sorted daughter gene sets, ordered lexicographically, using SHA-256 on compact
UTF-8 JSON. Use copy_1 for the orientation of local gene copies.
In ``lineage_ids.json``, clade_key hashes the sorted descendant species
list. Check sides before comparing splits. The lineage_1 field orders
species lineages independently of gene copies. Stable GD types use this
species orientation. Changed membership can change the key.

Ordinary Hybrid_Tracer orders events by family and paired gene sets before
splitting each node into multiple batches. For these runs,
``hyde_batches.tsv`` maps one-based test and filtered data rows to the
node, batch and outgroup. The same family may occur in several batches.
Integrated runs keep entire families or linkage units together.

Integrated GD diagnostics
-------------------------

The integrated workflow writes two extra tables under ``details/``.
In ``gd_diagnostics.tsv``, count each family and event_key once. The three
rows describe alternative H lineages and repeat the event-wide counts.
They include rejected splits and non-GD splits without a shared species.
Blank depth indicates no overlap ancestor. The depth is the edge distance
from the target to the common ancestor of the shared species. Support
is on a percentage scale. Candidate coverage is H_shared divided by H_total,
including species absent from the family in the denominator.

The ordinary_failures field uses the shared Hybrid_Tracer GD defaults
(one shared species and unlimited depth). It excludes subsequent
node-wide filters. A blank count of used fragments means extraction was
skipped. A zero indicates that no fragment survived. Each usable quartet
must come from one resolved subtree with an external copy and complete sites.

In ``member_sensitivity.tsv``, the family partition stays fixed. Each omission
removes trios involving one species in any role. Holm correction is repeated on
the remaining directions. This exploratory summary does not change the main
test results. Singletons are never omitted.
