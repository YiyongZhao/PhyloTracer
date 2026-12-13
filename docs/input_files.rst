.. include:: links.rst

.. _Input_Files:

Input files
===========

Examples of every file are in ``example_data/`` of the repository (`on GitHub
<https://github.com/YiyongZhao/PhyloTracer/tree/main/example_data/>`__).

Two-column tables
-----------------

The gene-tree list, the gene-to-species map and the other ``.imap`` files below have exactly two
columns, separated by a tab (a line without a tab is split on white space). Blank lines are
ignored, and lines starting with ``#`` in the gene-tree list. A line with fewer or more than two
columns or an empty column stops the run with a message that names the file and the line.

Gene-tree list (``--input_GF_list``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``family_ID<TAB>tree_path``, one gene tree (Newick) per line. A relative path is read relative to
the directory of the list file. Family IDs must be unique. Example:
``example_data/01_Phylo_Rooter/GF_ID2path.imap``.

.. code-block:: text

   OG0000622   OG0000622_254.nwk
   OG0000629   OG0000629_253.nwk

Hybrid_Tracer also takes an alignment list (``--input_Seq_GF_list``) of the same form,
``family_ID<TAB>alignment_path``, with the same family IDs.

Gene-to-species map (``--input_imap``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``gene_ID<TAB>species``. Every gene of every listed gene tree must be in it (see
:doc:`run_behaviour`); a gene mapped to two species stops the run. Species names must match the
species-tree leaves exactly. Species named ``S`` followed by a number (``S1``) are refused by the
commands that number the species tree.

.. code-block:: text

   ACT_0000049   ACT
   ACT_0000118   ACT

Gene lengths (``Ortho_Retriever --input_gene_length``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``gene_ID<TAB>length`` (bp or amino acids; used only to break ties).

Annotation maps (``Tree_Visualizer --gene_categories``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``gene_ID<TAB>label``, for example a family, order or clade per gene
(``example_data/09_Tree_Visualizer/Family.imap``, ``Order.imap``). Each file adds one coloured
column right of the tips, in the order given. An optional first line ``gene_id<TAB>Title`` sets the
column title. Gene IDs are matched exactly.

Lineage map (``OrthoFilter_Mono --input_taxa``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``gene_ID<TAB>lineage_label`` for every gene, for example
``example_data/07_OrthoFilter_Mono/Clade.imap``. Use lineages whose monophyly is well established.

Trees
-----

- **Gene trees**: Newick, one per file, leaf names = gene IDs. Support values on internal nodes
  (0-1 or 0-100) are optional; branch lengths are needed by OrthoFilter_LB. Commands that
  reconcile with the species tree need rooted gene trees (root on Phylo_Rooter first).
- **Species tree** (``--input_sps_tree``): Newick, leaf names = species of the map. It must be
  strictly bifurcating for Phylo_Rooter, OrthoFilter_Mono, GD_Detector, GD_Loss_Tracker,
  Hybrid_Tracer, HaploFinder and ``Tree_Visualizer --visual_gd``; Tree_Comparator and the other
  visualizers accept polytomies. Branch lengths and internal labels are not used.

Heat-map matrix (``Tree_Visualizer --heatmap_matrix``)
------------------------------------------------------

A table with gene IDs as row names and one column per sample: tab-separated ``.txt`` or ``.tsv``,
``.csv``, ``.xls`` or ``.xlsx``. Values are coloured in steps of 10 from 0 to 100 (values above 100
get the top colour); empty cells are white. Example:
``example_data/09_Tree_Visualizer/heatmap_matrix.txt``.

.. code-block:: text

   gene          sample_A   sample_B   sample_C
   ACT_0000049   63.943     2.501      27.503

Synteny files
-------------

``Ortho_Retriever --input_synteny_blocks`` and ``HaploFinder --micro_synteny`` read gene pairs
from MCScanX ``.collinearity`` files, JCVI ``.anchors`` files, WGDI collinearity blocks, or plain
two-column gene pairs (an optional third column is a score). For Ortho_Retriever the input may also
be a directory of ``SpeciesA.SpeciesB.anchors`` files. Example:
``example_data/14_Ortho_Retriever/collinearity`` (WGDI style).

HaploFinder gene positions and chromosome tables
------------------------------------------------

- ``--species_a_gff`` / ``--species_b_gff``: a WGDI-style gene table, not raw GFF3: six tab-separated
  columns ``chromosome``, ``gene_ID``, ``start``, ``end``, ``strand``, ``gene order on the
  chromosome``. Gene IDs must match the gene trees; tree genes missing from the table are written
  with chromosome ``.`` and are not projected or drawn (one warning gives their number and up to 5
  IDs). An end before the start stops the run.
- ``--species_a_lens`` / ``--species_b_lens``: WGDI lens, ``chromosome<TAB>number of genes``. A gene
  order larger than its chromosome's number of genes stops the run (lens of another assembly).

.. code-block:: text

   chr01   arharahy.Tifrunner.gnm1.Arahy.01g00001   20298   26071   +   1     (gene table)
   chr01   3418                                                             (lens)

Example: ``example_data/17_Haplofinder/arh.gff``, ``arh.lens``. Only chromosomes listed in the lens
file are drawn.

Outgroup list (``Phylo_Rooter --outgroup``)
-------------------------------------------

One species per line.
