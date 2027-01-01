.. include:: links.rst

.. _Input_Files:

Input files
===========

Examples are in the supplied ``example_data/`` directory.

Two-column tables
-----------------

The gene-tree list, the gene-to-species map and the other ``.imap`` files below have exactly two
columns, separated by a tab (a line without a tab is split on white space). Blank lines are
ignored, and lines starting with ``#`` in the gene-tree list. A line with fewer or more than two
columns or an empty column stops the run with a message that names the file and the line. Double
quotes are part of the text (``"OG4"`` is not ``OG4``). All tables may be saved as UTF-8 with a
byte-order mark (Excel "CSV UTF-8").

Gene-tree list (``--input_GF_list``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``family_ID<TAB>tree_path``, one gene tree (Newick) per line. A relative path is read relative to
the directory of the list file. Family IDs must be unique. Example:
``example_data/01_Phylo_Rooter/GF_ID2path.imap``.

.. code-block:: text

   OG0000622_254   ../30sp_100_strict/trees_raw/OG0000622_254.treefile
   OG0000629_253   ../30sp_100_strict/trees_raw/OG0000629_253.treefile

Only ``Hybrid_Tracer --hyde`` requires an alignment list (``--input_Seq_GF_list``) of the same form,
``family_ID<TAB>alignment_path``, with matching family IDs. Use unique whitespace-free FASTA IDs and equal-length DNA sequences. Missing family alignments are recorded in ``diagnostics/alignment_qc.tsv``.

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

``gene_ID<TAB>length`` (bp or amino acids; used only to break ties). Every gene of the gene trees
must be listed (a missing gene is an input error), and all lengths must be on one basis (all CDS
bp or all protein lengths).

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
  reconcile with the species tree, OrthoFilter_LB, OrthoFilter_Mono and Ortho_Retriever need rooted gene trees
  (root with Phylo_Rooter first). Phylo_Rooter's EBc score reads a missing branch length as 1, so
  give all trees of a run with lengths or all without. A node with one child is removed when the
  tree is read (its branch length is added to the child's, and its support too if the child has
  none). Gene IDs must not contain
  ``: ; ( ) , [ ] =`` or white space: ete3 writes them as ``_``, so the output trees would name
  other genes; such names stop the run.
- **Support labels** are numbers on internal nodes. IQ-TREE ``SH-aLRT/UFBoot`` double labels such as
  ``80/95`` give the first value (SH-aLRT) as the support; to use UFBoot, rewrite the labels or run
  IQ-TREE with one support type. A label such as ``Node4/100`` is read as a node name (no support).
  Not supported: BEAST/MrBayes ``[&...]`` annotations and ASTRAL ``-t 2`` quoted annotations; such
  trees are skipped as ``not_newick``. Strip annotations first (e.g. keep only the posterior or local
  PP as plain labels).
- **Species tree** (``--input_sps_tree``): Newick, leaf names = species of the map. It must be
  strictly bifurcating for Phylo_Rooter, OrthoFilter_Mono, GD_Detector, GD_Loss_Tracker,
  Hybrid_Tracer, HaploFinder and ``Tree_Visualizer --visual_gd``; Tree_Comparator and the other
  visualizers accept polytomies. Branch lengths and internal labels are not used.

Heat-map matrix (``Tree_Visualizer --heatmap_matrix``)
------------------------------------------------------

A table with gene IDs as row names and one column per sample: tab-separated ``.txt`` or ``.tsv``,
``.csv``, ``.xls`` or ``.xlsx``. Values from 0 to 100 use bins of width ten. Negative values and values above 100
share one overflow colour. Missing cells are white. See
``example_data/09_Tree_Visualizer/heatmap_matrix.txt``.

.. list-table::
   :header-rows: 1
   :widths: 34 22 22 22

   * - gene
     - sample_A
     - sample_B
     - sample_C
   * - ACT_0000049
     - 63.943
     - 2.501
     - 27.503

Synteny files
-------------

PhyloTracer reads synteny but does not compute it. ``Ortho_Retriever --input_synteny_blocks``
(filtered with ``--synteny_threshold``, default 0.2) and ``HaploFinder --micro_synteny`` read gene
pairs from MCScanX ``.collinearity`` files (``0-  0:  gene1  gene2  evalue``; the e-value is the
score), JCVI ``.anchors`` files, WGDI collinearity rows (``gene1 order1 gene2 order2 ...``) or plain
two-column gene pairs (``gene1 gene2 [score]``). A row is read as WGDI when it has four or more
columns and columns 2 and 4 are integers (``837463 1 841205 3 1`` is the pair 837463-841205;
``101 205 0.9`` is the pair 101-205 with score 0.9). Lines
starting with ``#`` are skipped; a pair listed twice with different scores gives a warning (the
last score is used). Gene IDs must be those of the gene trees; Ortho_Retriever warns when none of
the genes of a synteny file is in ``--input_imap``. For Ortho_Retriever the input may also be a directory of
``SpeciesA.SpeciesB.anchors`` files, one per species pair. Example:
``example_data/14_Ortho_Retriever/collinearity`` (WGDI style).

One recipe per species pair, with MCScanX (BLASTP on proteins works the same way):

.. code-block:: bash

   makeblastdb -in B.cds.fa -dbtype nucl -out B_db
   blastn -task megablast -query A.cds.fa -db B_db -evalue 1e-10 -max_target_seqs 5 -outfmt 6 > AB.blast
   cat A.gff B.gff > AB.gff   # 4 columns: chromosome with a species prefix (aa01, bb01), gene, start, end
   MCScanX AB                 # reads AB.blast and AB.gff, writes AB.collinearity

These BLAST settings were used for the peanut microsynteny figures. Alternative: JCVI
(``python -m jcvi.compara.catalog ortholog A B --no_strip_names`` from ``A.bed``/``A.cds`` and
``B.bed``/``B.cds``) writes ``A.B.anchors``.

HaploFinder gene positions and chromosome tables
------------------------------------------------

- ``--species_a_gff`` / ``--species_b_gff``: a WGDI-style gene table, not raw GFF3: six tab-separated
  columns ``chromosome``, ``gene_ID``, ``start``, ``end``, ``strand``, ``gene order on the
  chromosome``. Gene IDs must match the gene trees; tree genes missing from the table are written
  with chromosome ``.`` and are not projected or drawn (one warning gives their number and up to 5
  IDs). An end before the start stops the run.
- ``--species_a_lens`` / ``--species_b_lens``: WGDI lens, ``chromosome<TAB>number of genes``. A gene
  order larger than its chromosome's number of genes stops the run (lens of another assembly).
- Every line is checked: six non-empty columns, integer start and end, a numeric gene order and one
  set of values per gene; in a lens file a positive number per chromosome and each chromosome once.
  A malformed line stops the run before the gene-tree step (exit code 2, file and line named).
  ``--visual_chr_a`` / ``--visual_chr_b``: one chromosome per line; lines starting with ``#`` are
  ignored; a line with a tab or a list without names is refused.
- ``--micro_parent2_gff``: the same six-column table for the second parent of the microsynteny plot;
  no lens file is needed.
- The strand column must be ``+`` or ``-`` (the microsynteny plot colours genes by it; other values
  are drawn mid grey).

One row in the gene table and its matching lens entry follow. Keep these
records in separate tab-delimited files.

.. code-block:: text

   chr01   arharahy.Tifrunner.gnm1.Arahy.01g00001   20298   26071   +   1

.. code-block:: text

   chr01   3418

Example: ``example_data/17_Haplofinder/arh.gff``, ``arh.lens``. Only chromosomes listed in the lens
file are analysed and drawn: a chromosome missing from it gets projection ``.`` and is not scanned
for conversion-like zones (a lens file may leave out unplaced scaffolds on purpose).

Outgroup list (``Phylo_Rooter --outgroup``)
-------------------------------------------

One species per line (names as in ``--input_imap``); blank lines and lines starting with ``#`` are
ignored, and a line with a tab stops the run. The species should form one side of the species-tree
root (all species of one or more clades whose parent is the root). Other species are accepted with a
warning: the trees are rooted on them, against the species tree.
