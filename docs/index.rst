PhyloTracer
===========

**PhyloTracer** is a command-line toolkit for gene-family trees in comparative genomics. Its
commands root gene trees on the species tree, reformat and filter them, compare topologies, retrieve
single-copy orthologs, detect gene duplications and follow the loss of duplicated copies, summarize
HyDe tests on duplication-derived gene sets, compare gene pairs between a diploid and a polyploid
(HaploFinder), and draw the results.

Every command takes a list of gene trees, writes one output folder with a record of the run
(``run_info.json``) and a list of the trees it could not use (``skipped_trees.tsv``). Each section of
the module reference states what was tested and where a command is unreliable; read
:doc:`limitations` before interpreting results.

.. code-block:: bash

   pip install PhyloTracer
   PhyloTracer --help
   PhyloTracer GD_Detector --help

Documentation
-------------

.. toctree::
   :maxdepth: 2

   installation.rst
   input_files.rst
   run_behaviour.rst
   analyze.rst
   gd_loss_tracker.rst
   limitations.rst
   design_principles.rst
