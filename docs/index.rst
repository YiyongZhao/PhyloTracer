PhyloTracer user manual
=======================

**PhyloTracer** maps the evolutionary history of gene families from trees,
sequence alignments and genome annotations. The 17 commands can run independently.
Use the same gene and family identifiers throughout a study to trace results
back to their inputs.

.. only:: html

   .. note::

      This manual describes PhyloTracer |release|. Check the installed version
      with ``PhyloTracer --version`` before reproducing an analysis.

Getting started
---------------

#. Follow :doc:`installation` to set up Python 3.12 and optional visualization tools.
#. Start with :doc:`workflows`. The examples include the expected output and checks
   to make before interpreting results.
#. Prepare your own data with :doc:`input_files`. See :doc:`run_behaviour` for
   skipped families, record keeping and exit codes.

Choose a command
----------------

.. list-table::
   :header-rows: 1
   :widths: 36 64

   * - Task
     - Commands
   * - Root and compare gene trees
     - Phylo_Rooter, Tree_Comparator
   * - Standardize trees and numeric formats
     - PhyloTree_CollapseExpand, PhyloSupport_Scaler, BranchLength_NumericConverter
   * - Inspect filtering and retrieve ortholog candidates
     - OrthoFilter_LB, OrthoFilter_Mono, Ortho_Retriever
   * - Summarize or annotate topologies
     - TreeTopology_Summarizer, Tree_Visualizer
   * - Locate duplications and trace copy states
     - GD_Detector, GD_Visualizer, GD_Loss_Tracker, GD_Loss_Visualizer
   * - Screen admixture signals and inspect chromosomal ancestry
     - Hybrid_Tracer, Hybrid_Visualizer, HaploFinder

Read :doc:`analyze` for the inputs, options and outputs of each command.
Consult :doc:`limitations` before interpreting a root, a duplication, a
missing copy or a candidate admixture signal.

.. toctree::
   :maxdepth: 2
   :caption: Using PhyloTracer

   installation
   workflows
   input_files
   run_behaviour.rst

.. toctree::
   :maxdepth: 2
   :caption: Reference

   analyze
   gd_loss_tracker
   limitations
   design_principles

The `project repository <https://github.com/YiyongZhao/PhyloTracer>`__ contains the source,
example inputs and citation metadata. Cite the exact version you used.
