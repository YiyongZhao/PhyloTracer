.. _workflows:

Four worked examples
====================

These examples illustrate the file handoffs and interpretation of a run.
They use subsets and examples shipped with the software. Counts on this page
are checks on those inputs only. They do not measure performance on independent data.

Start in the root directory of the source distribution from GitHub, with
PhyloTracer and the visualization dependencies installed as in :doc:`installation`.
Run the shell blocks in order within each example. Use a fresh directory if
you repeat an example. On a server without a display, first run
``export QT_QPA_PLATFORM=offscreen``.

.. contents:: Choose an analysis
   :local:
   :depth: 1

1. From gene trees to candidate orthologs
-----------------------------------------

**Question.** Which single-copy subtrees can be recovered from a set of
multicopy families? Root the trees together, then pass the resulting trees
and the original mapping to the retrieval command.

.. code-block:: bash

   ex=example_data/01_Phylo_Rooter
   PhyloTracer Phylo_Rooter \
     --input_GF_list "$ex/GF_ID2path.imap" \
     --input_imap "$ex/gene2sps.imap" \
     --input_sps_tree "$ex/sptree.nwk" \
     --output_dir study1/roots
   head -n 4 study1/roots/root_basis.tsv
   head -n 4 study1/roots/skipped_trees.tsv

The bundled example contains 100 families. Check the skip report and inspect
the ``root_method`` and ``score_gap`` columns of ``stat_matrix.csv``.
The reconciliation and clock weights depend on the set of families. Keep
the family IDs stable and root the entire collection in one run.

**Pass the rooted trees to the next command.** This example uses a fresh
output directory, so every Newick file there belongs to the current run.
Write paths relative to the new list in ``study1/``.

.. code-block:: bash

   python - <<'PY'
   from pathlib import Path
   work = Path("study1")
   trees = sorted((work / "roots").glob("*.nwk"))
   assert len(trees) == 100, "Check skipped_trees.tsv and your output path"
   with (work / "rooted.tsv").open("w", encoding="utf-8") as f:
       for tree in trees:
           print(tree.stem, tree.relative_to(work), sep="\t", file=f)
   PY
   PhyloTracer Ortho_Retriever \
     --input_GF_list study1/rooted.tsv \
     --input_imap example_data/01_Phylo_Rooter/gene2sps.imap \
     --input_gene_length example_data/14_Ortho_Retriever/gene2length.imap \
     --output_dir study1/orthologs
   head -n 5 study1/orthologs/ortho_retriever_summary.txt

**Read the result.** Use ``ortholog_trees.tsv`` to match an output group to
its original family. A single-copy subtree can still contain hidden paralogs.
Where available, use independently derived synteny anchors to investigate
ambiguous groups. Filtering on synteny and then using the same anchors to
validate the result would reuse evidence.

2. Duplications and losses on a species tree
--------------------------------------------

**Question.** Where do both sides of a gene-tree split retain the same
species? Which copy states are compatible with a subsequent loss?

This example uses the rooted families shipped with the detector. Keep the
same tree list, map, species tree and detection thresholds for both runs.
Here we set the child support threshold to 50 percent explicitly. Its default
is zero. The detector classifies events using the relaxed rule.

.. code-block:: bash

   ex=example_data/10_GD_Detector
   PhyloTracer GD_Detector \
     --input_GF_list "$ex/GF_ID2path.imap" \
     --input_imap "$ex/gene2sps.imap" \
     --input_sps_tree "$ex/sptree.nwk" \
     --gd_support 50 --subclade_support 50 --dup_species_num 2 --deepvar 1 \
     --gdtype_mode relaxed --output_dir study2/duplications
   PhyloTracer GD_Visualizer \
     --input_sps_tree study2/duplications/numed_sptree.nwk \
     --gd_result study2/duplications/gd_result_relaxed.txt \
     --input_imap "$ex/gene2sps.imap" \
     --output_dir study2/figure
   PhyloTracer GD_Loss_Tracker \
     --input_GF_list "$ex/GF_ID2path.imap" \
     --input_imap "$ex/gene2sps.imap" \
     --input_sps_tree "$ex/sptree.nwk" \
     --gd_support 50 --subclade_support 50 --dup_species_num 2 --deepvar 1 \
     --output_dir study2/losses
   head -n 3 study2/duplications/gd_type_relaxed.tsv
   head -n 3 study2/losses/gd_loss_node_summary.tsv

**Read the result.** Open ``study2/figure/gd_visualizer.png`` or edit ``study2/figure/gd_visualizer.svg``.
One duplication may generate many pair rows. Count
unique combinations of family ID and duplication node within a run.
Compare the two summaries on their numbered species trees. If you change
species-tree child order, check the constituent species before comparing
AXBB and AABX. A missing copy can represent biological loss, missing
sequence or annotation failure. See :doc:`gd_loss_tracker` for unobserved
species and parsimony assignments.

3. Reference discordance and recurrent topologies
-------------------------------------------------

**Question.** How different is each rooted gene tree from a reference?
Which species topologies recur in a separate collection of single-copy trees?

.. code-block:: bash

   ex=example_data/02_Tree_Comparator
   PhyloTracer Tree_Comparator --mode 2 --metric species_rf \
     --input_GF_list "$ex/GF_ID2path.imap" \
     --input_imap "$ex/gene2sps.imap" \
     --input_sps_tree "$ex/sptree.nwk" \
     --output_dir study3/distances
   head -n 3 study3/distances/tree_comparator_mode2.tsv
   ex=example_data/08_TreeTopology_Summarizer
   PhyloTracer TreeTopology_Summarizer \
     --input_GF_list "$ex/GF_ID2path.imap" \
     --input_imap "$ex/gene2sps.imap" \
     --output_dir study3/topologies
   head -n 3 study3/topologies/absolute_topology.txt

**Read the result.** Examine ``shared_species_count`` and
``maximum_distance`` before comparing normalized distances. Reference
agreement is sensitive to sampling and the choice of reference. Use
``--metric mulrf`` if copies must remain separate. In the single-copy
example, count identical observed topologies in ``absolute_topology.txt``.
Incomplete trees can fit several relative groups. The greedy grouping in
``relative_topology.txt`` reports one assignment among those possibilities.
With the tree rendering dependencies installed, the example writes ``merge_absolutely_top10``
and ``merge_relative_top10`` in ``study3/topologies/``, each as PNG and SVG.

4. Discover candidate parents and examine chromosomes
-----------------------------------------------------

The five peanut families illustrate insufficient evidence at default thresholds. The synthetic example lowers both counts to five to exercise the sequence path. Its repeated patterns test software behavior only.

.. code-block:: bash

   ex=example_data/15_Hybrid_Tracer
   PhyloTracer Hybrid_Tracer --input_GF_list "$ex/gf.txt" --input_imap "$ex/gene2sps.imap" \
     --input_sps_tree "$ex/sptree.nwk" --mrca_node ard,ari --target_species arh --output_dir demo/15
   cat demo/15/hybrid_summary.txt

.. code-block:: bash

   ex=example_data/15_Hybrid_Tracer/synthetic
   PhyloTracer Hybrid_Tracer --input_GF_list "$ex/gf.txt" --input_imap "$ex/imap.txt" \
     --input_sps_tree "$ex/sp.nwk" --mrca_node A,C --target_species B --hyde \
     --input_Seq_GF_list "$ex/seq.txt" --outgroup_species O --split_groups 5 \
     --min_classified 5 --min_pair 5 --visualize --output_dir demo/15-hyde

The ``--visualize`` option writes PNG and SVG pairs in ``demo/15-hyde/figures/``.
Read ``hybrid_summary.txt``, ``hybrid_results.tsv`` and ``Polyploid_type.txt`` first, then inspect ``topo_summary.tsv``, ``sister_pair_matrix.tsv``, ``per_unit_topologies.tsv`` and ``gd.gene_pairs.txt`` (keep ``numed_sptree.nwk`` and ``lineage_ids.json`` together for cross-run clade matching). A zero call (``NO_EXTANT_PARENT_ALLO_OR_AUTOPOLYPLOIDY``) means no extant sampled candidate parent and cannot distinguish autopolyploidy from allopolyploidy with unsampled/extinct parents. The two-parent case can enter HyDe, writing native 22-column ``hyde_out.txt`` and ``hyde_out.filtered.txt`` at the root while placing detailed Stage-2 and sensitivity tables in ``diagnostics/``. Use the target direction in the primary pooled arm and inspect family counts and warnings before interpreting it.

Project gene relationships onto chromosomes
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   ex=example_data/17_Haplofinder
   PhyloTracer HaploFinder \
     --input_GF_list "$ex/gf.txt" --input_imap "$ex/gene2sps.imap" \
     --input_sps_tree "$ex/sptree.nwk" --species_a ard --species_b arh \
     --species_a_gff "$ex/ard.gff" --species_b_gff "$ex/arh.gff" \
     --species_a_lens "$ex/ard.lens" --species_b_lens "$ex/arh.lens" \
     --gd_support 50 --pair_support 50 --output_dir study4/chromosomes
   head -n 4 study4/chromosomes/haplofinder_output.tsv

**Read the projection.** This example compares one diploid reference and
one polyploid. Look for the 501 reported pairs in the header and inspect
``haplofinder_pairs_dotplot.png`` / ``.svg``. A pair count can include several pairs
from one family. Candidate discordant segments need corroborating data
such as independent synteny anchors, copy-number estimates or read depth.

Before reporting results
------------------------

Record the software version, input set, exact command, number of usable
families and number of skipped trees. Retain ``run_info.json`` and the
per-family tables. Read :doc:`limitations` before interpreting simulations,
lineage-specific copy losses or a polyploid origin.
