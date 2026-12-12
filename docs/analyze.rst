.. include:: links.rst

.. _usage:

Usage
=====

This section provides detailed usage instructions for the various modules and features of **PhyloTracer**. Each command includes a description, required parameters, optional parameters (if any), and an example of how to use it.

Recommended workflow order for tree-processing modules is root-first:
``Phylo_Rooter -> PhyloTree_CollapseExpand -> PhyloSupport_Scaler -> BranchLength_NumericConverter -> downstream modules``.


1. PhyloTree_CollapseExpand
---------------------------

Description:
    To transform a phylogenetic tree in Newick format into a 'comb' structure based on a predefined support value threshold. With ``--revert`` the comb is then resolved into an arbitrary binary tree (inserted branches: length 0, support 0); this is not the original tree.

Required Parameters:
    - ``--input_GF_list``   File containing paths to gene tree files, one per line.

Optional Parameters:
    - ``--support_value``   Support cutoff in percent; nodes below it are collapsed (default is 50). Supports are read on each tree's own scale (0-1 or 0-100), a value strictly between 0 and 1 is a fraction, and the collapsed branch length is added to each child so root-to-tip distances are unchanged.
    - ``--revert``          After collapsing, resolve every polytomy into an arbitrary binary order (inserted branches: length 0, support 0). Does not restore the original topology or supports.
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - ``collapse_expand_tree/``  Directory containing the collapsed (or reverted) gene trees in Newick format.

Example:
    .. code-block:: bash

        PhyloTracer PhyloTree_CollapseExpand --input_GF_list GF_ID2path.imap


2. PhyloSupport_Scaler
-----------------------

Description:
    To recalibrate support value from bootstrap or posterior probability in a phylogenetic tree, scaling them between [0,1] and [1,100] ranges for computational compatibility, and vice versa to meet various analytical needs.

Required Parameters:
    - ``--input_GF_list``   File containing paths to gene tree files, one per line.
    - ``--scale_to``        Specify '1' to scale support values from 1-100 to 0-1, or '100' to scale from 0-1 to 1-100.

Optional Parameters:
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - ``support_scaler_tree/``  Directory containing gene trees with rescaled support values.

Example:
    .. code-block:: bash

        PhyloTracer PhyloSupport_Scaler --input_GF_list GF_ID2path.imap --scale_to 100


3. BranchLength_NumericConverter
---------------------------------

Description:
    To convert branch length values of a phylogenetic tree from string to numerical format.

Required Parameters:
    - ``--input_GF_list``   File containing paths to gene tree files, one per line.

Optional Parameters:
    - ``--decimal_place``   Specify the number of decimal places for branch lengths (default is 10).

Example:
    .. code-block:: bash

        PhyloTracer BranchLength_NumericConverter --input_GF_list GF_ID2path.imap


4. Phylo_Rooter
---------------

Description:
    Roots gene trees using a six-metric composite scoring framework guided by the species tree.
    All six metrics are normalized to [0, 1] (higher = better) via direction-aware min-max
    normalization before weighting, ensuring each metric contributes according to its assigned
    weight regardless of raw scale.

    Scoring metrics (all mapped to higher-is-better after normalization):

    - ``OD`` (Outgroup Depth, *lower raw value = better*): topological distance from species-tree
      root to the mapped outgroup clade. A smaller value means a more basal outgroup placement.
    - ``BLV`` (Branch Length Variance, *lower = better*): absolute difference in tip-to-root
      branch-length variance between the two root child-clades. Smaller values indicate more
      balanced, clock-like branch lengths after rooting.
    - ``GD`` (Gene Duplication count, *lower = better*): number of GD events inferred under the
      candidate root. Parsimony favours fewer duplications.
    - ``SO`` (Species Overlap at largest GD node, *higher = better*): Jaccard overlap of species
      sets in the two child-clades of the largest GD node. High overlap indicates a true
      duplication rather than a rooting artefact.
    - ``GDC`` (GD Consistency, *higher = better*): mean of (size_symmetry x Jaccard) across all
      GD nodes. Measures how consistently the GD nodes are biologically coherent.
    - ``RF`` (*lower = better*): normalized species-cluster distance between the rooted gene
      tree and the species tree (see SpeciesCluster_Distance). Measures topological concordance.

Candidate generation and selection:
    The input tree is first unrooted (the two root branches are merged into one
    edge) and midpoint-rooted, so the result depends only on the unrooted input,
    not on where the input file happens to be rooted. Each candidate rooting is
    reconciled with the species tree before it is scored. Because criteria are
    scaled to 0-1 within each tree, exact ties are common; scores within 1e-9 of
    the best are treated as tied and resolved by candidate source (outgroup,
    duplication node, MAD, MinVar) and then by leaf names.

Required Parameters:
    - ``--input_GF_list``       Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree per line.
    - ``--input_imap``          Two-column mapping file (gene_id<TAB>species_name).
    - ``--input_sps_tree``      Species tree file in Newick format.

Optional Parameters:
    - ``--weights OD BLV GD SO GDC RF``
                                Six space-separated float weights applied when
                                in the fixed order OD BLV GD SO GDC RF; must sum to 1.0.
                                Default: ``0.30 0.10 0.30 0.10 0.10 0.10``.
    - ``--threads``             Number of worker processes (default: 1). The output is byte-identical for any value.
    - ``--output_dir``          Output directory (default: current working directory).

Output:
    - ``rooted_trees/``         Directory of rooted gene trees in Newick format.
    - ``stat_matrix.csv``       Per-tree scoring table with columns:
                                Tree, score, deep (OD), var (BLV), GD, species_overlap (SO),
                                gd_consistency (GDC), RF (species-cluster distance).

Caveats:
    Trees without branch lengths: ete3 reads every branch as length 1, so BLV and
    the MAD/MinVar candidates would measure node counts. For such a tree BLV is left
    out of the score (the other weights are renormalized) and no MAD/MinVar candidate
    roots are added. Polytomies
    left in the rooted tree are resolved arbitrarily before scoring and in the
    written tree (inserted splits: support 0, length 0). A warning gives the number
    of trees of each kind.

Example:
    .. code-block:: bash

        PhyloTracer Phylo_Rooter --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk


5. SpeciesCluster_Distance
--------------------------

Description:
    To compute a normalized species-cluster distance between gene trees (or a gene
    tree and the species tree). Every internal node of a tree defines the set of
    species below it; clusters found in only one of the two trees are counted and
    divided by the number of clusters in both trees (rooted comparison, restricted
    to shared species). Clusters made of copies of a single species, e.g.
    ``(A_1,A_2)``, are not species-level topology and are not counted, so
    in-paralogs do not count as conflict. It is a rooted Robinson-Foulds-type cluster
    distance on species sets, not the MulRF distance. Earlier versions called the
    command ``MulRF_Distance``; that name still runs as a deprecated alias (it logs a
    warning and writes the old column names ``mulrf_distance``,
    ``maximum_possible_mulrf_distance``, ``normalized_mulrf_distance``; same numbers).
    Supports two modes:

    - **Mode 1** – Gene Tree vs Gene Tree: pairwise comparisons within one gene family list (self-comparisons excluded).
    - **Mode 2** – Gene Tree vs Species Tree: each gene tree is compared against a reference species tree.

    This is a topology-distance metric (not a sequence/genetic distance). Practical uses include quantifying gene-tree/species-tree discordance, comparing evolutionary pattern similarity among gene families, and supporting rooting decisions in Phylo_Rooter.

Required Parameters:
    - ``--mode``            Comparison mode: ``1`` = Gene Tree vs Gene Tree, ``2`` = Gene Tree vs Species Tree.
    - ``--input_GF_list``   Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line.
    - ``--input_imap``      Two-column mapping file (gene_id<TAB>species_name).

Optional Parameters:
    - ``--input_sps_tree``  Species tree file in Newick format (required when ``--mode 2``).
    - ``--output``          Output TSV filename (default: ``species_cluster_distance.tsv``).

Output:
    A tab-separated file (``species_cluster_distance.tsv``) with columns:

    - ``tre_id_1``, ``tre_id_2`` – tree identifiers for the compared pair.
    - ``gene_tree_1_leaf_count``, ``gene_tree_2_leaf_count`` – leaf counts.
    - ``gene_tree_1_species_count``, ``gene_tree_2_species_count`` – species counts.
    - ``shared_species_count`` – number of shared species between the two trees.
    - ``species_cluster_distance`` – number of species clusters found in only one of the two trees.
    - ``maximum_possible_species_cluster_distance`` – number of species clusters in both trees together.
    - ``normalized_species_cluster_distance`` – ``species_cluster_distance / maximum_possible_species_cluster_distance``.
    - ``shared_species_cluster_count`` – species clusters found in both trees.
    - ``gene_tree_1_only_species_cluster_count``, ``gene_tree_2_only_species_cluster_count`` – species clusters found in only one tree
      (the deprecated command ``MulRF_Distance`` writes these columns under their 1.0 names ``*_bipartition_count``).

Example:
    .. code-block:: bash

        PhyloTracer SpeciesCluster_Distance --mode 1 --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap


6. OrthoFilter_LB
-----------------

Description:
    To prune phylogenomic noises from both single-copy and multi-copy gene family trees by removing the tips with long branch length.

Required Parameters:
    - ``--input_GF_list``           File containing paths to gene tree files, one per line.
    - ``--input_imap``              File with species classification information corresponding to genes.
    - ``--rrbr_cutoff``  RRBR cutoff based on root-to-tip distance (default is 5).
    - ``--srbr_cutoff``  SRBR cutoff based on sister-relative branch ratio (default is 2.5).

Optional Parameters:
    - ``--lb_mode``                 Long-branch decision mode: ``or`` (remove when RRBR OR SRBR exceeds cutoff) or ``and`` (remove only when both exceed cutoff). Default is ``or``.
    - ``--visual``                  Visualize the results of gene family trees before and after removing long branches.
    - ``--output_dir``              Output directory (default: current working directory).

Output:
    - ``orthofilter_lb/pruned_tree/``   Directory containing pruned gene trees.
    - ``orthofilter_lb/delete_gene/``    Directory containing lists of removed genes per family.

Example:
    .. code-block:: bash

        PhyloTracer OrthoFilter_LB --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --rrbr_cutoff 5 --srbr_cutoff 2.5


7. OrthoFilter_Mono
-------------------

Description:
    To prune phylogenomic noise from both single-copy and multi-copy gene family trees. It removes outliers and paralogs based on predefined taxonomic constraints (e.g., ensuring members from taxa such as families or orders form monophyletic groups). Caution: Groupings should be selected with care, prioritizing well-established relationships unless otherwise required for specific objectives.

Required Parameters:
    - ``--input_GF_list``           File containing paths to gene tree files, one per line.
    - ``--input_taxa``              Two-column mapping file (``gene_id<TAB>clade_or_lineage_label``), one row per gene, as in ``example_data/07_OrthoFilter_Mono/Clade.imap``.
    - ``--input_imap``              File with species classification information corresponding to genes.
    - ``--input_sps_tree``          Species tree file in Newick format.

Optional Parameters:
    - ``--purity_cutoff``           Target purity for dominant lineage (default is 0.95).
    - ``--max_remove_fraction``     (``--method purity`` only) Maximum fraction of tips removed, per dominant lineage and in total per tree over all pruning rounds (at least one tip; default is 0.5).
    - ``--visual``                  Visualize results before and after filtering.
    - ``--output_dir``              Output directory (default: current working directory).

Output:
    - ``orthofilter_mono/pruned_tree/``   Directory containing pruned gene trees.
    - ``orthofilter_mono/delete_gene/``    Directory containing lists of removed genes per family.

Example:
    .. code-block:: bash

        PhyloTracer OrthoFilter_Mono --input_GF_list GF_ID2path.imap --input_taxa Clade.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk


8. TreeTopology_Summarizer
---------------------------

Description:
    To enumerate and visualize the frequency of both absolute and relative topologies for single-copy gene trees or interested predefined clades.
    Absolute topologies are identical rooted topologies. Relative groups are formed greedily: trees are taken in a fixed order (more species first, then the topology string, then the tree ID); the first unassigned tree is the seed, and every unassigned tree with the same rooted topology as the seed on the species they share (Robinson-Foulds distance 0) joins its group. The groups do not depend on the order of the gene-tree list. On trees with the same species set they equal the absolute topologies; with partial trees, a tree compatible with several seeds joins the first one, so group sizes are a deterministic assignment, not topology frequencies. A single-copy tree whose root has more than two children is skipped and listed in ``skipped_trees.tsv``.

Required Parameters:
    - ``--input_GF_list``   Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree per line.
    - ``--input_imap``      Two-column mapping file (gene_id<TAB>species_name).

Optional Parameters:
    - ``--visual_top``      Number of top-ranked topologies to visualize (default is 10).
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - ``absolute_topology.txt``   Tab-delimited table listing each unique absolute topology, its number of trees and the tree IDs.
    - ``relative_topology.txt``   Tab-delimited table listing each relative group: the seed topology, the number of trees and the tree IDs.
    - Merged vector PDF files visualizing the top-ranked topologies.

Example:
    .. code-block:: bash

        PhyloTracer TreeTopology_Summarizer --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap


9. Tree_Visualizer
-------------------

Description:
    To mark tips of gene trees with provided tags, identify GD nodes, and integrate gene duplication results onto the species tree.

Required Parameters:
    - ``--input_GF_list``   File containing paths to gene tree files, one per line.
    - ``--input_imap``      File with species classification information corresponding to genes.

Optional Parameters:
    - ``--keep_branch``     Whether to preserve branch length information (``1`` = yes, ``0`` = no).
    - ``--tree_style``      Tree style (``r`` for rectangular, ``c`` for circular; default is ``r``).
    - ``--gene_categories`` One or more two-column files in format ``gene_id<TAB>category_label``; each file is one annotation layer (e.g., family/order/clade).
    - ``--input_sps_tree``  Species tree file in Newick format.
    - ``--heatmap_matrix``  Gene-associated numeric matrix file (recommended: .txt/.tsv tab-delimited; also supports .csv/.xls/.xlsx), genes as row index. Values should be in the range [0, 100]; normalize your data before input if needed.
    - ``--visual_gd``       Visualize GD nodes of gene family trees.
    - ``--gd_support``      Minimum support of a GD candidate node used by ``--visual_gd`` (range: 0-100, default is 50).
    - ``--subclade_support``  Minimum support required in GD child subclades used by ``--visual_gd`` (range: 0-100, default is 0).
    - ``--dup_species_proportion``  Minimum number of shared species divided by the number of species under the mapped species-tree node, used by ``--visual_gd`` (range: 0-1, default is 0).
    - ``--dup_species_num``  Minimum number of overlapping duplicated species under a GD node used by ``--visual_gd`` (default is 2).
    - ``--deepvar``         Maximum depth difference used by ``--visual_gd``, same meaning as in GD_Detector (default is 1).
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - Per-gene-family annotated tree PDFs with tip labels, category color strips, and optional heatmap columns.
    - If ``--visual_gd`` is set, GD nodes are highlighted on the gene tree figures.
    - If ``--input_sps_tree`` is provided, a species-tree PDF annotated with family-level GD counts.

Example:
    .. code-block:: bash

        PhyloTracer Tree_Visualizer --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap


10. GD_Detector
---------------

Description:
    To identify gene duplication events by reconciling gene trees with a species tree.

Required Parameters:
    - ``--input_GF_list``           File containing paths to gene tree files, one per line.
    - ``--input_imap``              File with species classification information corresponding to genes.
    - ``--gd_support``              GD node support (default is 50).
    - ``--subclade_support``        Subclade support of GD node (default is 0).
    - ``--dup_species_proportion``  Minimum number of shared species divided by the number of species under the mapped species-tree node (default is 0).
    - ``--dup_species_num``         Minimum number of overlapping duplicated species under a GD node (default is 2).
    - ``--input_sps_tree``          Species tree file in Newick format.
    - ``--deepvar``                 Maximum depth difference between the mapped species-tree node and the LCA of the species in both child clades (default is 1; see Detection limits).

Optional Parameters:
    - ``--gdtype_mode``             GD type assignment mode: ``relaxed`` (default) or ``strict`` (see GD types below).
    - ``--threads``                 Number of worker processes (default: 1). The output is byte-identical for any value.
    - ``--output_dir``              Output directory (default: current working directory).

Support values:
    The support scale is decided once per gene tree: if any non-root internal
    node has a value above 1 the tree is read on a 0-100 scale (bootstrap,
    UFBoot), otherwise on a 0-1 scale (posterior probabilities); a tree without
    support labels is treated as fully supported. ``--gd_support`` and
    ``--subclade_support`` are percentages; a value strictly between 0 and 1
    (e.g. 0.5) is read as a fraction (50). The support of a GD at the root is the
    support of the rooted edge (stored on both root children after rerooting),
    not ete3's default root value 1.0; leaves count as 100 %. The ``gd_support``
    output column reports this value on the tree's own scale. GD_Loss_Tracker
    and Tree_Visualizer ``--visual_gd`` use the same rule.

Detection limits:
    A gene-tree node is called a duplication when its two child clades share
    species (species-overlap rule). This is not a full duplication-loss
    reconciliation and it misses duplications in three situations. (1)
    Complementary loss: if every species kept only one of the two copies, the
    child clades share no species and the duplication is never detected. (2) Few
    species with both copies: fewer than ``--dup_species_num`` species (default 2)
    in both child clades, which includes every species-specific duplication with
    the default. (3) Ladder-like loss: the last common ancestor of the species
    that kept both copies lies more than ``--deepvar`` levels (default 1) below
    the species-tree node to which the clade maps. Duplication counts are lower
    bounds under these rules and depend on the thresholds; report them together.

GD types:
    For each GD, A and B are the two child lineages of the mapped species-tree
    node. In relaxed mode a lineage is covered by a GD copy when the copy contains
    at least one species of that lineage. Strict mode additionally requires the
    covered species to reach the lineage: their species-tree LCA may lie at most
    ``--deepvar`` nodes below the lineage node. Without gene loss both modes agree.
    Types are ``AABB`` (both lineages carry both copies), ``AXBB`` (lineage A
    carries only one copy), ``AABX`` (lineage B carries only one copy) and
    ``Complex``. As in Tree2GD, A is the child written first in the species-tree
    Newick, so AXBB and AABX swap when the species tree is written the other way
    round; ``single_copy_lineage`` names the lineage that kept one copy (a
    species, or its node label ``S#`` in ``numed_sptree.nwk`` of the same run). The
    lineage does not depend on that order; its ``S#`` label does, because nodes are
    numbered as the species tree is written. Compare AXBB and AABX totals across
    nodes only with this in mind. ``gd_node`` gives the gene-tree
    node (N#); ``Tree ID`` + ``gd_node`` identifies a GD in GD_Detector and
    GD_Loss_Tracker outputs alike.

Output:
    - ``gd_result_relaxed.txt`` (or ``gd_result_strict.txt``)  Tab-delimited GD event table.
    - ``gd_type_relaxed.tsv`` (or ``gd_type_strict.tsv``)      GD counts per species-tree node:
      ``GD`` (GD events), ``NUM`` (gene-tree clades mapped to the node; nested clades with the same
      mapping count once), ``GD_ratio`` (GD / NUM, GD events per mapped clade; can exceed 100 % when
      duplications are nested), ``GD_clades`` (mapped clades holding at least one GD event),
      ``GD_clade_ratio`` (GD_clades / NUM, the share of mapped clades with a duplication; at most
      100 %, the measure used to place WGDs, e.g. MAPS, Li et al. 2015) and the counts of each GD type.
    - ``numed_sptree.nwk``                                       Numbered species tree for use with GD_Visualizer.

Example:
    .. code-block:: bash

        PhyloTracer GD_Detector --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk --gd_support 50 --subclade_support 50 --dup_species_proportion 0 --dup_species_num 2 --deepvar 1


11. GD_Visualizer
------------------

Description:
    To visualize gene duplication detection results and integrate findings onto the species tree.

Required Parameters:
    - ``--input_sps_tree``  A numbered species tree file in Newick format (use ``numed_sptree.nwk`` from GD_Detector).
    - ``--gd_result``       Result file from GD_Detector.
    - ``--input_imap``      File with species classification information corresponding to genes.

Optional Parameters:
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - Species tree PDF(s) annotated with GD event counts on each node/branch.

Example:
    .. code-block:: bash

        PhyloTracer GD_Visualizer --input_sps_tree numed_sptree.nwk --gd_result gd_result_relaxed.txt --input_imap gene2sps.imap


12. GD_Loss_Tracker
--------------------

Trace inferred lineage states and loss transitions after duplication.
See :doc:`gd_loss_tracker` for full parameter descriptions, examples, output definitions,
and the Chinese translation.

Required parameters:
    - ``--input_GF_list``: tab-delimited ``GF_ID<TAB>gene_tree_path`` mapping.
    - ``--input_sps_tree``: species tree in Newick format.
    - ``--input_imap``: two-column ``gene_id<TAB>species_name`` mapping.

Key options:
    - ``--gd_node SP1,SP2`` selects GDs born exactly at the two species' MRCA.
      Repeat for several origins. ``--mrca_node`` remains a legacy alias.
    - ``--node_count_mode parsimony`` (default) groups supported shared transitions
      and deduplicates Tree/GD/node/type in the node summary.
    - ``--node_count_mode accumulate`` counts every descendant-species path transition,
      including repeated ancestral steps, without changing numeric path states.
    - ``--output_dir DIR`` writes directly in DIR; otherwise a command-specific folder is used.

Outputs:
    - ``gd_loss.csv``: event/species records, inferred path states and loss patterns.
    - ``gd_loss_node_summary.tsv``: mode-specific loss-transition counts.
    - ``numed_sptree.nwk``: numbered species tree for interpreting node labels.


13. GD_Loss_Visualizer
-----------------------

Description:
    To visualize the summary of gene duplication loss events on the context of species tree.

Required Parameters:
    - ``--gd_loss_result``  CSV table generated by GD_Loss_Tracker (gd_loss.csv).
    - ``--input_sps_tree``  A numbered species tree file in Newick format (required for species tree layout).

Optional Parameters:
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - Species tree PDF annotated with per-node and per-tip loss counts (colored by loss category: 2-2, 2-1, 2-0).
    - Example outputs may be stored in paired ``parsimony/`` and
      ``accumulate/`` folders so each PDF stays next to the exact
      ``gd_loss.csv`` and ``gd_loss_node_summary.tsv`` used to render it.
    - Node-loss counts are read from ``gd_loss_node_summary.tsv`` in the same
      folder as ``gd_loss.csv``. Without it they are rebuilt from
      ``gd_loss_events.tsv`` of the same run (same counts, terminal branches
      included). Without both, parsimony counts fall back to the
      ``GD loss pattern`` column, which lists internal nodes only, so losses on
      terminal branches are not drawn (a warning is logged).

Example:
    .. code-block:: bash

        PhyloTracer GD_Loss_Visualizer --input_sps_tree numed_sptree.nwk --gd_loss_result gd_loss.csv


14. Ortho_Retriever
--------------------

Description:
    To infer single-copy putative orthologs by splitting paralogs from large-scale gene family trees for multiple species. Optional synteny support can be applied, and strict sister-clade outgroup genes can also be attached to the written trees.

Required Parameters:
    - ``--input_GF_list``       File containing paths to gene tree files, one per line.
    - ``--input_imap``          File with species classification information corresponding to genes.
    - ``--input_gene_length``   File with gene length information.

Optional Parameters:
    - ``--input_synteny_blocks``  Raw synteny file or directory of ``SpeciesA.SpeciesB.anchors`` files used to refine candidate ortholog sets. The optional third anchors column is the raw pair score.
    - ``--synteny_threshold``     Minimum supported fraction of all cross-species gene pairs in each candidate single-copy tree (0-1, default: 0.2; requires ``--input_synteny_blocks``). All missing gene pairs and missing species-pair files count as unmatched.
    - ``--add_outgroup``          Attach strict sister-clade outgroup genes to output trees. Outgroup species must not overlap with ingroup species and must be single-copy within the candidate sister clade.
    - ``--output_dir``          Output directory (default: current working directory).

Output:
    - ``ortho_retriever_summary.txt``  Summary of ortholog extraction results per gene family.
    - ``ortholog_trees.tsv``           Tab-delimited list of extracted single-copy ortholog subtrees.
    - ``ortholog_synteny_report.tsv``  Written only when ``--input_synteny_blocks`` is used; includes total, matched and unmatched pair counts, ``synteny_rate = matched_pairs / total_pairs``, the separate raw ``mean_matched_anchor_score``, threshold and filter result for each candidate subtree.
    - ``ortholog_outgroup_report.tsv`` Written only when ``--add_outgroup`` is used; records selected outgroup genes and whether each tree received a valid strict outgroup. Contains only its header when no trees pass filtering.

    For a synteny directory, queried anchors files are indexed on demand in a reusable SQLite database under ``${XDG_CACHE_HOME:-~/.cache}/phylotracer/synteny``. Files changed since the previous run are reindexed.

Example:
    .. code-block:: bash

        PhyloTracer Ortho_Retriever --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_gene_length gene2length.imap


15. Hybrid_Tracer
------------------

Description:
    To screen GD-derived gene sets with coalescent-based phylogenetic invariants (HyDe) on species-tree mapped GD nodes and summarize admixture-compatible triplets.

Required Parameters:
    - ``--input_GF_list``       File containing paths to gene tree files, one per line.
    - ``--input_Seq_GF_list``   File containing paths to sequence alignment files corresponding to the gene trees.
    - ``--input_imap``          File with species classification information corresponding to genes.
    - ``--input_sps_tree``      A species tree file in Newick format.

Optional Parameters:
    - ``--mrca_node``           Restrict Hybrid_Tracer to the MRCA of two species. Format: ``SpeciesA,SpeciesB`` (comma-separated, no space).
    - ``--outgroup_species``    Outgroup species for the GD node chosen with ``--mrca_node``; only its genes are used as outgroup genes. Requires ``--mrca_node`` (exit 2 without it).
    - ``--split_groups``        Number of partitions for HYDE batch processing (default is 1).
    - ``--output_dir``          Output directory (default: current working directory).

Output:
    - ``hyde_out.txt``            Full HyDe output table with columns: P1, Hybrid, P2, Zscore, Pvalue, Gamma, and site-pattern counts (AAAA, AAAB, AABA, AABB, AABC, ABAA, ABAB, ABAC, ABBA, BAAA, ABBC, CABC, BACA, BCAA, ABCD).
    - ``hyde_filtered_out.txt``   Tests rejected by the Benjamini-Hochberg procedure at a false discovery
      rate of 0.05 over all tests of the run (every GD node, ``--split_groups`` batch and outgroup species
      together), with |Z| not the sentinel 99999.9 and 0 < gamma < 1. The correction does not depend on
      the number of ``--split_groups`` batches (earlier versions: P < 0.05 / triples of the same HyDe run,
      a Bonferroni correction per HyDe run). ``hyde_out.txt`` keeps all raw P-values for another
      correction.

Example:
    .. code-block:: bash

        PhyloTracer Hybrid_Tracer --input_GF_list gf.txt --input_Seq_GF_list gf_aln.txt --input_sps_tree sptree.nwk --input_imap gene2sps.imap

    Outputs: ``hyde_out.txt``, ``hyde_filtered_out.txt``, and ``hyde_summary.txt``.

Interpretation:
    In a pre-registered simulation test (2026-12-10; 7 scenarios, 10 replicates each, 1,000 families,
    base condition; PhyloTracer commit 3dfdf4fd, phyde 1.0.2), Hybrid_Tracer made a call (a row of
    ``hyde_filtered_out.txt`` naming one of the two tested species as a hybrid of the two candidate
    parent lineages) in 22/50 = 0.44 (95 % interval 0.300-0.587) replicates without allopolyploid origin
    (autopolyploidy, a diploid with one or two ancestral WGDs, introgression into a diploid) and in
    17/20 = 0.85 (0.621-0.968) replicates with a true allopolyploid origin. Its output is a summary and
    visualisation of HyDe output on GD-derived gene sets, not evidence of hybrid origin on its own.
    Hybrid_Tracer has changed since that commit only in one import for Python 3.9.


16. Hybrid_Visualizer
----------------------

Description:
    To visualize HyDe-derived admixture summaries, highlighting gamma values and tested triplets on the species tree.

Required Parameters:
    - ``--hyde_out``        File containing the result of HyDe from Hybrid_Tracer.
    - ``--input_sps_tree``  A species tree file in Newick format.

Optional Parameters:
    - ``--node``            Node model, stack up all the heatmaps for each monophyletic clade respectively, only the squares in all heatmaps were light, the square after superimposition will be light.
    - ``--output_dir``      Output directory (default: current working directory).

Output:
    - Heatmap PDF(s) showing HyDe gamma summaries across species pairs, annotated on the species tree.

Example:
    .. code-block:: bash

        PhyloTracer Hybrid_Visualizer --hyde_out hyde_filtered_out.txt --input_sps_tree sptree.nwk

    Combined figure legend: red = focal hybrid/clade, blue = target internal node label in ``--node`` mode, yellow = γ values, white = tested HyDe combinations.


17. HaploFinder
----------------

Description:
   A unified pipeline that extracts GD-derived gene pairs from rooted gene
   family trees, preserves raw gene-tree pair colors, renders chromosome-level
   synteny dotplots using projection-aware colors, and detects local
   conversion-like zones via color-pattern scanning.

   When ``--parental_sps`` and ``--hyb_sps`` are provided, subgenome assignment
   (A/B/...) is performed inline using S-node sister-clade logic: for each
   hybrid-species gene, the algorithm walks upward to the nearest S (speciation)
   node and inspects the sister clade. If the sister clade contains exactly one
   parental species tag and no other hybrid genes, the gene is assigned the
   corresponding subgenome label (A, B, ...). Labels are derived from the sorted
   order of ``--parental_sps``. Optional ``--input_fasta`` triggers FASTA
   partitioning of the hybrid proteome into per-subgenome files.

Required Parameters:
    - ``--input_GF_list``   Tab-delimited mapping file (GF_ID<TAB>gene_tree_path).
    - ``--input_imap``      Two-column mapping file (gene_id<TAB>species_name).
    - ``--input_sps_tree``  Species tree file in Newick format.
    - ``--species_a``       Name of species A (typically the diploid/donor).
    - ``--species_b``       Name of species B (typically the polyploid/hybrid).
    - ``--species_a_gff``   Gene position table for species A in WGDI style: chromosome, gene ID, start, end, strand, gene order (6 tab-separated columns; not raw GFF3).
    - ``--species_b_gff``   Gene position table for species B in the same 6-column WGDI style.
    - ``--species_a_lens``  Chromosome file for species A: chromosome<TAB>number of genes (WGDI lens).
    - ``--species_b_lens``  Chromosome file for species B: chromosome<TAB>number of genes (WGDI lens).

Optional Parameters:
    - ``--gd_support``      Minimum support of GD nodes used for pair extraction
                            (range: 0-100, default is 50).
    - ``--pair_support``    Minimum support of ortholog/speciation pair nodes
                            (range: 0-100, default is 50).
    - ``--parental_sps``    Parental species names for subgenome assignment;
                            space-separated, quoted string (e.g., ``"ARD ARI"``).
                            Requires ``--hyb_sps``.
    - ``--hyb_sps``         Hybrid species name for subgenome assignment.
                            Requires ``--parental_sps``.
    - ``--input_fasta``     Input FASTA file (.fa/.fasta). If provided, triggers
                            per-subgenome FASTA partitioning using assignments
                            from ``haplofinder_output.tsv``.
    - ``--visual_chr_a``    Optional chromosome list file for species A visualization subset.
    - ``--visual_chr_b``    Optional chromosome list file for species B visualization subset.
    - ``--size``            Point size in dotplot rendering (positive float, default is 0.0005).
    - ``--output_dir``      Output directory (default: current working directory).

Gene conversion detection parameters:
    - ``--min_shared_pairs``  Minimum gene pairs required between two chromosomes
                              to infer a chromosome-pair projection by collinear
                              coverage (default is 5).
    - ``--min_conv_pairs``    Minimum gene pairs on a chromosome pair to attempt
                              gene conversion detection (default is 10).
Output:
    - ``haplofinder_output.tsv``  17-column unified table including raw pair color,
                                   projection color/type, inferred exchange direction,
                                   subgenome labels, and conversion-zone annotations.
    - ``haplofinder_pairs_dotplot.pdf``    Vector dotplot of GD pairs.
    - ``haplofinder_pairs_dotplot.png``    Raster dotplot of GD pairs.

    When ``--input_fasta`` is provided, additionally:
        - ``split_assignment.tsv``        Per-gene subgenome assignments.
        - ``split_subgenome_A.fasta``     Subgenome-A FASTA sequences.
        - ``split_subgenome_B.fasta``     Subgenome-B FASTA sequences.
        - ``split_summary.txt``           Partitioning statistics.

Example:
    .. code-block:: bash

        PhyloTracer HaploFinder --input_GF_list gf.txt --input_imap gene2sps.imap --input_sps_tree sptree.nwk --species_a ARD --species_b ARH --species_a_gff ARD.gff --species_b_gff ARH.gff --species_a_lens ARD.lens --species_b_lens ARH.lens


For additional modules and detailed usage examples, refer to the relevant sections in this documentation.
