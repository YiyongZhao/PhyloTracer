.. _usage:

Module reference
================

Each command has a worked example, an option table and a guide to interpreting
the output. For quantitative performance and failure cases see :doc:`limitations`.

**Running the examples.** Every command below runs from the root of a clone of the
repository (the bundled data are in ``example_data/``). Without a clone, download
``example_data/`` from GitHub with all of its subdirectories.
Both ``PhyloTracer`` and ``python -m phylotracer.Phylo_Tracer`` require those files for these examples. Paths inside a gene-tree list are read relative to the list file.

**Options shared by many commands.** They are described once in :doc:`run_behaviour`:

- ``--output_dir DIR``: write all outputs directly into ``DIR``. Without it, each command
  writes into its own folder in the current directory (named in each section below).
- ``--threads N``: worker processes for the per-tree work (default 1); use ``1`` for serial execution.
- ``--skip_trees_with_unmapped_genes``: skip, instead of refusing, gene trees with genes that
  are missing from ``--input_imap``.
- ``--skip_trees_with_errors``: exit code 0 instead of 1 when a tree failed with an
  unexpected error (the other trees are written either way).

Each section lists which of these the command accepts.

**Choose the input tree.** Check support and rooting before filtering. Keep
the original multi-copy families for duplication and hybridization analyses.
Removing all but one copy per species removes the overlap these analyses use.

Rooting and tree comparison
---------------------------

Phylo_Rooter
~~~~~~~~~~~~

**How the root is chosen**

1. Descend from the reference root to the first split represented on both
   sides in the family. Select the side with fewer reference species, taking
   the first child on a tie. A manual outgroup present in the family takes
   precedence. If none of its species occurs, ``manual_absent`` records the
   return to the reference rule.
2. A single-species tree keeps its root or receives a midpoint root. For two
   or three genes spanning multiple species, use the separating outgroup edge
   when available. Otherwise retain an existing root or use midpoint rooting.
3. In larger families, a clean split for the manual or root-level outgroup
   determines the root directly. With a fitted empirical Bayes model (EBc),
   score every edge in the other families, even when a deeper reference
   layer provides a clean split.
4. With fewer than 20 eligible training families or a nonbinary reference
   root, use a clean split for the selected outgroup if available. Otherwise
   apply the OrthoFinder outgroup rule and, if needed, minimize twice the
   duplication count plus the loss count.

**Scoring a candidate edge.** For edge *e*, let *R* be its reconciliation
log probability and *n* the tip count. Root-to-tip variance is quadratic in
the root position along an edge. The algorithm uses both endpoints and the
midpoint to reconstruct the quadratic and checks any interior minimum.
Write *V* for the minimum variance. The small constant keeps the logarithm
finite at zero.

.. image:: figures/method-root.svg
   :alt: The clock term is minus n over two times the natural log of the minimum variance plus ten to the power minus twelve. The edge score sums the weighted reconciliation and clock terms.
   :class: method-equation

EBc ranks edges by decreasing score rounded to nine decimals. For a tie,
compare the sorted original gene names on the side excluding the smallest
gene name. Training requires 4–300 genes per family and a clean split
at the species-tree root. Five pooled pseudo-observations stabilize branch-specific rate
estimates. Two training folds supply rates for each other. A conditional
logistic model fits nonnegative weights from the attachment edges of removed
outgroups. Fewer than ten usable attachment examples give weights of 1 for
reconciliation and 0 for the clock.

**Interpreting a small margin.** The difference between the two highest
scores is ``score_gap``, reported to six decimals. A competing edge within
10\ :sup:`−9` of the selected score sets ``ambiguous`` to 1. A displayed
zero gap alone does not establish a tie. In the simulated EBc subset, 48% of roots with a
gap below 0.5 were correct. Accuracy reached 95–100% for gaps of at least 2
in those runs. The fitted weights determine the scale. These values do not
calibrate new data. A clean outgroup split can also be misleading after an
ancient duplication followed by differential loss.

Include at least one outgroup species with genes in most families: families with outgroup genes
were rooted correctly more often (table 1 below).

**Input.** Gene-tree list, gene-to-species map, species tree (bifurcating). Gene trees may be
rooted or unrooted; only the unrooted topology and the branch lengths are used (branch lengths only by
the EBc score; give all trees of a run with lengths or all without). A tree without branch lengths is
read with length 1 on every branch, so its clock term measures node depth, not time; a run that mixes
trees with and without lengths gets a warning. Without branch lengths EBc roots are less accurate: on
seven cells of the WGD-simulation confirmation data (763 families rooted by EBc), 0.511 were rooted
correctly with all lengths removed against 0.780 with lengths; setting the clock weight to 0 gave 0.554
overall but changed single cells by -0.23 to +0.36, so it is not the default.

**Command.**

.. code-block:: bash

   PhyloTracer Phylo_Rooter \
     --input_GF_list example_data/01_Phylo_Rooter/GF_ID2path.imap \
     --input_imap example_data/01_Phylo_Rooter/gene2sps.imap \
     --input_sps_tree example_data/01_Phylo_Rooter/sptree.nwk

**Options.**

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list: ``family_ID<TAB>tree_path``.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map: ``gene_ID<TAB>species``.
   * - ``--input_sps_tree FILE``
     - required
     - Species tree (Newick, bifurcating).
   * - ``--outgroup FILE``
     - none
     - Outgroup species, one per line. Families containing any listed species use
       the supplied outgroup. Direct rooting requires a separating edge.
       A family with none of them uses its own outgroup layer
       (``outgroup_source`` = ``manual_absent``). They should be one side of the species-tree
       root; other species give a warning.

Also accepts ``--threads``, ``--output_dir`` (default ``rooted_trees/``),
``--skip_trees_with_unmapped_genes``, ``--skip_trees_with_errors``.

**Outputs** (in ``rooted_trees/``).

- ``<family_ID>.nwk``: the rooted tree. A polytomy left in the rooted tree is resolved
  arbitrarily (inserted splits: support 0, length 0; a warning gives the number of trees). An EBc
  root depends on the other trees of the run (rates and weights are learned from them; see
  :doc:`limitations`): root all families of a study in one run and keep the tree IDs.
- ``stat_matrix.csv``: one row per input tree, sorted by tree ID. ``Tree`` (tree ID followed
  by ``_1``), ``root_method`` (``outgroup``, ``ebc``, ``outgroup_rule``, ``duplication_loss``,
  ``kept_input_root`` / ``midpoint_skipped`` = one species or at most three genes without an outgroup
  branch, input root kept / midpoint-rooted,
  ``not_rooted`` = skipped), ``outgroup_type`` (``single_copy``, ``monophyletic_multi``,
  ``non_monophyletic``, ``absent``), ``outgroup_species`` (``;``-separated),
  ``outgroup_layer``, ``outgroup_conflict``, ``score_gap`` and ``ambiguous``.
  The last field flags competing placements within the method's tie tolerance.
  Missing values are ``NA``.

- ``root_basis.tsv``: ``tree_id``, ``root_basis`` (``outgroup``, ``ebc``, ``outgroup_rule``,
  ``duplication_loss``, ``unscored``, ``skipped``), ``outgroup_layer`` (species-tree depth of the
  outgroup split, 1 = root split; ``manual`` with ``--outgroup``), ``outgroup_source``
  (``dynamic``, ``manual``, ``manual_absent``), ``outgroup_conflict`` (0, 1, or ``NA`` without a
  second layer).
- ``skipped_trees.tsv``, ``run_info.json`` (see :doc:`run_behaviour`).

**1. Root recovery in simulations**

Pre-registered confirmatory test with new seeds; IQ-TREE trees from simulated alignments; 8,499
families in runs of about 200 families each, from a WGD simulator with fractionation (two species
trees; WGD shared with the sister lineage or specific to one clade, 10-50 % of the copies retained;
cells with small-scale duplications only), an msprime WGD simulator, and SimPhy with small-scale
duplications only. Fraction of families rooted on the true root:

.. list-table::
   :header-rows: 1
   :widths: 46 10 14 14 16

   * - Families
     - n
     - EBc
     - outgroup rules
     - MinVar (not used)
   * - all
     - 8,499
     - 0.894
     - 0.803
     -
   * - WGD visible, no outgroup genes (WGD simulator)
     - 451
     - 0.769
     - 0.450
     - 0.667
   * - of these: WGD shared with the sister lineage, which kept one copy
     - 159
     - 0.767
     - 0.094
     - 0.761
   * - WGD visible, no outgroup genes (msprime)
     - 590
     - 0.920
     - 0.363
     - 0.917
   * - WGD visible, with outgroup genes (WGD simulator / msprime)
     - 451 / 702
     - 0.876 / 0.937
     - 0.865 / 0.937
     - 0.778 / 0.973
   * - small-scale duplications only (WGD simulator / SimPhy)
     - 748 / 1,193
     - 0.880 / 0.891
     - 0.802 / 0.873
     - 0.834 / 0.710

The WGD was placed on the true species-tree node (GD detection on the rooted tree) in 0.636 vs
0.503 of the WGD-visible families without outgroup genes of the WGD simulator (sister kept one
copy: 0.843 vs 0.088) and in 0.624 vs 0.210 for msprime. No pre-registered population was rooted
worse than by the outgroup rules (smallest difference +0.000). Of the trees rooted by EBc, those with
``score_gap`` < 0.5 (11 %) were correct in 0.48, 0.5-2 in 0.75, 2-5 in 0.95 and ≥ 5 in 1.00; in
SimPhy trees with ``score_gap`` < 0.5 (n = 74) the outgroup rules were right more often (0.50 vs
0.30). Wall time was 1.1-1.3 times that of the outgroup rules.

**2. Outgroup rules for fewer than 20 eligible families**

SimPhy 1.0.2 gene trees
with known roots (8 ingroup species and two outgroup lineages; low/high duplication-loss rate x
low/high incomplete lineage sorting, 2 replicates, 1,600 families; true gene trees, unrooted, with
branch lengths). Fraction rooted on the true root (95 % Wilson interval):

.. list-table::
   :header-rows: 1
   :widths: 32 17 17 17 17

   * - Rule
     - true root at the outgroup split (n = 1,021)
     - outgroup duplication older than the outgroup split (n = 198)
     - one root side with outgroup and ingroup genes (n = 381)
     - all (n = 1,600)
   * - outgroup rules (outgroup branch, then OrthoFinder S_IO/S_AD)
     - 1.000
     - 0.742 [0.68, 0.80]
     - 0.000 [0.00, 0.01]
     - 0.730 [0.71, 0.75]
   * - OrthoFinder 2.3.8
     - 1.000
     - 0.722 [0.66, 0.78]
     - 0.000 [0.00, 0.01]
     - 0.728 [0.71, 0.75]

Without branch lengths the outgroup rules give the same roots; with the oldest outgroup lineage
removed from every family (1,236 families) they recover 0.693. In the third class
no outgroup-based rule finds the root; 299 of these 381 trees even have a clean outgroup branch. A
wrong root still implied the same duplications as the true tree in most trees of the second class
(0.985) but not of the third (0.304). Of the 280 trees rooted by the OrthoFinder rule, 0.47 had a
wrong root: 0.61 of the 72 tied trees (``ambiguous`` = 1), 0.71 of the 72 untied trees with a second
candidate and 0.28 of the 136 trees with a single candidate. ``root_method`` = ``outgroup_rule`` is
therefore the main warning sign of these rules.



Tree_Comparator
~~~~~~~~~~~~~~~

Measures how far the topology of each gene tree is from another gene tree (mode 1, all pairs
of the list) or from the species tree (mode 2). It works for single-copy and multi-copy
families. The distance is a topology distance, not a sequence distance.

**Input.** Gene-tree list and gene-to-species map; for mode 2 also the species tree
(polytomies allowed). The bundled example lists the rooted trees written by the Phylo_Rooter
example (``example_data/01_Phylo_Rooter/rooted_trees/``, included in the repository).

**Command.**

.. code-block:: bash

   PhyloTracer Tree_Comparator --mode 2 \
     --input_GF_list example_data/02_Tree_Comparator/GF_ID2path.imap \
     --input_imap example_data/02_Tree_Comparator/gene2sps.imap \
     --input_sps_tree example_data/02_Tree_Comparator/sptree.nwk

   PhyloTracer Tree_Comparator --mode 1 --metric mulrf \
     --input_GF_list example_data/02_Tree_Comparator/GF_ID2path.imap \
     --input_imap example_data/02_Tree_Comparator/gene2sps.imap

**Options.**

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--mode {1,2}``
     - required
     - 1 = every pair of gene trees of the list (self-comparisons excluded); 2 = every gene
       tree against the species tree.
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--input_sps_tree FILE``
     - none
     - Species tree; required with ``--mode 2``.
   * - ``--metric {species_rf,mulrf}``
     - ``species_rf``
     - ``species_rf``: rooted species-cluster distance (copies of a species count once).
       ``mulrf``: distance on gene copies (RF, MulRF or edge-side multiset distance, see below).
   * - ``--rooted``
     - off
     - ``mulrf`` only: compare rooted clusters instead of unrooted splits. ``species_rf`` is
       always rooted.

Also accepts ``--threads``, ``--output_dir`` (default ``tree_comparator/``),
``--skip_trees_with_unmapped_genes``, ``--skip_trees_with_errors``.

**What the two metrics measure.**

- ``species_rf`` (and ``mulrf --rooted``) compare rooted clusters, so a gene tree whose root
  has more than two children (unrooted) is skipped (category ``unrooted_gene_tree``); root
  it first, e.g. with ``Phylo_Rooter``. With ``--mode 2`` an unrooted species tree (root with
  more than two children, as ASTRAL writes it) stops the run for these metrics; ``mulrf``
  without ``--rooted`` accepts it. Species of the map that are not in the species tree are
  named in a warning; their genes are left out of the comparison (``shared_species_count``).
- ``species_rf`` compares two sets *G* and *S* of distinct rooted species
  clusters after restriction to the shared species. Exclude singletons and
  the full set. Two copies of the A–B subtree in ``(C,((A,B),(A,B)));``
  contribute the cluster {A, B} once. A zero denominator yields ``NA``.

  .. image:: figures/method-distance.svg
     :alt: Count clusters unique to either tree. Divide by the sum of the two cluster counts to normalize.
     :class: method-equation

- ``mulrf``: every gene copy is a leaf. Both trees are restricted to the shared species; a
  species with one copy in one tree and *k* > 1 in the other is replaced by a star of *k*
  copies. For two single-copy trees this is the Robinson-Foulds distance; for a multi-copy
  tree against a single-copy tree (always the case in mode 2) it is MulRF (Chaudhary, Burleigh
  & Fernandez-Baca 2013); for two multi-copy trees it is the edge-side multiset distance, a
  lower bound of the RF distance between multi-labelled trees. The edge-side distance can be 0
  for two different trees and does not obey the triangle inequality after restriction; do not
  call it a metric. There is no published rooted MulRF; ``--rooted`` was checked against hand
  cases only.

**Outputs** (in ``tree_comparator/``): ``tree_comparator_mode1.tsv`` or
``tree_comparator_mode2.tsv``, plus ``skipped_trees.tsv`` and ``run_info.json``.

Columns for both metrics (mode 2 has ``tre_id`` and ``gene_tree_*`` instead of ``tre_id_1``,
``tre_id_2`` and ``gene_tree_1_*`` / ``gene_tree_2_*``):

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Column
     - Meaning
   * - ``tre_id_1``, ``tre_id_2``
     - Tree IDs.
   * - ``metric``, ``rooted``
     - ``species_rf`` or ``mulrf``; ``true`` / ``false`` (``species_rf``: always ``true``).
   * - ``gene_tree_1_leaf_count``, ``gene_tree_1_species_count`` (and tree 2)
     - Leaves and species of each tree before restriction.
   * - ``shared_species_count``
     - Species in both trees (mode 2: in the gene tree and the species tree).
   * - ``distance``
     - The distance (integer).
   * - ``maximum_distance``
     - Clusters (``species_rf``, rooted ``mulrf``) or nontrivial splits (unrooted ``mulrf``) of
       both restricted trees together.
   * - ``normalized_distance``
     - ``distance / maximum_distance``, 6 decimals; 0 = same, 1 = nothing shared.

Then, for ``species_rf``: ``shared_species_cluster_count``,
``gene_tree_1_only_species_cluster_count``, ``gene_tree_2_only_species_cluster_count``
(mode 2: ``gene_tree_only_species_cluster_count``).
For ``mulrf``, mode 1: ``pair_type`` (``single/single``, ``MUL/single``, ``single/MUL``,
``MUL/MUL``), ``distance_definition`` (``RF``, ``MulRF``, ``edge_side_multiset``,
``cluster_multiset``), ``gene_tree_1_multicopy_species_count``,
``gene_tree_2_multicopy_species_count``, ``gene_tree_1_split_count``,
``gene_tree_2_split_count``, ``shared_split_count`` (NA for unrooted MUL/MUL rows),
``shared_side_count``.
For ``mulrf``, mode 2: ``pruned_gene_count`` (genes of species not in the species tree),
``multicopy_species_count``, ``pair_type``, ``distance_definition``, ``gene_tree_split_count``,
``extended_species_tree_split_count``, ``shared_split_count``, ``species_level_rf`` (RF between
the species tree and the gene tree reduced to one leaf per species) and
``copy_structure_term`` (``distance - species_level_rf``; depends on the gene tree only).

**Rows and NA values.** Every pair (mode 1) and every gene tree (mode 2) gets a row; there is
no filter on the number of shared species. No shared species: ``distance``,
``maximum_distance`` and ``normalized_distance`` are ``NA`` and ``shared_species_count`` is 0.
Shared species but no common cluster or split: ``distance`` = ``maximum_distance`` and
``normalized_distance`` = 1. ``maximum_distance`` = 0 (too few shared species or copies for
any cluster or split, for example one shared species, or fewer than four shared leaves for
unrooted splits): ``normalized_distance`` is ``NA``, not 0. A tree that fails with an
unexpected error gives ``NA`` rows and is listed in ``skipped_trees.tsv``. Mode 2 rows are
sorted by distance (``NA`` last); mode 1 rows follow the gene-tree list.

**Interpretation.** ``species_rf`` asks whether the species groupings of a gene tree conflict
with the species tree, whatever the duplications. ``mulrf`` also counts duplications: a gene
tree that agrees perfectly with the species tree but has one duplication has MulRF > 0
(species tree ``(((A,B),C),D)``, gene tree ``((((A1,B1),(A2,B2)),C1),D1)``: MulRF 4 of 6,
``species_rf`` 0). Mode 2 splits MulRF into ``species_level_rf`` and ``copy_structure_term``,
but the reduction to one leaf per species also contracts edges after a duplication whose
copies share species, so ``species_level_rf`` is above 0 for many conflict-free trees with
duplications.

**Tested limits.**

- ``species_rf`` agreed with an independent computation in every test (0 mismatches against
  ete3's rooted RF on 234 pairs; 19,900 symmetric pairs); MulRF equalled MulRFScorer on 153
  test cases.
- **Values are comparable between families only for** ``species_rf`` **and only at similar
  copy numbers.** In simulated families with duplications and losses inside a known species
  tree, ``mulrf`` ``normalized_distance`` was 0.6-0.95 with no conflict at all, grew with the
  number of gene copies, and ranked families by their true conflict poorly (Spearman 0.19).
  The same held for ``species_level_rf`` divided by its maximum, for (distance -
  copy_structure_term) / (maximum - copy_structure_term), and for mode 1 between two
  multi-copy trees. ``species_rf`` was least affected (Spearman 0.90; 0.02-0.05 with no
  conflict at about two copies per species) but also reads duplications followed by different
  losses as conflict (up to 0.2 at four to seven copies per species). Use ``mulrf`` to compare
  trees of the same genes or the same copy structure, not to rank families. Report the leaf and
  species counts with every value.
- In simulated conflict-free families with about two copies per species, ``species_level_rf``
  was above 0 in 93 % of families.
- ``normalized_distance`` of single-copy trees was comparable between pairs of different size
  once roughly 50 or more species are shared; with 10-20 shared species one topological change
  moves it in large steps. A chance-corrected version is not provided: the expected normalized
  distance of two random trees is already above 0.96 from 10 species on.


Tree format tools
-----------------

Three commands rewrite the gene trees of a list one by one. All three write supports with 6
significant digits (0.123456789 becomes 0.123457), keep only the first value of a multi-value
support label such as the IQ-TREE ``SH-aLRT/UFBoot`` label ``80/95`` (a warning says so), and
write trees without support values without supports. Keep the input trees if all digits or the
second support value are needed. Each command writes ``<family_ID>.nwk`` per tree plus
``skipped_trees.tsv`` and ``run_info.json``, and accepts ``--threads``, ``--output_dir`` and
``--skip_trees_with_errors``. In tests on 200 random trees per setting, collapsing, rescaling
and rounding gave no violation of the stated rules.

PhyloTree_CollapseExpand
~~~~~~~~~~~~~~~~~~~~~~~~

Collapses internal branches whose support is below a cutoff into polytomies (a 'comb').
With ``--revert`` each polytomy is then resolved into an arbitrary binary order (inserted
branches: length 0, support 0); this is not the original tree.

.. code-block:: bash

   PhyloTracer PhyloTree_CollapseExpand \
     --input_GF_list example_data/03_PhyloTree_CollapseExpand/GF_ID2path.imap \
     --support_value 50

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--support_value NUM``
     - 50
     - Cutoff in percent; branches with support below it are collapsed (a support equal to the
       cutoff is kept). Supports are read on each tree's own scale (0-1 or 0-100, decided once
       per tree); a value strictly between 0 and 1 is a fraction (0.5 = 50). The collapsed
       branch length is added to each child, so root-to-tip distances do not change. The two
       children of a bifurcating root are never collapsed: they carry one split (the root edge),
       and collapsing them would make the rooted tree unrooted.
   * - ``--revert``
     - off
     - After collapsing, resolve every polytomy into an arbitrary binary order. Does not restore
       the input topology or supports.

Also accepts ``--threads``, ``--output_dir`` (default ``collapse_expand_tree/``) and
``--skip_trees_with_errors``. An internal node without a support label in a tree that has supports
has an unknown support and is collapsed by any positive ``--support_value``; so is a named internal
node (a nonnumeric label), whose name is lost in the output. ``--support_value 0``
collapses nothing. The output trees keep no internal node names (with ``--support_value 0`` a
named node stays but loses its name).

PhyloSupport_Scaler
~~~~~~~~~~~~~~~~~~~

Rescales support values between the 0-1 scale (posterior probabilities) and the 0-100 scale
(bootstrap percentages).

.. code-block:: bash

   PhyloTracer PhyloSupport_Scaler \
     --input_GF_list example_data/04_PhyloSupport_Scaler/GF_ID2path.imap \
     --scale_to 100

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--scale_to {1,100}``
     - required
     - ``1``: write supports on the 0-1 scale; ``100``: on the 0-100 scale.

Also accepts ``--threads``, ``--output_dir`` (default ``support_scaler_tree/``) and
``--skip_trees_with_errors``. An internal node without a support label keeps no label.
Values outside 0-100 (or 0-1) are scaled as given (150 -> 1.5 with ``--scale_to 1``); every
command warns about them when it reads the trees.

BranchLength_NumericConverter
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Writes every branch length as a plain fixed-point decimal, for downstream tools that cannot
read scientific notation (``1.23e-05`` with 7 decimals becomes ``0.0000123``). A non-zero length
shorter than half the last decimal place becomes 0 (``1e-05`` with 4 decimals becomes
``0.0000``); the run then logs a warning naming the tree and the number of such branches.

.. code-block:: bash

   PhyloTracer BranchLength_NumericConverter \
     --input_GF_list example_data/05_BranchLength_NumericConverter/GF_ID2path.imap \
     --decimal_place 10

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--decimal_place INT``
     - 10
     - Number of decimal places written for every branch length.

Also accepts ``--threads``, ``--output_dir`` (default ``converter_tree/``) and
``--skip_trees_with_errors``.


Orthology and tree filtering
----------------------------

OrthoFilter_LB
~~~~~~~~~~~~~~

Removes tips with abnormally long branches from single-copy or multi-copy gene trees, by two
fixed ratios. It catches gross contaminants only (see Tested limits).

For a tip at distance *d* from the root, let *m* be the mean over the tips
and *s* the mean over sister tips after applying the lower bound below.
At a polytomy the raw sister mean covers all tips below the other children
of the parent. The algorithm leaves the polytomy unresolved.

.. image:: figures/method-branch.svg
   :alt: Subtract the tree or sister mean from the focal distance and divide by that mean. Bound the sister mean below by one tenth of the tree mean.
   :class: method-equation

**Pruning rule.** Compare RRBR with ``--rrbr_cutoff`` and SRBR with
``--srbr_cutoff``. Equality passes. The sister test also requires RRBR ≥ 0.25,
so a short sister alone cannot flag a tip of average length. Use ``--lb_mode or``
to accept either test or ``--lb_mode and`` to require both. Recompute both ratios
after each round. Skip tips with no sister or a zero root-to-tip distance,
and skip the test if the tree mean is zero. Stop when no tip qualifies or
when pruning the proposed set would leave fewer than two tips.

With nonnegative lengths and positive mean distance, RRBR ≤ *n* − 1 for
*n* tips. The default tree-wide cutoff of 5 is therefore unreachable for
fewer than six tips. At six tips equality would require every other tip
to have zero distance. Trees without branch lengths or a root are skipped
as ``no_branch_lengths`` or ``unrooted_gene_tree``, respectively.

.. code-block:: bash

   PhyloTracer OrthoFilter_LB \
     --input_GF_list example_data/06_OrthoFilter_LB/GF_ID2path.imap \
     --input_imap example_data/06_OrthoFilter_LB/gene2sps.imap \
     --rrbr_cutoff 5 --srbr_cutoff 2.5

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list (trees with branch lengths).
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--rrbr_cutoff FLOAT``
     - 5
     - RRBR cutoff.
   * - ``--srbr_cutoff FLOAT``
     - 2.5
     - SRBR cutoff (SRBR counts only for tips with RRBR ≥ 0.25).
   * - ``--lb_mode {or,and}``
     - ``or``
     - Remove a tip when either ratio (``or``) or both ratios (``and``) reach their cutoff.
   * - ``--visual``
     - off
     - Also draw each tree before and after filtering (needs PyQt5).

Also accepts ``--threads``, ``--output_dir`` (default ``orthofilter_lb/``),
``--skip_trees_with_unmapped_genes``, ``--skip_trees_with_errors``.

**Outputs.** ``pruned_tree/<family_ID>.nwk`` (filtered trees); ``delete_gene/<family_ID>.delete_gene.tsv``
with ``tre_ID``, ``gene``, ``root_relative_branch_ratio``, ``sister_relative_branch_ratio`` for
every removed tip (header only when nothing was removed); ``visual/<family_ID>.pdf`` with
``--visual``.

**Tested limits.** With the defaults it removes tips whose terminal branch is about 4 or more
times the tree's mean root-to-tip distance: grafted contaminants at 4x were found in 87-100 %
of cases, but contaminants at 2x in only 12-26 % and terminal branches stretched 10-fold in
only 11-45 % (eight simulated and real-data test sets). On clean simulated trees it removed 0 of
5,391 tips (0.3 % under strong lineage-rate heterogeneity); on two real data sets it removed
1.4 % and 0.13 % of the tips (an upper bound of false removals, as their true contaminants are
unknown). Under strong rate heterogeneity it removes some tips of a lone, deep, fast-evolving
lineage (23 of 415 tips of a simulated second outgroup), which are true long branches.
``--lb_mode and`` removed almost nothing. Lowering ``--srbr_cutoff`` finds more stretched
branches but also removes more true long branches; stricter local rules that were tested removed
11 % of the tips of a simulated fast-evolving clade, so none was added. Inspect
``delete_gene/`` before downstream use, and do not use this filter to look for moderately long
branches.


OrthoFilter_Mono
~~~~~~~~~~~~~~~~

Removes genes that sit inside another predefined lineage, for example a Brassicaceae gene
nested inside the Fabaceae genes of a family tree. Lineages are given per gene; choose
lineages whose monophyly is well established.

**Nested method.** With the default ``--method nested``, a gene X of lineage *b* is removed when the rest
of its parent clade (sister set) and the rest of its grandparent clade (aunt set) both contain
only lineage *a* (*a* ≠ *b*), the parent split has support ≥ ``--support_cutoff`` (splits
added to resolve polytomies count as unsupported; polytomies are resolved in a fixed order of the
children, by their sorted gene names, so the result does not depend on the input order), and the species tree does not place lineage
*b* inside lineage *a*. The test is repeated on the pruned tree until nothing changes. A clade
of two or more genes nested the same way is reported (``removed_flag`` 0) and removed only with
``--remove_clusters`` (and only when it is smaller than the host lineage and either displaced
from the rest of its own lineage or smaller than the host genes beside it): a nested clade
cannot be told apart from incomplete lineage sorting or hidden paralogy by topology alone. The
rule reads nesting from the rooted tree, so root the gene trees on an outgroup first; an
unrooted tree (root with more than two children) is skipped (category ``unrooted_gene_tree``).
In trees without support values ``--support_cutoff`` cannot be applied and nestings are judged on
the topology alone (one warning per run).

**Purity method.** In a clade with *N* labelled tips and *T* tips from the
dominant lineage, purity equals *T/N*. For a group of *k* foreign tips, *D*
is the number of levels that adding those species moves the target MRCA
towards the root of the species tree. *H* is the depth of the candidate
relative to the dominant clade in the gene tree.

.. image:: figures/method-purity.svg
   :alt: Scale D and H separately by adding one to each difference from the minimum and dividing by the range plus one. Multiply the scaled terms by minus log base ten of k over N plus 0.0001.
   :class: method-equation

Rank candidates by decreasing score. Break ties by the lexicographically
smallest internal tip label in each candidate. The label combines a species
code with a within-species index assigned from the map. The local
cap is the larger of one and the integer part of ``--max_remove_fraction``
times *N*. Skip a group that exceeds the remaining allowance and consider
the next candidate. The first pass protects the last representative of each
foreign lineage. A second pass can remove it if purity remains below
``--purity_cutoff``. The original tree size sets a further cap across rounds.

.. code-block:: bash

   PhyloTracer OrthoFilter_Mono \
     --input_GF_list example_data/07_OrthoFilter_Mono/GF_ID2path.imap \
     --input_taxa example_data/07_OrthoFilter_Mono/Clade.imap \
     --input_imap example_data/07_OrthoFilter_Mono/gene2sps.imap \
     --input_sps_tree example_data/07_OrthoFilter_Mono/sptree.nwk

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list (rooted trees).
   * - ``--input_taxa FILE``
     - required
     - ``gene_ID<TAB>lineage_label`` (labels may contain ``_``). A gene that is not listed is
       unlabelled: it is never removed and never counted as a host lineage; a sister or aunt
       set that holds one fails the one-lineage test, and ``--method purity`` leaves it out of
       purity counts. It is written with its own name.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--input_sps_tree FILE``
     - required
     - Species tree (bifurcating).
   * - ``--method {nested,purity}``
     - ``nested``
     - Rule, see above.
   * - ``--support_cutoff FLOAT``
     - 70
     - ``nested`` only: minimum support (0-100) of the split that nests a gene; 0-1 supports are
       read as fractions.
   * - ``--remove_clusters``
     - off
     - ``nested`` only: also remove nested clades of two or more genes (always reported).
   * - ``--purity_cutoff FLOAT``
     - 0.95
     - ``purity`` only: target purity of the dominant lineage.
   * - ``--max_remove_fraction FLOAT``
     - 0.5
     - ``purity`` only: maximum fraction of tips removed, per dominant lineage and per tree over
       all rounds (at least one tip).
   * - ``--visual``
     - off
     - Also draw each tree before and after filtering (needs PyQt5).

Also accepts ``--threads``, ``--output_dir`` (default ``orthofilter_mono/``),
``--skip_trees_with_unmapped_genes``, ``--skip_trees_with_errors``.

**Outputs.** The filtered tree is ``pruned_tree/<family_ID>.nwk``.
Use ``--visual`` for ``visual/<family_ID>.pdf``. In
``delete_gene/<family_ID>.delete_gene.tsv``, interpret the rows by method.

- **Nested** reports one row per candidate, with its host lineage, candidate
  type and size, nesting support, round, removal flag and original removed tip IDs.
  A cluster with ``removed_flag`` equal to 0 was retained.
- **Purity** reports one row per removed tip. All rows have ``removed_flag``
  equal to 1. The rank ``removal_rank`` belongs to a candidate group within
  a dominant clade. It can repeat across tips or have gaps where groups
  were skipped. The file cannot give the total number of candidates.

**Tested limits.** In an injection test one gene moved into another lineage was removed in
97-99 % of cases whatever the size of the host lineage (purity rule: 0-53 %, only when the host
lineage had 9-18 genes). Several misplaced genes of one small lineage were found less often
(about 0.3-0.4).


Ortho_Retriever
~~~~~~~~~~~~~~~

Splits multi-copy gene family trees into groups of putative single-copy orthologs, one tree per
group. Optionally keeps only groups supported by synteny, and attaches outgroup genes to each
group.

**Rule.** At every duplication node of the gene tree (the two child clades share a species),
the side with fewer species is cut off as a paralog set; with equal species counts the side
with fewer genes, and with equal gene counts the side with the smaller mean gene length per
species (gene lengths from ``--input_gene_length``). The genes left form the first ortholog
group (``T1``); each cut-off set with at least two species is split the same way, recursively.
Groups with fewer than two species are not written. Unrooted trees are midpoint-rooted; a node
with a single child is removed first (its branch length is added to the child). Trees with an internal
polytomy are skipped (category ``polytomy_in_gene_tree``); resolve polytomies first.

**Input.** Gene-tree list, gene-to-species map, gene lengths (``gene_ID<TAB>length``); optional
synteny anchors (see :doc:`input_files`).

.. code-block:: bash

   PhyloTracer Ortho_Retriever \
     --input_GF_list example_data/14_Ortho_Retriever/GF_ID2path.imap \
     --input_imap example_data/14_Ortho_Retriever/gene2sps.imap \
     --input_gene_length example_data/14_Ortho_Retriever/gene2length.imap

   # keep groups supported by synteny and attach outgroup genes
   PhyloTracer Ortho_Retriever \
     --input_GF_list example_data/14_Ortho_Retriever/GF_ID2path.imap \
     --input_imap example_data/14_Ortho_Retriever/gene2sps.imap \
     --input_gene_length example_data/14_Ortho_Retriever/gene2length.imap \
     --input_synteny_blocks example_data/14_Ortho_Retriever/collinearity \
     --synteny_threshold 0.2 --add_outgroup --output_dir ortho_retriever_synteny

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--input_gene_length FILE``
     - required
     - ``gene_ID<TAB>length``; used only to break ties between duplicated sides.
   * - ``--input_synteny_blocks FILE_OR_DIR``
     - none
     - A synteny file (MCScanX ``.collinearity``, JCVI ``.anchors``, WGDI collinearity rows or
       two-column gene pairs), or a directory of ``SpeciesA.SpeciesB.anchors`` files; an optional
       third column is a pair score. A pair listed twice with different scores gives a warning and
       the last score is used. Turns on the synteny filter. PhyloTracer does not compute synteny
       (recipe in :doc:`input_files`).
   * - ``--synteny_threshold FLOAT``
     - 0.2
     - Minimum fraction of the cross-species gene pairs of a group found in synteny (0-1).
       Requires ``--input_synteny_blocks``.
   * - ``--add_outgroup``
     - off
     - Attach outgroup genes from the sister clade of each group: outgroup species must not
       occur in the group and must have one gene in that sister clade.

Also accepts ``--output_dir`` (default ``ortho_retriever/``) and
``--skip_trees_with_unmapped_genes``.

**Outputs** (in ``ortho_retriever/``).

- ``ortho_retriever_summary.txt``: ``tre_name`` (``<family_ID>_T<n>_<number of genes>``) and
  ``single_copy_tree`` (Newick of the group; with ``--add_outgroup``, the group plus its
  outgroup genes, rooted on them).
- ``ortholog_trees.tsv``: one row per family, ``tre_ID`` and the comma-separated genes of each
  group in columns ``OG_1``, ``OG_2``, ...
- ``ortholog_synteny_report.tsv`` (with ``--input_synteny_blocks``): per group ``total_pairs``
  (*n*\ (*n*-1)/2 cross-species pairs), ``matched_pairs``, ``unmatched_pairs`` (pairs missing
  from the anchors, including missing species-pair files), ``pairs_without_synteny_data``,
  ``synteny_rate`` = matched / total, the raw ``mean_matched_anchor_score`` (not compared with
  the threshold), ``threshold`` and the filter result. A directory input is indexed in an SQLite
  cache under ``${XDG_CACHE_HOME:-~/.cache}/phylotracer/synteny``.
- ``ortholog_outgroup_report.tsv`` (with ``--add_outgroup``): ``tre_name``, ``gf_id``,
  ``num_ingroup``, ``num_outgroup``, ``outgroup_genes``, ``status`` (``ok`` or
  ``skip_no_valid_outgroup``).
- ``skipped_trees.tsv``: a tree with a single gene is listed with category ``single_species``.

**Tested limits.** On simulated families with one whole-genome duplication (IQ-TREE trees),
compared family by family with OrthoSNAP (``-o 4``): gene-pair precision 0.977 vs 0.968, recall
0.674 vs 0.333. The synteny filter keeps or drops a whole group by its pair fraction: it cannot
remove a single non-syntenic gene, and at the default 0.2 it barely changed precision (0.9585
without, 0.9588 with the filter; 369 of 399 groups holding a planted non-syntenic gene passed).
Every gene of the trees needs a length: a gene missing from ``--input_gene_length`` stops the
run before any output and identifies the affected genes. An exact tie (same
species count, gene count and mean length) keeps the side with the alphabetically first input
gene name, and with ``--add_outgroup`` a tie between sister clades of equal size goes to the
clade with the alphabetically last gene name, so the result does not depend on how the tree is
written.


TreeTopology_Summarizer
~~~~~~~~~~~~~~~~~~~~~~~

Counts the rooted topologies of single-copy gene trees (species-level topologies).

**Input.** Gene-tree list of rooted single-copy trees and the gene-to-species map. A tree with
more than one gene of a species (``not_single_copy``), with one species only
(``single_species``) or with a root of more than two children is skipped and listed in
``skipped_trees.tsv``.

.. code-block:: bash

   PhyloTracer TreeTopology_Summarizer \
     --input_GF_list example_data/08_TreeTopology_Summarizer/GF_ID2path.imap \
     --input_imap example_data/08_TreeTopology_Summarizer/gene2sps.imap

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list (rooted, single-copy).
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--visual_top INT``
     - 10
     - Number of top-ranked topologies drawn.

Also accepts ``--output_dir`` (default ``tree_topology_summarizer/``) and
``--skip_trees_with_unmapped_genes``. Runs in one process.

**Outputs.** ``absolute_topology.txt`` and ``relative_topology.txt`` with ``Topology_ID``,
``Topology_num`` (number of trees), ``Topology`` (species Newick) and ``Tree_IDs``;
``merge_absolutely_top<N>.pdf`` and ``merge_relative_top<N>.pdf`` (vector PDF, one panel per
topology).

**Interpretation.** Absolute topologies are identical rooted species topologies. Relative
groups are an assignment, not topology frequencies: trees are taken in a fixed order (more
species first, then the topology string, then the tree ID); the first unassigned tree is the
seed of a group and every unassigned tree with Robinson-Foulds distance 0 to the seed on their
shared species joins it. The groups do not depend on the order of the gene-tree list. When all
trees contain the same species the groups equal the absolute topologies; when trees cover
different species, a partial tree compatible with several seeds joins the first one, so do not
report group sizes as support for a topology.

**Tested limits.** Counts, topology strings and tree-ID lists were exact in 15 of 15 simulated
runs (complete trees, 30 % partial trees, and runs with excluded trees).


Duplication and loss
--------------------

GD_Detector
~~~~~~~~~~~

Use ``gd_lineages.json`` to identify the species in A and B at each binary node.
AXBB and AABX refer to the same single-copy lineage after swapping A and B.

Finds gene duplications (GDs) in rooted gene trees, places each on the species tree, and
classifies how the two copies were kept in the two child lineages of that species-tree node.

**Mapping and overlap.** Let *L* and *R* contain the species in the two
daughter clades. Count a species once per daughter. Map their union to node
*M* on the species tree. Its descendants include all sampled species
below that node, even those absent from this family.

.. image:: figures/method-gd.svg
   :alt: Map the union of daughter species to its MRCA. Divide the intersection size by the size of that clade. Measure the depth from the mapped node to the MRCA of shared species.
   :class: method-equation

A split with no shared species has no defined depth difference. Exclude it
and all splits mapping to a single species. Require the specified node and
daughter supports, a shared count of at least ``--dup_species_num`` and
an overlap fraction of at least ``--dup_species_proportion``. The depth
difference counts species-tree edges and cannot exceed ``--deepvar``.

**Example.** For ``((A,B),(C,D));``, daughters {A, B, C} and {A, B} map
to the root. The overlap fraction is 2/4 and the depth difference is 1.

**GD types.** For a GD mapped to a species-tree node, A and B are that node's two child
lineages, A being the child written first in the species-tree Newick (Tree2GD convention).
``AABB``: both lineages carry both copies; ``AXBB``: lineage A carries one copy; ``AABX``:
lineage B carries one copy; ``Complex``: other patterns. In relaxed mode a lineage is covered by
a copy when the copy contains at least one of its species; strict mode also requires the
covered species to reach the lineage (their LCA at most ``--deepvar`` nodes below the lineage
node). Without gene loss both modes agree. AXBB and AABX swap when the species tree is written
the other way round; ``single_copy_lineage`` names the lineage that kept one copy (a species, or
its ``S#`` label in ``numed_sptree.nwk`` of the same run) and does not depend on that order,
although its ``S#`` label does. Their sum is independent of the writing order.

**Support values.** The support scale is decided once per gene tree: if any non-root internal
node has a value above 1 the tree is read on a 0-100 scale, otherwise on a 0-1 scale; a tree
without supports is treated as fully supported. In a tree that has supports, an internal node
written without a label has an unknown support and fails every positive cutoff; a cutoff of 0 is no
filter and accepts it (at the root edge the
labelled side is used); the number of such nodes is logged. The same holds for an internal node
whose label is a name (not a number): in a tree with supports its support is unknown; in a tree
whose internal labels are all names it is treated like any tree without supports (a warning says
which case applies). IQ-TREE ``SH-aLRT/UFBoot`` double labels such as ``80/95`` give the first value
(SH-aLRT) as the support; to use UFBoot, rewrite the labels or run IQ-TREE with one support type.
Cutoffs are percentages; a value strictly
between 0 and 1 is a fraction. The support of a GD at the root is that of the rooted edge.
GD_Loss_Tracker, Tree_Visualizer and Hybrid_Tracer use the same rule. Every command that reads
gene trees warns (once per run, with the number of trees) about supports above 100 or below 0, about values
between 0 and 1 in a tree on the 0-100 scale (read as percentages: 0.9 = 0.9 %) and about negative
branch lengths (used as given).

.. code-block:: bash

   PhyloTracer GD_Detector \
     --input_GF_list example_data/10_GD_Detector/GF_ID2path.imap \
     --input_imap example_data/10_GD_Detector/gene2sps.imap \
     --input_sps_tree example_data/10_GD_Detector/sptree.nwk \
     --gd_support 50 --subclade_support 50 --dup_species_proportion 0 \
     --dup_species_num 2 --deepvar 1

   # second label of each GD type, corrected for incomplete lineage sorting
   PhyloTracer GD_Detector \
     --input_GF_list example_data/10_GD_Detector/GF_ID2path.imap \
     --input_imap example_data/10_GD_Detector/gene2sps.imap \
     --input_sps_tree example_data/10_GD_Detector/sptree.nwk \
     --ils_check --output_dir gd_detector_ils_check

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list (rooted trees; unrooted trees are skipped).
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--input_sps_tree FILE``
     - required
     - Species tree (bifurcating).
   * - ``--gd_support NUM``
     - 50
     - Minimum support of the duplication node (0-100).
   * - ``--subclade_support NUM``
     - 0
     - Minimum support of both child clades (0-100). 0 (default) = no check, also for child clades
       without a support value.
   * - ``--dup_species_num INT``
     - 2
     - Minimum number of species found in both child clades.
   * - ``--dup_species_proportion FLOAT``
     - 0
     - Minimum number of shared species divided by the number of species under the mapped
       species-tree node (0-1).
   * - ``--deepvar INT``
     - 1
     - Maximum difference, in species-tree levels, between the mapped node and the LCA of the
       shared species (a difference of node depths). 0 requires the two to be the same node.
   * - ``--gdtype_mode {relaxed,strict}``
     - ``relaxed``
     - How lineages are counted as covered for the GD type (see above).
   * - ``--ils_check``
     - off
     - Relaxed mode only (refused with ``strict``). Adds ``gd_type_ils_checked`` and
       ``ils_check_note`` to ``gd_result_relaxed.txt``; other outputs unchanged.

Also accepts ``--threads``, ``--output_dir`` (default ``gd_detector/``),
``--skip_trees_with_unmapped_genes``, ``--skip_trees_with_errors``.

**Outputs** (``<mode>`` = ``relaxed`` or ``strict``).

- ``gd_result_<mode>.txt``: one row per species and gene pair of each GD (every gene of the
  species in one child paired with every gene in the other; ``NA`` when the species has no gene
  on one side). Columns ``#tree_ID``, ``gd_id`` (running number), ``gd_support`` (on the tree's
  own scale), ``gene1``, ``gene2``, ``level`` (species-tree node, ``S#``), ``species``,
  ``GD_dup_sps`` (number of shared species), ``dup_ratio`` (shared species / species under
  ``level``), ``gd_type``, ``comment``, ``gd_node`` (gene-tree node, ``N#``),
  ``single_copy_lineage``; with ``--ils_check`` also ``gd_type_ils_checked`` (``AABB``, ``AXBB``,
  ``AABX``, ``Complex``, ``uncertain``) and ``ils_check_note`` (``-``,
  ``second_copy_in_gd_clade:<lineage>``, ``genes_outside_gd_clade:<lineage>``,
  ``nested_same_level``). ``#tree_ID`` + ``gd_node`` identifies a GD across GD_Detector and
  GD_Loss_Tracker.
- ``gd_type_<mode>.tsv``: one row per internal species-tree node: ``Newick_label``, ``GD``
  (events), ``NUM`` (gene-tree clades mapped to the node; nested clades with the same mapping
  count once), ``GD_ratio`` (GD / NUM; can exceed 100 % when duplications are nested),
  ``GD_clades`` (mapped clades with at least one GD), ``GD_clade_ratio`` (GD_clades / NUM, at most
  100 %; the share used to locate WGDs, e.g. MAPS, Li et al. 2015) and the counts of ``AABB``,
  ``AXBB``, ``AABX``, ``Complex``. It always counts the default types.
- ``numed_sptree.nwk``: the species tree with the node labels ``S0``, ``S1``, ... used above.

**Interpretation.** Counts of GDs per species-tree node are lower bounds under the rule and
depend on the thresholds; report the thresholds with the counts. A whole-genome duplication
appears as a peak at its node with a tail at the descendant nodes (loss, incomplete lineage
sorting) and a small excess at ancestral nodes (incomplete lineage sorting). GD types describe
the gene-tree node, not the retention pattern; with incomplete lineage sorting use
``--ils_check``.

**What the rule cannot see.**

- *Complementary loss*: if every species kept only one of the two copies, the children share no
  species and the duplication is never detected.
- *Few species with both copies*: fewer than ``--dup_species_num`` shared species (with the
  default this includes every species-specific duplication). A species-specific duplication
  (mapped to a species-tree leaf) is never reported by GD_Detector or GD_Loss_Tracker, also with
  ``--dup_species_num 1``: GD types and loss paths are defined only at internal species-tree nodes.
- *Ladder-like loss*: the species that kept both copies sit more than ``--deepvar`` levels below
  the mapped node.

**Tested limits.**

- Placement: every reported duplication was at exactly the LCA node of its gene-tree node (0
  mismatches in 128 simulated test cells). Errors come from the data: (1) loss: when every species on
  one side of the duplication lost both copies, it is placed below the true node (12-31 % of
  simulated WGD events); (2) incomplete lineage sorting of the paralogs or of outgroup lineages
  makes the gene tree look like a younger or older duplication (up to 34-40 % of events at strong
  incomplete lineage sorting, below 2 % at weak); (3) gene-tree estimation error (a few %). WGD
  events at the exact node: 0.34-0.82 depending on incomplete lineage sorting and tree shape; for
  scattered small duplications 0.96 / 0.86 / 0.76 (low / mid / high incomplete lineage sorting).
- ``--deepvar`` and the other filters decide which duplications are reported, not where.
  ``--deepvar 1`` removes true duplications whose shared species sit deeper (for example a WGD
  that only two sister species kept in both copies): only 9-44 % of families carrying a
  simulated WGD reported an event at the WGD node (plain LCA mapping without filters: 29-57 %),
  in exchange for far fewer events placed above it. Raising ``--deepvar`` raises recall and
  admits more nodes caused by tree error.
- No duplication was reported in single-copy families. At high incomplete lineage sorting
  GD_Detector made 2 false duplication calls against 102 for plain LCA mapping, 116 for
  ASTRAL-Pro tags and 1,573 for GeneRax on the same rooted trees. DLCpar placed scattered small
  duplications better at mid / high incomplete lineage sorting (0.90 / 0.88) but placed
  simulated WGDs below the true node in 66-87 % of events.
- A correction of placement by branch lengths (duplication age) helped on clock-like simulated
  trees but made placement worse under lineage rate heterogeneity; it is not offered.
- GD types under incomplete lineage sorting: a duplication whose copies were both kept in both
  lineages is often reported as AXBB or AABX (simulated WGDs, true gene trees: 0.69-0.96 correct
  by condition, in one condition below the trivial 'always AABB'; 100 % on the true locus tree).
  ``--ils_check`` labels were correct in 0.966-1.000 of the duplications they label (0.995
  pooled), leaving 3-17 % ``uncertain``. It counts a lineage as carrying both copies when one of
  its species has two copies inside the GD clade, where a clade of genes of a single species
  counts as one copy (monophyly masking, Yang & Smith 2014): sister genes of one species are a
  species-specific duplication, which incomplete lineage sorting cannot produce. With frequent
  small-scale duplications the check was 1.000 correct (0.945 without the masking); a small
  duplication shared by several species of one lineage is still read as a retained copy. Families whose duplication is not placed at the WGD node (about 44 % of simulated
  families with a WGD signal under strong incomplete lineage sorting) get no type at that node;
  the check does not change detection.
- A duplication older than the outgroup split whose outgroup copy was lost is placed on the
  ingroup stem after outgroup rooting. Use several outgroup species before dating a WGD to the
  ingroup stem.

- A WGD shared with the sister lineage, in a family without outgroup genes whose sister kept one copy,
  looks like a younger duplication inside the other lineage when the tree is rooted between the two
  lineages, as the outgroup rules do. Phylo_Rooter's EBc score roots most such families on the WGD
  node (simulated families of this kind: correct root 0.767 vs 0.094 with the outgroup rules, WGD on
  the true node 0.843 vs 0.088). In a family without outgroup genes, check ``root_method`` = ``ebc``
  and its ``score_gap`` before reading a lineage-specific duplication next to a single-copy sister
  lineage as young.


GD_Loss_Tracker
~~~~~~~~~~~~~~~

Follows the two copies of each duplication down the species tree and reports, per species, how
many of the two copy lineages it kept, and where along the tree they were lost. Detects
duplications itself with the GD_Detector rule. The full description of states, shared losses
and output columns, with a Chinese translation, is in :doc:`gd_loss_tracker`.

.. code-block:: bash

   PhyloTracer GD_Loss_Tracker \
     --input_GF_list example_data/12_GD_Loss_Tracker/GF_ID2path.imap \
     --input_sps_tree example_data/12_GD_Loss_Tracker/sptree.nwk \
     --input_imap example_data/12_GD_Loss_Tracker/gene2sps.imap

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Rooted gene trees. Any root without exactly two children stops the entire run before analysis.
   * - ``--input_sps_tree FILE``
     - required
     - Species tree (bifurcating).
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--gd_node SP1,SP2``
     - all GDs
     - Keep GDs mapped exactly to the MRCA of the two species, then trace their descendants;
       repeat for several nodes. Not a loss-location filter. ``--mrca_node`` is an alias.
   * - ``--target_species SP``
     - all
     - Keep output rows and paths ending in SP; repeat for several species. Applied after the
       inference.
   * - ``--include_unobserved_species`` / ``--no-include_unobserved_species``
     - on
     - Classify species absent from the whole family by GD-child presence (marked
       ``Species in family`` = ``no``). The ``--no-`` form marks these species ``NA``
       but their numeric paths can still contribute to loss counts.
   * - ``--ils_check``
     - off
     - Add topology conflict notes to species and event rows. Keep all placements and counts.
       The check cannot distinguish incomplete lineage sorting from gene-tree error or extra duplications.
   * - ``--parsimony_min_support_species INT``
     - 2
     - Minimum affected species at an internal node in parsimony mode; terminal assignments are
       exempt.
   * - ``--gd_support``, ``--subclade_support``, ``--dup_species_proportion``,
       ``--dup_species_num``, ``--deepvar``
     - 50, 0, 0, 2, 1
     - Duplication detection, as in GD_Detector. Use the same values as there.

Also accepts ``--threads``, ``--output_dir`` (default ``gd_loss_tracker/``),
``--skip_trees_with_unmapped_genes``, ``--skip_trees_with_errors``.

**Outputs.** ``gd_loss.csv`` (one row per GD and species: A/B gene lists and counts,
``Species final loss type`` 2_2 / 2_1 / 2_0, ``Lost copy``, numeric paths),
``gd_loss_events.tsv`` (one row per copy-resolved loss event), ``gd_loss_node_summary.tsv``
(loss transitions per species-tree node in ``P2_0/P2_1/P1_0``),
``numed_sptree.nwk``. Join with GD_Detector on ``Tree ID`` + ``GD node``, not on ``GD ID``.

**Tested limits.** On simulated WGDs with incomplete lineage sorting, the per-species loss call
(2_1 or 2_0) had precision 0.856 at recall 1.000, while simply counting
the genes of each species in the family gave precision 1.000 and recall 0.994. Which copy (A or
B) was lost had precision of about 0.5 under incomplete lineage sorting. In families without
incomplete lineage sorting all calls were correct. **To ask whether a species lost a copy, count
its genes in the family**; read ``Lost copy`` and the loss node as unreliable when incomplete
lineage sorting is likely. A check that removes the over-calls was tested and not added, because
it was no better than gene counts.


Hybridization and subgenomes
----------------------------

Hybrid_Tracer
~~~~~~~~~~~~~

Runs HyDe (phylogenetic invariants) on gene sets derived from duplications and summarizes the
admixture-compatible triplets. The output is descriptive: it is not evidence of hybrid origin
on its own (see Tested limits).

Both modes write ``gd_filters.json`` with counts before and after GD screening
and the first reason for each exclusion. Among outgroup copies within 10\ :sup:`−12`
of the minimum distance, select the most callable bases (A, C, G, T), then
the first original gene ID in lexical order. The run log reports ties.

**Integrated focal analysis (exploratory).** Supply the same four inputs and add
``--integrated --mrca_node A,C`` to rotate three focal species through the hybrid role.
For larger clades, ``--lineage_map`` assigns every focal species to one of three monophyletic
groups (species and lineage, tab-separated). Each trio contains one member of each group.
Choose a fixed ``--outgroup_species`` outside the shared duplication history. The automatic
choice is the nearest mapped external species by topology and cannot verify that assumption.

At this one node the GD screen accepts one shared species and unlimited depth by default,
without the node count or asymmetry requirement. Each complete quartet comes from a single
resolved daughter plus the outgroup. Only complete A/C/G/T columns enter HyDe. Each gene
must belong to just one family. The tree and alignment lists must cover the same families.
Five groups of whole families are balanced by total usable quartet sites. Use ``--gene_blocks``
(gene ID and block ID, tab-separated) to keep linked units together. Set ``--split_groups 1``
to concatenate once.

**Replication test.** For each direction, order the one-sided HyDe P values
of the *K* planned groups. The rank *r* is the smallest integer greater than half of *K*.

.. image:: figures/method-groups.svg
   :alt: A strict majority requires floor of K over two plus one groups. Multiply the r-th smallest P value by K minus r plus one and cap at one.
   :class: method-equation

For five groups, the required rank is three. Multiply the third-smallest P value by three and cap at one.
Missing or invalid results and nonpositive Z scores contribute P = 1.
Fewer than *r* valid results make a direction untestable. Holm correction
covers all planned directions across trios. Shared family selection and
systematic copy loss can bias the underlying tests.

**Origin models.** For each direction, select families independently of
the GD and HyDe results. Require two to four genes from H and one to four
from each of P1, P2 and the outgroup. The four-copy limit applies to this
comparison only. Integrated analysis returns ``insufficient_data`` below
20 resampling units. Standalone Hybrid_Event warns below 20 and can still
fit the models. The default is 500 resamples (``--n_boot``). Both
``--threads`` and ``--seed`` default to one.

Read ``hybrid_summary.txt`` and ``hybrid_results.tsv``. Use ``--visualize`` for group-level
SVG and PDF figures. The default screen described below has a separate output format.

**Ordinary HyDe screen.** Apply the GD_Detector filters. At each mapped
node, count the relaxed AABB, AXBB and AABX events. Require at least ten
in total, with AXBB and AABX together representing at least 10%.
Specifying a node does not bypass this screen.

By default, search the sister lineage in order of topological distance.
Within each batch, group events by the first usable outgroup species.
Remove duplicate gene-ID columns from each matrix. For *k* reference
species below the focal node and *r* actual matrix rows including the
outgroup, require at least min(*r*, max(4, *k* + 1)) occupied rows per column.
If the matrix contains only four of six expected rows, a column containing
all four passes this step. HyDe still needs a usable species trio and outgroup.

**Why a duplication may yield no evidence.** The ordinary defaults require
two shared species and a depth difference of at most one edge. Relaxing these
filters does not recover a missing quartet. For example, with two copies
of H in ``((P1,H1),(H2,P2));``, neither daughter contains H, P1 and P2
together. Hybrid_Event can evaluate eligible quintets from the original
families independently of this screen.

**Input.** Gene-tree list, a matching list of alignments (``family_ID<TAB>alignment_path``),
gene-to-species map, species tree. Gene trees must be rooted (e.g. by Phylo_Rooter): a tree whose
root has more than two children is skipped (category ``unrooted_gene_tree``).

.. code-block:: bash

   PhyloTracer Hybrid_Tracer \
     --input_GF_list example_data/15_Hybrid_Tracer/gf.txt \
     --input_Seq_GF_list example_data/15_Hybrid_Tracer/gf_aln.txt \
     --input_sps_tree example_data/15_Hybrid_Tracer/sptree.nwk \
     --input_imap example_data/15_Hybrid_Tracer/gene2sps.imap

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--input_Seq_GF_list FILE``
     - required
     - Alignment list with the same family IDs.
   * - ``--input_sps_tree FILE``
     - required
     - Species tree (bifurcating).
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--mrca_node SP1,SP2``
     - all nodes
     - Analyse only the duplication node at the MRCA of the two species (first valid pair).
   * - ``--outgroup_species SP``
     - automatic
     - Outgroup species for the node chosen with ``--mrca_node``; requires it (exit 2 without).
   * - ``--gd_support``, ``--subclade_support``, ``--dup_species_proportion``,
       ``--dup_species_num``, ``--deepvar``
     - 50, 0, 0, 2, 1
     - Duplication detection, as in GD_Detector.
   * - ``--split_groups INT``
     - 1
     - Number of batches for HyDe. Nested duplications at the same node share gene columns; the same genes can then enter several
       batches (and the test of each), so the batches are not independent samples of sites.

Also accepts ``--output_dir`` (default ``hybrid_tracer/``) and
``--skip_trees_with_unmapped_genes``.

**Outputs.** ``hyde_out.txt`` (every HyDe test: ``Outgroup``, ``P1``, ``Hybrid``, ``P2``,
``Zscore``, ``Pvalue``, ``Gamma`` and the site-pattern counts), ``hyde_filtered_out.txt`` (tests
rejected by the Benjamini-Hochberg procedure at a false discovery rate of 0.05 over
all tests of the run, with \|Z\| not the sentinel 99999.9 and 0 < gamma < 1), ``hyde_summary.txt`` (counts of
nodes, events, triples and the filter used; per node a ``note`` saying why it gave no HyDe test), ``hyde_event_assignments.tsv`` (which duplication
went to which node and outgroup), ``hyde_gene_matrices_unified.csv``, ``numed_sptree.nwk``.
Of the two candidate parents, ``P1`` is the one whose species name sorts first, whatever the
order of the species tree in the Newick file. ``Gamma`` is HyDe's estimate of the fraction of the
hybrid's genome from ``P1`` (the weight of the ((P1, Hybrid), P2) topology); the ``P2`` fraction
is 1 - ``Gamma``.

**Tested limits.** In a pre-registered simulation test (2026-12-10; 7 scenarios, 10 replicates
each, 1,000 families, base condition; PhyloTracer commit 3dfdf4fd, phyde 1.0.2), Hybrid_Tracer
made a call (a row of ``hyde_filtered_out.txt`` naming one of the two tested species as a hybrid
of the two candidate parent lineages) in 22/50 = 0.44 (95 % interval 0.300-0.587) replicates
without allopolyploid origin (autopolyploidy, a diploid with one or two ancestral WGDs,
introgression into a diploid) and in 17/20 = 0.85 (0.621-0.968) replicates with a true
allopolyploid origin. Its output is a summary and visualisation of HyDe output on GD-derived
gene sets, not evidence of hybrid origin on its own. That test used a per-run Bonferroni filter;
re-filtering its raw output with the Benjamini-Hochberg filter of this version gave calls in
17/50 replicates without and 17/20 with an allopolyploid origin. ``hyde_out.txt`` keeps every
raw P-value for another correction.

A second pre-registered test (2026-12-13; new simulations of the same 7 scenarios, 10 replicates
each, Benjamini-Hochberg filter) compared ``--dup_species_num 1 --deepvar 100`` with the defaults
on the same gene trees: calls in 19/20 instead of 15/20 replicates with and 20/50 instead of
17/50 without an allopolyploid origin (six-species clade with a two-species hybrid lineage), and
19/20 and 21/50 instead of 19/20 and 19/50 for a three-species clade (one hybrid species). The
relaxed settings trade specificity for sensitivity; the defaults are unchanged.

A third pre-registered test (2026-12-13; new seeds; three scenarios with and six without an
allopolyploid origin, among them introgression into a diploid and into one copy of a retained WGD;
20 replicates each) gave, at the defaults, calls in 68/120 (six-species clade) and 70/120
(three-species clade) replicates without an allopolyploid origin; the true hybrid was named in 35/60
and 38/60 replicates with one, and a wrong hybrid in 32 and 5 of these 60. The two introgression
scenarios gave calls in 19-20 of 20 replicates at every GD setting tested.


In integrated runs, ``P_tail`` retains a valid HyDe P value or recomputes a
rounded zero from a positive Z with the one-sided normal tail. The original
``Pvalue`` is preserved. Check ``event/fit_diagnostics.tsv`` for model convergence.

Hybrid_Event
~~~~~~~~~~~~

Asks where the duplicated genes of a candidate polyploid H come from, given two candidate parents
P1, P2 and an outgroup species E, and calls a class of origin only when the data separate it from
the other classes.

**Hypotheses.** Eleven, in four classes: ``allopolyploid_P1xP2`` (allo: one copy from each parent
lineage); ``one_parent_unsampled`` (ghost1/ghost2: one copy from P1 or P2, the other from an
unsampled lineage; p1stem/p2stem: the other copy from the stem of P1 or P2); ``autopolyploid``
(auto1/auto2: duplication on the H lineage after its split from P1 or P2);
``no_hybrid_specific_event`` (dip1/dip2: H sister to P1 or P2, copies from one duplication shared
with both parents; dip1_2w/dip2_2w: two nested shared duplications).

**Family-weighted inference.** A family needs two H genes and one each
from P1, P2 and E. Eligibility does not require a detected duplication.
Prune the rooted gene tree to each eligible quintet. Within family *f*,
count all eligible quintets and those with topology *t*. Divide the
second count by the first so each family has total weight one.

.. image:: figures/method-quintets.svg
   :alt: Weight each topology by its frequency within its family. Sum weighted log probabilities over families and topologies.
   :class: method-equation

For each model *M*, the multispecies coalescent gives rooted topology
probabilities at branch lengths θ in coalescent units. The optimizer
clips log lengths to the interval [−7, 3] before exponentiation. Maximize the
composite log likelihood with six Nelder–Mead starts. Before taking logarithms,
floor topology probabilities at 10\ :sup:`−300`. Overlapping quintets
within a family are dependent.

**Support.** Resample families or ``--gene_blocks`` blocks 500 times by
default. Keep the fitted lengths fixed. Each resample divides its vote
equally among tied best scores. Relative and absolute tolerances are
10\ :sup:`−12` and 10\ :sup:`−10`. At the cumulative support boundary,
retain ties in both resampling support and fitted score.

Only finite, converged starts contribute. The comparison stops if any model
has no successful start. See ``hybrid_event_fits.tsv`` for the successful and
failed starts, total iterations and tied resamples. The support set takes hypotheses in order of
support (ties by composite likelihood) until their supports add up to at least 0.95; the call is its
class if all members share one class, else ``undetermined``.

**Not identifiable in principle.** A duplication shared by P1, P2 and H whose second copy was lost
in P1 and P2 gives the same model as an unsampled parent attached at that point, so the classes
``no_hybrid_specific_event`` and ``one_parent_unsampled`` cannot be separated in that case. Without
subgenome labels, which H copy came from which parent is not identifiable; with
``--subgenome_labels`` (e.g. from synteny) the oriented hypotheses ``[A=X]`` / ``[B=X]`` are fitted.
X and Y are the two H copies of a hypothesis, as named in the ``description`` column: X is the copy
sister to P1 in allo, ghost1 and p1stem and the copy sister to P2 in ghost2 and p2stem, so
``ghost2[A=X]`` means that the copy labelled A came from P2.

.. code-block:: bash

   PhyloTracer Hybrid_Event \
     --input_GF_list example_data/18_Hybrid_Event/gf.txt \
     --input_imap example_data/18_Hybrid_Event/gene2sps.imap \
     --hybrid Ha --parents P1a P2a --outgroup_species E --root_species O

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--hybrid SP``
     - required
     - Candidate polyploid.
   * - ``--parents SP1 SP2``
     - required
     - The two candidate parents.
   * - ``--outgroup_species SP``
     - required
     - Outgroup species outside (H, P1, P2).
   * - ``--root_species SP``
     - none
     - Root every tree on this species (genes must be monophyletic; may be the outgroup species).
       Without it, trees must be rooted; unrooted trees are skipped.
   * - ``--subgenome_labels FILE``
     - none
     - ``gene_id<TAB>label`` for H genes, exactly two label values; only pairs with different
       labels are used. Only genes of ``--hybrid`` are used; other lines give a warning.
   * - ``--gene_blocks FILE``
     - none
     - ``gene_id<TAB>block_id``; blocks are resampled instead of families. A family goes to the
       block of its first H gene ID in sorted order (with ``--subgenome_labels``: the first labelled
       H gene); a used family whose first H gene has no block is its own unit (one WARNING with the count; an error if this holds for
       every used family).
   * - ``--max_copies INT``
     - 4
     - Skip a family with more genes than this of H, either parent or the outgroup (quintets grow
       as the product of copy numbers).
   * - ``--n_boot INT``
     - 500
     - Bootstrap resamples (minimum 100).
   * - ``--seed INT``
     - 1
     - Random seed.
   * - ``--threads INT``
     - 1
     - Processes for the fits; results do not depend on it.

Also accepts ``--output_dir`` (default ``hybrid_event/``) and ``--skip_trees_with_unmapped_genes``.

**Outputs.** ``hybrid_event_call.txt`` (call, support set, best hypothesis, families used and
skipped, bootstrap; a ``warning`` line below 20 resampling units, i.e. used families or ``--gene_blocks`` blocks, see :doc:`limitations`), ``hybrid_event_hypotheses.tsv`` (rank, hypothesis, class, support,
in_support_set, composite_loglik, delta_loglik, fitted lengths, description; the fitted lengths are
not branch-length estimates, see :doc:`limitations`),
``hybrid_event_families.tsv`` (per family: used or reason for skipping, quintets, block).

**Tested.** Pre-registered simulation test (15 histories × 20 replicates × 1,000 families; true and
IQ-TREE trees; with and without subgenome labels; 1,200 analyses). Wrong calls were at most 1 of 20
in 14 of the 15 histories in every mode. In one history (allopolyploid with heavy loss and biased
fractionation, only 2-15 usable families per replicate) 2 of 20 calls were wrong in every mode; see
:doc:`limitations`. Correct allopolyploid calls with IQ-TREE trees (unlabelled / labelled): 18-20 / 20
of 20 at default ILS, 3 / 19 of 20 with all branches halved. Without labels the call is often
``undetermined`` where the labelled run is right (two shared WGDs: 2 vs 20 of 20). Introgression from
P2 into H (30 %, not modelled): 1 of 20 wrong without labels, 0 with labels. Peanut (*A. hypogaea*,
parents *A. duranensis* and *A. ipaensis*, outgroup *Medicago* or *Glycine*): ``allopolyploid_P1xP2``,
support 1.000; labelled ``[A=X]`` (A subgenome from *A. duranensis*). An independent implementation
of the likelihood gave the same call in 587 of 600 analyses (0.978; the pre-registered bar was 0.98,
not met); the differences are replicates with support near 0.95 and 19 of 6,600 fits (0.3 %) in which
one of the two optimizers stopped in a worse local optimum (up to 8 log-likelihood units, in both
directions). Runtime: 200 families, 987 s on 1 thread, 330 s on 8 threads, 0.3 GB.


HaploFinder
~~~~~~~~~~~

Extracts gene pairs between two species (typically a diploid relative, species A, and a
polyploid or hybrid, species B) from rooted gene-family trees, colours each pair by whether it
comes from a speciation node or from across a duplication, and draws them on a
chromosome-level dotplot. Also lists candidate conversion-like zones and can draw a
microsynteny plot of one region, and assigns the polyploid's genes to subgenomes (see below).

**Pairs and colours.** Red pairs come from speciation nodes (support ≥ ``--pair_support``);
blue pairs are genes of A and B in opposite child clades of a duplication node (node and both
children with support ≥ ``--gd_support``; of nested duplication nodes the independent
innermost ones are used). ``Raw_pair_color`` keeps this gene-tree colour. ``Pair_color`` is the
colour after chromosome projection, used by the dotplot: each chromosome pair is labelled
``primary`` (red) or ``homeologous`` (blue) from the whole-genome pattern. Projection uses, in
order, explicit A/B/D chromosome suffixes shared by both genomes (speciation anchors on the
same-suffix chromosome for at least 60 % of donor chromosomes, and no other suffix group with at least
1.15 times the same-suffix anchor density, the margin a density-based mapping needs over its
runner-up; otherwise every pair is ``ambiguous`` and a warning is logged; disjoint suffixes such as
1S vs 1A/1B are treated like names without suffixes),
numeric ``N -> kN`` chromosome numbering (whole-genome offsets, used when the speciation anchors
support one offset by the same 1.15 margin and 60 % donor coverage; numeric names whose subgenomes
are not ``N -> N + k*n``, e.g. interleaved, go to the matching below), and otherwise normalized anchor
coverage with a one-to-one matching: matched pairs are ``primary``; a species-B chromosome left
unmatched is ``homeologous`` only to the species-A chromosome with the most shared anchors, if
that support is at least 1.15 times the next one; every other chromosome pair (for example the
partners of a translocation) is ``ambiguous`` and keeps its raw colour.

**Input.** Gene-tree list (rooted), gene-to-species map, species tree, and for each of the two
species a gene position table (6 columns, WGDI style) and a chromosome table (WGDI lens); see
:doc:`input_files`. An unrooted gene tree (root with more than two children) is skipped (category
``unrooted_gene_tree``); root such trees first, for example with Phylo_Rooter. A node with one child
is removed when the tree is read, as in every command (before, such a tree stopped the run).

.. code-block:: bash

   PhyloTracer HaploFinder \
     --input_GF_list example_data/17_Haplofinder/gf.txt \
     --input_imap example_data/17_Haplofinder/gene2sps.imap \
     --input_sps_tree example_data/17_Haplofinder/sptree.nwk \
     --species_a ard --species_b arh \
     --species_a_gff example_data/17_Haplofinder/ard.gff \
     --species_b_gff example_data/17_Haplofinder/arh.gff \
     --species_a_lens example_data/17_Haplofinder/ard.lens \
     --species_b_lens example_data/17_Haplofinder/arh.lens

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list (rooted trees).
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--input_sps_tree FILE``
     - required
     - Bifurcating species tree for single-reference analysis. The panel uses species membership.
   * - ``--species_b``
     - required
     - Target species code in the gene map, usually the polyploid.
   * - ``--species_b_gff``
     - required
     - Target positions with chromosome, gene ID, start, end, strand and gene order (six tab-separated columns).
   * - ``--species_b_lens``
     - required
     - Chromosome and gene count (WGDI lens).
   * - ``--species_a``
     - single-reference only
     - Reference species code in the gene map, typically a diploid relative.
   * - ``--species_a_gff``
     - single-reference only
     - Six-column reference positions in the same format as the target.
   * - ``--species_a_lens``
     - single-reference only
     - Reference chromosome and gene count.
   * - ``--reference_panel FILE``
     - none
     - Experimental alternative to the three species A arguments. Supply at least two rows
       with reference code, positions file and lens file separated by tabs. Paths are relative
       to the panel file. See the HaploFinder section of the README for interpretation.
   * - ``--evidence_support TYPE``
     - unknown
     - Panel support type for singleton grading. Use one numeric label per branch.
       Choices are ``unknown``, ``bootstrap``, ``ufboot``, ``fasttree`` and ``posterior``.
   * - ``--synteny FILE [FILE ...]``
     - none
     - Additional position links for the panel.
   * - ``--panel_alignments FILE``
     - none
     - Tab-separated family ID and aligned DNA FASTA path for descriptive site counts in the panel.
   * - ``--gd_support NUM``
     - 50
     - Minimum support of duplication nodes used for blue pairs (0-100); 0 = no check (unknown
       supports accepted).
   * - ``--pair_support NUM``
     - 50
     - Minimum support of speciation nodes used for red pairs (0-100); 0 = no check (unknown
       supports accepted).
   * - ``--visual_chr_a``, ``--visual_chr_b``
     - all
     - Chromosome list (one per line): draw only these chromosomes. Plotting only; either may be
       given alone.
   * - ``--size FLOAT``
     - 0.0005
     - Dot size in the dotplot.
   * - ``--min_shared_pairs INT``
     - 5
     - Minimum pairs between two chromosomes to infer their projection.
   * - ``--min_conv_pairs INT``
     - 10
     - Minimum pairs on a chromosome pair to scan it for conversion-like zones.
   * - ``--min_conv_run INT``
     - 5
     - Minimum zone length in genes (the smaller of the distinct species-A and species-B gene
       counts).
   * - ``--micro_region CHR:START-END``
     - none
     - Draw a microsynteny plot of this species-B region (see below).
   * - ``--micro_parent_region CHR:START-END``
     - automatic
     - Species-A region of the microsynteny plot.
   * - ``--micro_synteny FILE [FILE ...]``
     - none
     - Collinearity files for the grey links and the automatic region choice.
   * - ``--micro_parent2 SP``, ``--micro_parent2_gff FILE``, ``--micro_parent2_region CHR:START-END``
     - none
     - A second parent drawn below species B (needs ``--micro_region``; no lens file needed).
   * - ``--micro_scale {bp,gene}``
     - bp
     - x axis of the microsynteny plot: gene positions (``bp``) or equal-width gene columns aligned on
       species B (``gene``).
   * - ``--hyb_sps``, ``--parental_sps``, ``--input_fasta``
     - none
     - Subgenome assignment and FASTA partitioning; see the subgenome section below.

Also accepts ``--output_dir`` (default ``haplofinder/``) and
``--skip_trees_with_unmapped_genes``. Species of the gene trees that are not in the species tree
are reported with a warning and the trees are kept. Names given to ``--species_a``,
``--species_b``, ``--hyb_sps`` or ``--parental_sps`` that are not in the gene-to-species map are an
input error (exit code 2). Chromosomes missing from a lens file are left out of the analysis
(projection ``.``, no zone scan), not only from the dotplot.

**Outputs.**

- ``haplofinder_output.tsv``: comment lines starting with ``#``, then one row per pair with
  17 columns: ``<A>_gene``, ``<B>_gene``, ``<A>_chr``, ``<B>_chr``, ``<A>_start``, ``<A>_end``,
  ``<B>_start``, ``<B>_end``, ``Raw_pair_color``, ``Pair_color``, ``Projection_type``
  (``primary``, ``homeologous``, ``ambiguous`` or ``.``), ``Pair_type`` (``Orthologs`` for red,
  ``Paralogs`` for blue raw pairs), ``Homeologous_exchange_direction`` (``<other>_to_<A>`` /
  ``<A>_to_<other>`` only for signal-colour pairs inside a ``Gene_conversion_zone`` of a primary /
  homeologous projection, the subgenomes named by their parents: ``<A>`` the species-A-derived one,
  ``<other>`` the second name of ``--parental_sps`` when it lists species A and one other species,
  otherwise the word ``other``; e.g. ``ari_to_ard``. These names are unrelated to the A/B letters of
  ``<B>_subgenome``, which follow the sorted parental names. ``.`` for every other pair, including
  single pairs and pairs without a projection), ``Gene_conversion_zone`` (zone ID), ``Gene_conversion_chr_pair``,
  ``Gene_conversion_signal_run`` (zone length in genes), ``<B>_subgenome`` (``.`` without
  subgenome assignment). ``<A>``/``<B>`` are the species names.
- ``haplofinder_pairs_dotplot.pdf`` and ``haplofinder_pairs_dotplot.png``: the dotplot coloured
  by ``Pair_color``.
- With ``--micro_region``: ``microsynteny_<chr>_<start>_<end>.pdf`` and ``.tsv``, and the same
  plot as JCVI input files ``.blocks``, ``.bed`` and ``.layout`` (see below).
- With ``--input_fasta``: ``split_assignment.tsv`` (``gene_id``, ``subgenome``, ``chromosome`` for
  every FASTA gene with a label), ``split_subgenome_<label>.fasta`` per label (genes without a call or
  with conflicting labels are not written, so there is no ``split_subgenome_unknown.fasta``) and
  ``split_summary.txt`` (counts: ``input_fasta_total``, ``assigned_total``, ``skipped_unassigned``
  (no call, conflicting calls included), ``subgenome_<label>`` per label).

**Candidate conversion-like zones.** For each chromosome pair with a confident projection and at
least ``--min_conv_pairs`` pairs, pairs are split into collinear chains (consecutive pairs at
most 50 genes apart on both genomes). A zone is a run of signal-colour pairs (``Raw_pair_color``
blue on a primary projection, red on a homeologous one) of at least ``--min_conv_run`` genes with
background-colour pairs of the same chain on both sides (a run near a species-B chromosome end
needs background on the inner side only). No significance test is made. The zones are
candidates for follow-up (read coverage, SNP evidence), not detected conversions; see Tested
limits. Zones and directions assume that both parents are in the gene tree: without the other
parent, the loss of a species-A-derived copy and an exchange in either direction all give red
pairs on the homeologous projection (false zones, reversed directions). With ``--parental_sps``
the pairs of a gene tree that lacks a parental species are written and drawn but not scanned;
without it a warning is logged and every pair is scanned.

**Microsynteny plot of one region.** ``--micro_region`` draws the species-A region on top, the
species-B region in the middle and the optional second parent below. Genes are boxes with a thin
dark outline (none on boxes narrower than 1 pt, as in very dense tracks), coloured by the strand
column of the gene position table as drawn (dark: pointing right, light: pointing left, i.e. ``+`` /
``-`` on a track drawn left to right; the strand must be ``+`` or ``-``: anything else, for example
``1``/``-1``, is drawn mid grey and written ``.`` to the ``.bed`` file, without a message); links are
filled ribbons from one gene box to the other. Each parent-gene /
species-B-gene pair is decided at its lowest common ancestor L in the gene tree:

- blue: GD paralog, L is a qualifying GD node;
- red: GD ortholog, L is a speciation node supported at ``--pair_support`` below a qualifying GD
  node;
- grey: a syntenic pair from ``--micro_synteny`` (MCScanX ``.collinearity``, JCVI
  ``.anchors``, WGDI blocks or two-column gene pairs, see :doc:`input_files`; one file may hold
  both parents), drawn underneath.

A qualifying GD node is a supported duplication node (node and both children at ``--gd_support``)
whose two children both contain species B and whose species all lie within the species-tree clade
of species B and the parents (species A, ``--micro_parent2`` and ``--parental_sps`` if given), so
older duplications shared with species outside that clade are not used; with one parent that is
species B's closest relative, name the other parent with ``--micro_parent2`` or ``--parental_sps``,
otherwise the polyploidy GD (which also holds the other parent) is excluded. Nested duplications
need no extra rule. A pair whose L is another duplication (for example one of the parent lineage
only) or an unsupported node gets no colour, and speciation pairs outside every qualifying GD node
(for example in a single-copy family) are not red, so the red links are not the dotplot's red
pairs. A pair coloured differently in different gene trees takes the majority colour; a tie leaves
it uncoloured (counted in the ``# summary`` lines). Unless ``--micro_parent_region`` / ``--micro_parent2_region`` is
given, a parent region is the span of the longest collinear chain (pairs at most 50 genes apart)
on the parent chromosome with the most partners of the region's genes: syntenic partners when
``--micro_synteny`` pairs the region with that parent, otherwise the red and blue partners (a
warning is logged). Regions are written ``chr05:540000-1200000`` or ``chr05:0.54-1.2Mb``
(``k``/``kb``/``M``/``Mb``; a unit after END applies to both numbers). The ``.tsv`` has one row
per drawn link (species-B gene and position, parent, parent gene and position, colour,
``syntenic``), ``# summary`` lines with per-parent red / blue / grey counts and partners outside
the drawn region, and ``# region`` lines with each track's region, gene count, orientation and
how it was chosen. A parent track whose pairs run opposite to species B is drawn right to left
(label END-START); there ``+`` genes point left and are drawn light, ``-`` genes dark, and the
legend says so (the ``.bed`` file keeps the strand of the table).

``--micro_scale gene`` draws every gene in an equal-width column, in position order (right to left
on a reversed track), so that small genes and gene order are visible in gene-dense regions;
distances and gene lengths are then not to scale. The columns are aligned on species B: for each
parent, the longest chain of its links to species B (grey, red and blue alike) that is one-to-one
and does not cross is drawn vertical; parent genes between two chain links take species B's columns
between them in order, and those that do not fit get extra columns just before the next chain link
(at the end after the last one), shared by both parents. Every gene of every track is drawn, in
order. Links off the chain stay slanted and mark rearranged or extra (for example duplicated)
partners. The track orientation is the same as with ``bp``. Links, their colours, the ``.tsv`` and
the JCVI files do not depend on the scale.

The JCVI files re-draw the plot with ``python -m jcvi.graphics.synteny <stem>.blocks <stem>.bed
<stem>.layout`` (JCVI is not needed by PhyloTracer). ``.blocks`` has one row per drawn link,
columns species B, species A and the second parent (``.`` where a row has no gene); red and blue
rows carry their colour as JCVI highlight prefix (``#d7191c*``, ``#2c7bb6*``), grey rows none.
``.bed`` lists every drawn gene (sequence name ``<species>_<chromosome>``, 0-based start, strand);
``.layout`` places the tracks as in the PDF. JCVI draws each track from its first to its last linked
gene and orients it against species B by itself, so its figure can be shorter than the PDF.

.. code-block:: bash

   PhyloTracer HaploFinder \
     --input_GF_list example_data/17_Haplofinder/gf.txt \
     --input_imap example_data/17_Haplofinder/gene2sps.imap \
     --input_sps_tree example_data/17_Haplofinder/sptree.nwk \
     --species_a ard --species_b arh \
     --species_a_gff example_data/17_Haplofinder/ard.gff \
     --species_b_gff example_data/17_Haplofinder/arh.gff \
     --species_a_lens example_data/17_Haplofinder/ard.lens \
     --species_b_lens example_data/17_Haplofinder/arh.lens \
     --micro_region chr01:94-94.8Mb --output_dir haplofinder_micro

The bundled example has only 100 gene trees, so this region gets a handful of links and a short
automatic parent region; with sparse data give ``--micro_parent_region``. The showcase figures
of peanut regions (both parents, whole-genome synteny) were the top 0.2 % of 1,201 scanned
60-gene windows by colour purity; the genome-wide median purity of the expected colours was
0.750, so a typical region is less clean than a showcase.

**Subgenome assignment** (``--hyb_sps``, ``--parental_sps``, ``--input_fasta``).

With ``--hyb_sps`` and ``--parental_sps`` every gene of the polyploid is assigned from the gene
trees:

- Only gene trees that contain every parental species are used; in other trees no gene of the
  polyploid is assigned.
- From the gene, the walk goes up the input tree, skipping duplication nodes and nodes added only
  to resolve a polytomy. A node is a speciation node for the gene when the clade holding the gene
  shares no species with the rest of the node; at an input polytomy this is decided on all its
  members, so the result does not depend on the input order (a polytomy holding the gene and both
  parents gives no call; one holding the gene and genes of one parent gives that parent). At each
  speciation node the sister clade is inspected: no parental gene, continue
  upwards; exactly one parental species (non-parental species are ignored), assign that parent's
  label; two or more parental species, no call. Reaching the root gives no call.
- Parental genes met at duplication nodes are not used, so an exchanged copy that branches just
  outside its homoeolog's clade gets the label of the other parent. Supports and branch lengths
  are not used (``--gd_support`` and ``--pair_support`` do not filter assignments).
- A gene labelled differently in different trees is ``unknown``. Labels follow the parental names
  sorted as text (``--parental_sps "ARI ARD"`` gives ARD = A, ARI = B).

The label is written in the ``<B>_subgenome`` column of ``haplofinder_output.tsv`` and, with
``--input_fasta``, in the ``split_*`` files.

**Accuracy of subgenome assignment.** With a chromosome-level assembly whose chromosomes are
labelled by subgenome, use chromosome position: it is more accurate. In peanut (*A. hypogaea*
Tifrunner; also the development data), scored against A/B diagnostic SNPs (Bertioli et al. 2019),
HaploFinder assigned 56 % of genes, 92.7 % correctly; chromosome position was 97.5 % correct on all
genes, and replacing position by HaploFinder wherever it made a call lowered accuracy to 93.9 %. Where
the two disagreed HaploFinder was right in 12 % of cases. In held-out simulations (three
divergence / incomplete-lineage-sorting levels, IQ-TREE trees) HaploFinder plus position fallback
was 1.2-3.1 points less accurate than position when chromosome labels are correct; it was more
accurate only when homoeologous exchanges moved more than about 2-5 % of genes between subgenomes.
Without chromosome labels it was not more accurate than taking the progenitor with the higher
sequence identity (3-5 points lower over all genes, mainly because it calls fewer genes). 44 % of
peanut genes got no call (22 % in no gene tree, 14 % without a speciation node with a single parent
in the sister clade, 5 % in trees lacking a parent); genes in exchanged regions were called less
often (31 % vs 62 %). Pooling the labels over synteny blocks raised agreement with chromosome labels
(0.907 to 0.979) but overwrote homoeologous exchanges, so it is not offered. Use HaploFinder labels to
flag candidate exchanged genes for checking with SNP or read evidence, not to overwrite chromosome
labels genome-wide.

**Extinct progenitors.** Subgenome assignment needs the progenitor lineages in the gene trees. With
an unduplicated relative as ``--species_a``, the red and blue pairs already say, for each reference
gene, which polyploid copy is its sister (red) and which is not (blue); use both colours (red alone
drops the non-sister copy; gene-tree errors lose part of the pairs in which both copies were kept:
maize against sorghum, both-kept share 0.13 in red pairs, 0.24 with red and blue, 0.28 with
DIAMOND best hits). Counting red against blue pairs per homoeologous block pair separated the
subgenomes in simulation only when one progenitor was clearly closer to the reference and
incomplete lineage sorting was low; with equally related progenitors there is nothing to recover,
and votes from one gene tree are not independent. Branch-length (distance) votes and differences in
gene retention between subgenomes did not assign subgenomes; for fractionation-based subgenome
splits use synteny tools (for example WGDI) or published assignments.

**Tested limits.**

- Conversion-like zones, held-out simulation (four synthetic genome layouts not used for tuning;
  colour level): 0.945 of zones overlapped a true tract; tracts of ≥ 10 genes were found in
  0.935 of cases, tracts of 10-19 genes in 0.81 and of 5-9 genes in only 0.39; genomes without any
  conversion had 0.82 false zones each (0.13-1.40 by layout, more when gene-tree colour errors are
  clustered); zone boundaries were off by a median of 3 genes, and a long tract can appear as
  several zones. Conversions that put the other parent's sequence on species B's own subgenome
  ("blue islands") are mostly invisible (1 of 33 found), because the gene tree places the
  converted copy with the other parent. The defaults were chosen on peanut data, where all 13
  reported zones overlapped a tract of genes with SNP-inferred subgenome origin differing from
  their chromosome and 6 of 10 such tracts of ≥ 10 genes were found; that is not an independent
  validation. No real data set with independently known conversions was tested.
- Chromosome pairs without a confident projection (for example translocation partners) are not
  scanned; a species-B chromosome made of two species-A chromosomes in similar proportions
  (fusion) is not scanned against either when names have no ``N -> kN`` or suffix structure; a
  second species-A-like chromosome (fission) is labelled homeologous to its donor.
- Microsynteny: links come only from gene trees with a qualifying GD node, so regions whose genes
  are in few gene trees have few links; above about 200 genes on a track, gene boxes merge and
  links overlap (a warning is logged): choose a smaller region. A second parent costs one more
  pass over the gene trees.


Visualizers
-----------

The visualizers draw the results of other commands. They need PyQt5 (``pip install
"PhyloTracer[viz]"``; on a server set ``QT_QPA_PLATFORM=offscreen``). In tests, every number they
read equalled the tables written by GD_Detector and GD_Loss_Tracker.

Tree_Visualizer
~~~~~~~~~~~~~~~

Draws each gene tree with coloured annotation columns for its genes, an optional heat map and
optional GD marks, and (with a species tree and a family map) the species tree with the families
that duplicated at each node.

.. code-block:: bash

   PhyloTracer Tree_Visualizer \
     --input_GF_list example_data/09_Tree_Visualizer/GF_ID2path.visual20.imap \
     --input_imap example_data/09_Tree_Visualizer/gene2sps.imap \
     --gene_categories example_data/09_Tree_Visualizer/Family.imap example_data/09_Tree_Visualizer/Order.imap \
     --input_sps_tree example_data/09_Tree_Visualizer/sptree.nwk \
     --heatmap_matrix example_data/09_Tree_Visualizer/heatmap_matrix.txt \
     --visual_gd

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_GF_list FILE``
     - required
     - Gene-tree list.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--gene_categories FILE [FILE ...]``
     - none
     - ``gene_ID<TAB>label`` files, one annotation column each. An optional first line
       ``gene_id<TAB>Title`` sets the column title. Gene IDs are matched exactly. The first file
       is also the family map of the species-tree figure.
   * - ``--keep_branch {0,1}``
     - 0
     - 1 = draw branch lengths; otherwise tips are aligned.
   * - ``--tree_style {r,c}``
     - ``r``
     - Rectangular or circular layout.
   * - ``--input_sps_tree FILE``
     - none
     - Species tree; required with ``--visual_gd`` and for the species-tree figure.
   * - ``--heatmap_matrix FILE``
     - none
     - Numeric matrix with gene IDs as row names (tab-separated ``.txt``/``.tsv``, or ``.csv``,
       ``.xls``, ``.xlsx``); values in 0-100. A gene that is not a row gets empty cells.
   * - ``--visual_gd``
     - off
     - Mark GD nodes on the gene trees.
   * - ``--gd_support``, ``--subclade_support``, ``--dup_species_proportion``,
       ``--dup_species_num``, ``--deepvar``
     - 50, 0, 0, 2, 1
     - GD rule of GD_Detector, used by ``--visual_gd`` and the species-tree figure.

Also accepts ``--threads`` (each tree is drawn into its own file), ``--output_dir`` (default
``tree_visualizer/``) and ``--skip_trees_with_unmapped_genes``.

**Outputs.** ``<family_ID>.pdf`` per gene tree; ``genefamily_map2_sptree.pdf`` with
``--gene_categories`` and ``--input_sps_tree``: a family is marked at a species-tree node only for
a GD (GD_Detector rule and thresholds) at which the family has genes in both GD child clades.
An internal node without a support label in a tree that has supports (some IQ-TREE nodes) has an
unknown support and is drawn with the label ``nan``.

GD_Visualizer
~~~~~~~~~~~~~

Draws the GD counts and types of a GD_Detector run on the species tree.

.. code-block:: bash

   PhyloTracer GD_Visualizer \
     --input_sps_tree example_data/11_GD_Visualizer/numed_sptree.nwk \
     --gd_result example_data/11_GD_Visualizer/gd_result_relaxed.txt \
     --input_imap example_data/11_GD_Visualizer/gene2sps.imap

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--input_sps_tree FILE``
     - required
     - The ``numed_sptree.nwk`` of the same GD_Detector run. The run stops with an input error if
       a GD level of ``--gd_result`` is not a node of this tree.
   * - ``--gd_result FILE``
     - required
     - ``gd_result_<mode>.txt`` of GD_Detector.
   * - ``--input_imap FILE``
     - required
     - Gene-to-species map.
   * - ``--output_dir DIR``
     - ``gd_visualizer/``
     - The figure is ``gd_visualizer.pdf``. ``--output PDF`` (one file) is a deprecated alias.

GD_Loss_Visualizer
~~~~~~~~~~~~~~~~~~

Draws the per-node copy states (2-2 / 2-1 / 2-0) and loss counts of a GD_Loss_Tracker run on
the species tree.

.. code-block:: bash

   PhyloTracer GD_Loss_Visualizer \
     --gd_loss_result example_data/12_GD_Loss_Tracker/gd_loss_tracker/parsimony/gd_loss.csv \
     --input_sps_tree example_data/12_GD_Loss_Tracker/gd_loss_tracker/parsimony/numed_sptree.nwk

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--gd_loss_result FILE``
     - required
     - ``gd_loss.csv`` of GD_Loss_Tracker. Keep ``gd_loss_node_summary.tsv`` of the same run next
       to it: node-loss counts are read from it.
   * - ``--input_sps_tree FILE``
     - required
     - The ``numed_sptree.nwk`` of the same GD_Loss_Tracker run.
   * - ``--output_dir DIR``
     - ``gd_loss_visualizer/``
     - The figure is ``gd_loss_visualizer.pdf``. ``--output PDF`` is a deprecated alias.

Without ``gd_loss_node_summary.tsv`` the counts are rebuilt from ``gd_loss_events.tsv`` of the
same run; without both, parsimony counts come from the ``GD loss pattern`` column, which lists
internal nodes only (a warning is logged). Loss counts are written next to internal nodes only.
Rows whose ``Species`` is not a leaf of ``--input_sps_tree`` cannot be drawn; one warning gives
their number and up to five names.

Hybrid_Visualizer
~~~~~~~~~~~~~~~~~

Draws HyDe results on the species tree as heat maps of gamma, one figure per tested hybrid
species (or, with ``--node``, per internal node).

.. code-block:: bash

   PhyloTracer Hybrid_Visualizer \
     --hyde_out example_data/16_Hybrid_Visualizer/hyde_out.txt \
     --input_sps_tree example_data/16_Hybrid_Visualizer/sptree.nwk

.. list-table::
   :header-rows: 1
   :widths: 30 12 58

   * - Option
     - Default
     - Meaning
   * - ``--hyde_out FILE``
     - required
     - ``hyde_out.txt`` or ``hyde_filtered_out.txt`` of Hybrid_Tracer.
   * - ``--input_sps_tree FILE``
     - required
     - Species tree.
   * - ``--node``
     - off
     - One figure per internal node (heat maps of its clade stacked) instead of one per hybrid
       species.

Also accepts ``--output_dir`` (default ``hybrid_visualizer/``). A hybrid of the table that is not a
leaf of the species tree stops the run (names must match exactly); a table without data rows gives a
warning and no figure.

**Outputs.** ``<species>.png`` per tested hybrid species (``<node>.png`` with ``--node``). Legend:
red = focal hybrid or clade, blue = target internal node label (``--node``), yellow = gamma
values, white = tested HyDe combinations. Figures of ``hyde_out.txt`` show every test, not only
the significant ones; they inherit the limits of Hybrid_Tracer. Rows whose ``P1``, ``Hybrid`` or
``P2`` is not a leaf of ``--input_sps_tree`` cannot be drawn, and rows whose ``Gamma`` or ``Pvalue``
is not a number are skipped; one warning each gives their number (a table in which no row has
numeric values is an input error). Rows removed by the documented filter (gamma outside 0-1, the
Z-score sentinel 99999.9) are not reported.
