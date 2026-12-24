Limitations
===========

What the tests showed, in one place. Numbers are from simulations with a known answer unless
stated otherwise; details are in the module sections of :doc:`analyze`.

Rooting (Phylo_Rooter)
----------------------

- Simulated families with and without whole-genome duplications (IQ-TREE trees): 0.894
  correctly rooted (outgroup rules alone: 0.803). Families without outgroup genes and with a visible
  WGD: 0.769-0.920 (outgroup rules: 0.363-0.450).
- A clean branch to the outgroup at the species-tree root is always used. Where the true root is
  elsewhere (incomplete lineage sorting, an old duplication followed by loss of an outgroup copy)
  the root is wrong; these trees cannot be recognised from the input. In simulation they were
  1.5-44 % of the trees, more with higher duplication-loss rates.
- Roots chosen by the EBc score (``root_method`` = ``ebc``) with ``score_gap`` below 0.5 were right
  in only 0.48 of simulated trees (2 or more: 0.95-1.00). Check them before dating duplications.
  ``score_gap`` scales with the weights learned in the run (logged; 0-0.80 for reconciliation and
  0.10-0.90 for the clock term in those simulations); these thresholds do not hold for other
  weights, for example w = (1, 0) in runs with fewer than 10 training examples, where gaps are usually
  larger.
- The score is learned from the run: about 200 families per run were tested; runs with fewer than 20
  trees spanning the species-tree root with a clean root branch use the outgroup rules, which root
  a WGD shared with the sister lineage (sister kept one copy) correctly in only 0.094 of such
  families.
- Trees rooted by EBc (no outgroup branch at the species-tree root) depend on the other trees of the
  run: the rates and weights are learned from the trees of one run, split into halves by sorted tree
  ID. Adding, removing or renaming families can move some roots (1 of 190 EBc-rooted trees changed
  when only the tree IDs of a 300-tree run were changed). Root all families of a study in one run and
  keep the tree IDs; trees rooted on their outgroup are not affected.
- Accuracy was measured on simulated families with a known, correct species tree; real data with a
  possibly wrong species tree will be rooted less accurately.
- Without branch lengths the EBc clock term measures node depth (every branch is read as length 1):
  0.511 of EBc-rooted simulated families were rooted correctly against 0.780 with lengths (763
  families of seven confirmation cells). A run that mixes trees with and without lengths gets a
  warning.
- All commands that reconcile gene trees with the species tree inherit rooting errors.

Gene duplications (GD_Detector)
-------------------------------

- Placement is plain LCA mapping and was exact as such. Errors come from the data: when every
  species on one side lost both copies the duplication is placed too low (12-31 % of simulated WGD
  events); incomplete lineage sorting makes duplications look younger or older (up to 34-40 % of
  events at strong incomplete lineage sorting). WGD events at the exact node: 0.34-0.82.
- With ``--deepvar 1`` only 9-44 % of families carrying a simulated WGD reported an event at the WGD
  node. Raising it adds true duplications and tree-error duplications.
- An allopolyploid duplication maps to the last common ancestor of the hybrid and both parents. When
  the hybrid lineage sits two or more species-tree levels below that node, the default
  ``--deepvar 1`` drops it. In one simulated design (pre-registered test, 2026-12-13: six-species
  clade with a two-species hybrid lineage two levels below that node) the defaults found allopolyploid
  duplications at that node in 30 of 60 replicates (203 events); ``--deepvar 2`` found them in all 60
  (5,131 events) but also raised the duplications that no simulated duplication explains from 9,127
  to 14,250 in the 120 replicates without an allopolyploid origin. Relaxed settings find these
  duplications but place them at the parents' ancestor (next item).
- When an allopolyploid duplication is detected (relaxed ``--deepvar`` / ``--dup_species_num``), it
  is placed at the last common ancestor of the hybrid and its parents and typed like a WGD in that
  ancestor followed by loss on one side (for example AABX); GD_Loss_Tracker then infers losses that
  never happened. A duplication there in a clade with a candidate polyploid is not evidence of a WGD
  in the parents' ancestor. Evaluate alternative histories with independent evidence.
- Not detectable: duplications followed by complementary loss (no species keeps both copies), and
  duplications shared by fewer than ``--dup_species_num`` species.
- GD types under incomplete lineage sorting are often wrong (0.69-0.96 correct by condition); use
  ``--ils_check`` (0.966-1.000 correct on the events it labels, 3-17 % left ``uncertain``).
- Counts per node depend on the thresholds; report them together.
- Duplications are called only at bifurcating nodes. A gene-tree polytomy (for example after
  ``PhyloTree_CollapseExpand``) in which one species occurs in two or more child subtrees, such as
  ``(A_1,B_1,A_2,B_2)``, holds a duplication in every resolution but gives no GD; the run warns with
  the number of such nodes (GD_Detector and GD_Loss_Tracker). Polytomies are not resolved.

Loss of duplicated copies (GD_Loss_Tracker)
-------------------------------------------

- In one whole-genome duplication simulation with incomplete lineage sorting,
  unfiltered species-level calls had precision 0.856 and recall 1.000. Counting
  genes per species gave precision 1.000 and recall 0.994. Copy identity was
  correct in about half the cases. These figures apply only to that simulation
  and do not measure the accuracy of the optional conflict flags.
- Mapping an allopolyploid origin to a single ancestral node can imply spurious
  losses on parental branches. Check the origin hypothesis before interpreting them.
- An unobserved gene can mimic a loss even without an ILS warning.
  ``--no-include_unobserved_species`` marks a missing species as ``NA`` in
  the terminal classification. Numeric paths can still contribute to counts.

Tree comparison (Tree_Comparator)
---------------------------------

- ``mulrf`` and normalized distances of multi-copy trees are not comparable between families with
  different copy numbers (0.6-0.95 without any conflict; Spearman 0.19 with true conflict).
  ``species_rf`` is the better choice for ranking families (Spearman 0.90) but also counts
  duplications followed by different losses as conflict.
- ``species_level_rf`` is above 0 in most conflict-free multi-copy trees.
- No chance-corrected distance is given; normalized distances of small trees move in large steps.

Filters
-------

- OrthoFilter_LB removes gross contaminants only (about 4x the mean root-to-tip distance: 87-100 %
  found); contaminants at 2x (12-26 %) and 10-fold stretched terminal branches (11-45 %) are mostly
  kept. It can remove true long branches of a lone fast-evolving lineage.
- For nonnegative distances and a positive mean, RRBR is at most n minus one.
  Fewer than six leaves cannot reach the default cutoff of 5. Six leaves reach
  equality only if all other root-to-tip distances are zero.
- SRBR counts only for tips at least 1.25 x the tree's mean root-to-tip distance (RRBR >= 0.25):
  a tip below that is never removed by SRBR. A tip above it can still be removed only because its
  sister is short (for example a sister close to the root), even when other tips of the same tree
  are as far from the root; inspect the removed genes. The value 0.25 was chosen among 0, 0.25, 0.5 and 1 by a pre-registered rule; it
  changed no removal on the held-out test sets (clean, 2x and 4x contaminants, 10-fold stretched
  branches) or in 303 real trees, whereas 1 missed contaminants at 2x (clock-like simulation:
  1 of 485 found instead of 97).
- Both filters measure from the root (root-to-tip ratios; sister and aunt subtrees) and skip
  unrooted trees (``unrooted_gene_tree``). Midpoint rooting is not used instead: on the 100 example
  families it changed the LB removals in 26 families (36 -> 16 genes) compared with the
  Phylo_Rooter roots.
- OrthoFilter_Mono removes single misplaced genes well (97-99 %), several misplaced genes of one
  small lineage less often (about 0.3-0.4). Nested clades of several genes are only reported unless
  ``--remove_clusters`` is given.
- OrthoFilter_Mono (``--method nested``) cannot tell a single misplaced gene from a hybrid copy
  inherited from a parent inside another lineage: such a copy is removed when the hybrid lineage has
  one gene on that side. Do not use it on trees meant for hybridization analyses, or check
  ``delete_gene/`` for genes of the candidate hybrid first.

Orthologs (Ortho_Retriever)
---------------------------

- Recall 0.674 at precision 0.977 on simulated WGD families (OrthoSNAP: 0.333 / 0.968).
- The synteny filter keeps or drops whole groups; at the default 0.2 it barely changed precision.

Topology summary (TreeTopology_Summarizer)
------------------------------------------

- Relative topology groups are a greedy assignment; do not read their sizes as topology frequencies.

Row order and node labels
-------------------------

- Gene-tree and species-tree node numbers refer to a particular traversal.
  Rotating children can reverse the local copy labels or exchange AXBB and
  AABX. For GD_Detector, GD_Loss_Tracker and Hybrid_Tracer, match family
  and ``event_key`` across runs and use the descendant species sets to
  check orientation. See :doc:`run_behaviour` for module-specific ordering.

Hybridization (Hybrid_Tracer)
-----------------------------

- The exploratory ``--integrated`` workflow tests a fixed set of three lineages. Shared
  data, systematic losses and unmodelled linkage can produce repeated signals. Valid
  group P values are an assumption. A supported combination identifies sampled relatives
  only, and does not establish an ancestral hybrid or absolute ploidy. The following
  default screen benchmarks do not measure integrated performance.
- Calls were made in 17/50 simulated replicates without allopolyploid origin and 17/20 with one
  (Benjamini-Hochberg filter). The output is a summary of HyDe tests, not evidence of hybrid origin
  on its own.
- In ordinary mode, an event with only one shared species fails the default
  minimum of two. Shared species whose common ancestor lies more than one edge
  below the mapped node fail the default depth test. Even after relaxing both
  filters, a daughter missing one of the focal species cannot supply that
  specific quartet. In the six-species simulations, ``--dup_species_num 1
  --deepvar 100`` raised calls with an allopolyploid origin from 15/20 to
  19/20 and without one from 17/50 to 20/50.

- Sister relationships between duplicated copies and sampled relatives can also arise
  through incomplete lineage sorting, introgression or differential loss.
- A third pre-registered test (2026-12-13; new seeds; three scenarios with and six without an
  allopolyploid origin, among them introgression into a diploid and into one copy of a retained WGD;
  20 replicates each) gave, at the defaults, calls in 68/120 (six-species clade) and 70/120
  (three-species clade) replicates without an allopolyploid origin; the true hybrid was named in
  35/60 and 38/60 replicates with one, and a wrong hybrid in 32 and 5 of these 60. The two
  introgression scenarios gave calls in 19-20 of 20 replicates at every GD setting tested.
- With ``--split_groups`` > 1: nested duplications at the same node share gene columns; the same genes can then enter several
  batches (and the test of each), so the batches are not independent samples of sites.

HaploFinder
-----------

- Candidate conversion-like zones: 0.945 of zones overlapped a true tract in held-out simulations;
  tracts of 5-9 genes were found in 0.39 of cases; 0.82 false zones per genome without conversion.
  No significance test; conversions toward the other parent's subgenome are mostly invisible; no
  real data set with independently known conversions was tested. Treat zones as candidates.
- Chromosome pairs without a confident projection (translocations, fusions without name structure)
  are not scanned.
- Microsynteny showcase figures are the cleanest windows (top 0.2 %); the genome-wide median colour
  purity was 0.750.
- Subgenome assignment: with a chromosome-level assembly whose chromosomes are labelled by
  subgenome, chromosome position is more accurate. Peanut (SNP truth): HaploFinder called 56 % of
  genes, 92.7 % correctly; position 97.5 % on all genes. Held-out simulation: HaploFinder plus
  position fallback 1.2-3.1 points below position; better only when homoeologous exchanges move
  more than about 2-5 % of genes. Without chromosome labels it was not better than the progenitor
  with the higher sequence identity (3-5 points lower over all genes).
- Subgenome assignment needs the progenitor (parental) lineages in the gene trees. After an ancient
  WGD whose progenitors are extinct, red/blue pair counts per block separate the subgenomes only
  when one progenitor is clearly closer to the reference and incomplete lineage sorting is low;
  differences in gene retention between subgenomes did not assign subgenomes.

Visualizers
-----------

- They draw the numbers of the tables they read; they inherit every limit above. Hybrid_Visualizer
  on ``hyde_out.txt`` shows every test, not only the significant ones.
