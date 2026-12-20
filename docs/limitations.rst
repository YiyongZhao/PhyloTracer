Limitations
===========

What the tests showed, in one place. Numbers are from simulations with a known answer unless
stated otherwise; details are in the module sections of :doc:`analyze`.

Rooting (Phylo_Rooter)
----------------------

- Simulated families with whole-genome duplications (three simulators, IQ-TREE trees): 0.894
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
  in the parents' ancestor; test the origin with Hybrid_Event.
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

- Per-species loss calls had precision 0.856 under incomplete lineage sorting (recall 1.000);
  counting the genes of each species gave precision 1.000, recall 0.994. Use gene counts to decide
  whether a species lost a copy.
- Which copy was lost (A or B) was right about half of the time under incomplete lineage sorting.
- Losses inferred after an allopolyploid duplication are false: such a duplication is placed at the
  last common ancestor of the hybrid and its parents and read as a WGD there followed by loss on one
  side (see GD_Detector above). Test the origin of a candidate polyploid with Hybrid_Event first.
- By default species absent from the whole family are classified (``Species in family`` = ``no``);
  with incomplete genomes or transcriptomes use ``--no-include_unobserved_species``.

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
- RRBR <= n - 1 for a tree with n leaves; with the default ``--rrbr_cutoff`` 5, trees with 6 or
  fewer leaves are filtered by SRBR only (with ``--lb_mode and``, not at all). Other cutoffs were
  not validated.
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

- Output rows and running numbers follow the order of the gene-tree list; gene-tree node names
  (N#), gene1/gene2 and the A/B copies of GD_Loss_Tracker follow the child order of the Newick
  files; species-tree node names (S#) and AXBB/AABX follow the child order of the species tree.
  The content is the same after sorting; compare runs by family ID and gene names (see
  :doc:`run_behaviour`).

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
- At the default GD_Detector settings (``--dup_species_num 2``, ``--deepvar 1``) the duplication
  created by an allopolyploidy is not detected when one species descends from the hybrid, nor when
  the hybrid lineage lies more than one species-tree level below the last common ancestor of the
  hybrid and its parents. Detecting it does not help: its two child clades each lack one parent, so
  its matrix columns are removed and the HyDe tests come from other duplications. Relaxing the
  settings (``--dup_species_num 1 --deepvar 100``) raised calls with an allopolyploid origin from
  15/20 to 19/20 and without one from 17/50 to 20/50 in simulations, so the defaults stay.
- Counting which candidate parent is sister to each duplicated copy, as an un-anchored species-level
  count (not tied to a duplication node), was tested as a test of hybrid origin and is not
  provided: it called allopolyploidy falsely after a rapid autopolyploidy with incomplete lineage
  sorting and after introgression. Hybrid_Event models these cases.
- The same count anchored on duplication nodes (sister of each copy at a duplication of the
  candidate lineage, binomial test of 'one copy beside X, the other beside Y' against 'X and Y on
  one side') is not provided either. Introgression into one copy of a retained duplicate gives
  exactly the topology of an allopolyploid origin: after an autopolyploidy of the target lineage,
  30 % introgression from C replaced one paralog by a C copy, so one copy sat beside A and the other
  beside C, and the test called A x C in 13-17 of 20 simulated replicates (two independent
  simulators; also on the true gene trees). No topology-only method based on gene trees separates
  these histories; read any allopolyploid signal from gene-tree topologies, including Hybrid_Tracer
  calls, with introgression as the alternative. Hybrid_Event returned ``undetermined`` in these
  cases (one replicate per case, descriptive).
- A third pre-registered test (2026-12-13; new seeds; three scenarios with and six without an
  allopolyploid origin, among them introgression into a diploid and into one copy of a retained WGD;
  20 replicates each) gave, at the defaults, calls in 68/120 (six-species clade) and 70/120
  (three-species clade) replicates without an allopolyploid origin; the true hybrid was named in
  35/60 and 38/60 replicates with one, and a wrong hybrid in 32 and 5 of these 60. The two
  introgression scenarios gave calls in 19-20 of 20 replicates at every GD setting tested.
- With ``--split_groups`` > 1: nested duplications at the same node share gene columns; the same genes can then enter several
  batches (and the test of each), so the batches are not independent samples of sites.

Origin of a candidate polyploid (Hybrid_Event)
----------------------------------------------

Hybrid_Event calls the class of origin of a candidate polyploid from the rooted quintets of the gene
families that pass the copy-number rule. Known limits:

- **Few usable families.** Support is a bootstrap over families (or blocks). With few families the
  bootstrap is overconfident: in the pre-registered test, an allopolyploid with heavy gene loss and
  biased fractionation left 2-15 usable families per replicate (of 1,000), and 2 of 20 calls were
  wrong (``no_hybrid_specific_event`` or ``one_parent_unsampled``) in every mode, above the
  pre-registered limit of 1 of 20. The package does not refuse to call with few families; below 20
  resampling units (used families, or blocks with ``--gene_blocks``) it writes a WARNING and a
  ``warning`` line in ``hybrid_event_call.txt``. Treat a call from fewer than about 20 resampling
  units (``resampling_units`` in ``hybrid_event_call.txt``) as unreliable: with 1-2 blocks the
  support is near 1 whatever the number of families.
- **Not identifiable in principle.** A duplication shared by P1, P2 and H whose second copy was lost
  in P1 and P2 equals an unsampled parent attached at that point; without subgenome labels, which H
  copy came from which parent cannot be told. Unlabelled runs are therefore often ``undetermined``
  where labelled runs are right.
- **High ILS.** With all branches halved, correct unlabelled allopolyploid calls fell to 2-3 of 20
  (labelled 19-20 of 20); the call becomes ``undetermined``, not wrong.
- **Not modelled.** Introgression, gene conversion and homoeologous exchange are not in the model
  (30 % introgression P2 -> H: 1 of 20 wrong without labels). Rate variation and gene-tree error
  (IQ-TREE trees) did not raise the error rate in the test.
- **Local optima.** In 0.3 % of fits the optimizer (Nelder-Mead, 6 starts) stopped in a worse optimum
  (up to 8 log-likelihood units); calls with support near 0.95 can change between runs of different
  implementations. An independent implementation of the likelihood gave the same call in 587 of 600
  analyses (0.978; the pre-registered bar of 0.98 was not met).
- **Fitted values are not branch-length estimates.** The fitted parameter values in
  ``hybrid_event_hypotheses.tsv`` are not branch-length estimates: every hypothesis contains one
  duplication shared by the two copies, some histories (for example an allopolyploid without an older
  shared duplication) lie outside every hypothesis's parameter family, and fitted lengths can sit at
  their bounds. Read the ranking and the call, not the lengths.
- **Copy number.** Families with more than ``--max_copies`` (default 4) genes of H, a parent or the
  outgroup are skipped, because the number of quintets is the product of the copy numbers. In peanut
  3,232 of the 7,440 families with at least one quintet (43 %) were skipped.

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
