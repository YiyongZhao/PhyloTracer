Limitations
===========

What the tests showed, in one place. Numbers are from simulations with a known answer unless
stated otherwise; details are in the module sections of :doc:`analyze`.

Rooting (Phylo_Rooter)
----------------------

.. TODO 45: fill in from 5_revision/45_rooting_with_wgd OUTCOME.md (accuracy on held-out
   simulations, trees no outgroup method can root, warning signs root_method = outgroup_rule /
   ambiguous).

Accuracy figures will be added after the current rooting study. All commands that reconcile gene
trees with the species tree inherit rooting errors.

Gene duplications (GD_Detector)
-------------------------------

- Placement is plain LCA mapping and was exact as such. Errors come from the data: when every
  species on one side lost both copies the duplication is placed too low (12-31 % of simulated WGD
  events); incomplete lineage sorting makes duplications look younger or older (up to 34-40 % of
  events at strong incomplete lineage sorting). WGD events at the exact node: 0.34-0.82.
- With ``--deepvar 1`` only 9-44 % of families carrying a simulated WGD reported an event at the WGD
  node. Raising it adds true duplications and tree-error duplications.
- Not detectable: duplications followed by complementary loss (no species keeps both copies), and
  duplications shared by fewer than ``--dup_species_num`` species.
- GD types under incomplete lineage sorting are often wrong (0.69-0.96 correct by condition); use
  ``--ils_check`` (0.945-1.000 correct on the events it labels, 3-17 % left ``uncertain``).
- Counts per node depend on the thresholds; report them together.

Loss of duplicated copies (GD_Loss_Tracker)
-------------------------------------------

- Per-species loss calls had precision 0.856 under incomplete lineage sorting (recall 1.000);
  counting the genes of each species gave precision 1.000, recall 0.994. Use gene counts to decide
  whether a species lost a copy.
- Which copy was lost (A or B) was right about half of the time under incomplete lineage sorting.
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
- OrthoFilter_Mono removes single misplaced genes well (97-99 %), several misplaced genes of one
  small lineage less often (about 0.3-0.4). Nested clades of several genes are only reported unless
  ``--remove_clusters`` is given.

Orthologs (Ortho_Retriever)
---------------------------

- Recall 0.675 at precision 0.978 on simulated WGD families (OrthoSNAP: 0.333 / 0.968).
- The synteny filter keeps or drops whole groups; at the default 0.2 it barely changed precision.

Topology summary (TreeTopology_Summarizer)
------------------------------------------

- Relative topology groups are a greedy assignment; do not read their sizes as topology frequencies.

Hybridization (Hybrid_Tracer)
-----------------------------

- Calls were made in 17/50 simulated replicates without allopolyploid origin and 17/20 with one
  (Benjamini-Hochberg filter). The output is a summary of HyDe tests, not evidence of hybrid origin
  on its own.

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
- Subgenome assignment needs the progenitor (parental) lineages in the gene trees. After an ancient
  WGD whose progenitors are extinct there is no A/B signal to assign; differences in gene retention
  between subgenomes did not give a better assignment than taking the larger block as dominant.

.. TODO 46: add the subgenome-assignment accuracy from 5_revision/46_subgenome_tree_synteny
   OUTCOME.md (and the 40 result: chromosome position was more accurate with labelled
   chromosome-level assemblies).

Visualizers
-----------

- They draw the numbers of the tables they read; they inherit every limit above. Hybrid_Visualizer
  on ``hyde_out.txt`` shows every test, not only the significant ones.
