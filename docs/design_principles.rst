Design principles
=================

Keep each inference tied to its unit of observation. A gene pair, a
duplication, a family and a genomic block answer different questions.

**Trace one event.** Match the family and the two daughter gene sets
using ``event_key`` in ``duplication_ids.jsonl``. Local node numbers depend
on tree traversal. Use ``lineage_ids.json`` to compare the descendant
species sets before comparing event orientations.

**Define the denominator.** In GD_Detector, count all sampled reference
species below the mapped node when calculating overlap. In GD_Loss_Tracker,
separate a decrease on one ancestral branch from its occurrence along
multiple descendant paths. Record the counting mode.

**Choose the sampling unit.** A gene family may contribute several quartets.
Keep its fragments in a single group. Use ``--gene_blocks`` to keep linked
families together when sharing an evolutionary history could inflate replication.

**Report uncertainty.** A focal direction is untestable if fewer than a strict majority of groups yield valid estimates.
A small score gap leaves competing roots plausible. Compare the predictions
of duplication and loss with those of hybridization before interpreting a
candidate history. See :doc:`limitations` for measured failure cases.
