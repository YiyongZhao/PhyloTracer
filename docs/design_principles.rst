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

**Choose the sampling unit.** Hybrid_Tracer counts at most one vote per
family. Two copies can share ancestral sites and parental sequences. Resample linked
families together when block assignments are available. The effective
number of independent units can be much smaller than the number of tests.

**Report uncertainty.** A missing quartet leaves a direction untested.
A small score gap leaves competing roots plausible. Compare the predictions
of duplication and loss with those of hybridization before interpreting a
candidate history. See :doc:`limitations` for measured failure cases.
