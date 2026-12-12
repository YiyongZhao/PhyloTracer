Design principles
=================

PhyloTracer keeps only what improves scientific validity, accuracy or efficiency. Options, outputs
and steps that add none of these are not added, and the simplest design is preferred. Where a
method was not better than a simple baseline in our tests, the documentation says so instead of
offering an extra option; examples are the gene-count recommendation in GD_Loss_Tracker and the
branch-length age correction of GD placement that was tested and not offered.

For contributors:

- A new option or output needs a test with a known answer that shows it improves accuracy,
  validity or speed over the current behaviour and over the simplest alternative.
- Thresholds are chosen on development data and reported on data not used for tuning.
- Every option, default and output column in the documentation is checked against the code and the
  ``--help`` text; every command shown runs on the bundled example data.
- Output files must not depend on ``--threads``.
- Limits found in tests are stated with numbers in the module section and in :doc:`limitations`.
