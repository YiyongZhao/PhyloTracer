# Contributing to PhyloTracer

Thank you for helping to improve PhyloTracer.

## Reporting a problem
Remove private paths, unpublished identifiers and local account names from logs and example files. For security concerns, see [SECURITY.md](SECURITY.md). For other problems open an issue at https://github.com/YiyongZhao/PhyloTracer/issues with
- the PhyloTracer version (`PhyloTracer --version`) and the `run_info.json` of the run;
- the exact command;
- the smallest input that shows the problem (a few gene trees, the gene-to-species map and the species tree);
- what you expected and what happened (error message, or the output line that looks wrong).

## Proposing a change
1. Fork the repository and create a branch from `main`.
2. Install the development environment: `pip install -e ".[dev,viz]"`.
   Use Python 3.12. Install Poppler to provide `pdftoppm` for rendering tests. On a headless host set `QT_QPA_PLATFORM=offscreen` and `MPLBACKEND=Agg`.
3. Add or update tests in `tests/` for every behaviour you change.
4. Run `pytest`, `ruff check .` and `bash example_data/run_all_examples.sh`; bundled example outputs must not change unless the
   change is intended, and then the pull request must say which outputs change and why.
5. Describe in the pull request what changes for users (options, defaults, output columns) and add a line to `CHANGELOG.md`.

Changes to scientific defaults (thresholds, scoring weights, rooting rules) need evidence: a test on data with a
known answer, compared with the current behaviour.

## Code style
Python 3.12; follow the style of the surrounding code; keep outputs deterministic (no unseeded randomness,
no dependence on dictionary or file order).

By contributing you agree that your contribution is released under the project's MIT licence and that you will
follow the [Code of Conduct](CODE_OF_CONDUCT.md).
