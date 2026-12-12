# AUDIT_REPORT — PhyloTracer single-agent scientific audit (2026-12-11)

## 1. Baseline, environment, scope

- Baseline: `5d230ea4` (tag `v1.1.0-rc1`, branch `release/v1.1.0-prep`). The release worktree was not touched.
- Audit branch: `audit/single-agent-20261211`, worktree `5_revision/11_single_agent_audit/PhyloTracer` on bl01. Local commits only; nothing pushed, tagged or merged.
- Environment: Linux 5.14 x86_64 (bl01), Python 3.12.16, ete3 3.1.3, pandas 3.1.2, numpy 2.5.5, matplotlib 3.11.2, pytest 9.2.0. Interpreter `/home/yz3676/yz3676/openclaw/2026-12-10/rev00_release/envs/py312/bin/python`, `PYTHONPATH=<worktree>`.
- Scope: every registered command (17 plus the `MulRF_Distance` alias) and the shared code (mapping files, voucher renaming, tree readers and writer, support scale, GD gates, preflight). One agent, no subagents. Data-level runs were capped at 200 trees.
- Priority, as specified: plausible but wrong biological output first, then reproducibility and crashes, then measured bottlenecks.

## 2. Tests run and skipped

| Run | Result |
|-----|--------|
| Full suite, baseline (`5d230ea4`) | 637 passed, 0 skipped, 0 xfail, 0 failed; 1,062 s; coverage 59 % |
| Full suite, final (audit HEAD `b6112066`) | 693 passed (637 + 56 new), 0 skipped, 0 xfail, 0 failed; 1,352 s on a loaded node; coverage 61 %; the 82 warnings are the same kinds as at baseline (ete3 `cgi`, MulRF alias deprecation, fork) |
| Example workflows, baseline vs patched | 22/22 steps exit 0 in both runs (step 08 limited to the first 200 trees). All text outputs are byte-identical. stderr differs only in progress bars and timings; the WARNING/ERROR lines are identical |
| Order/renaming invariance (100 example trees) | identical event multisets for GD_Detector (relaxed and strict, 234 events) and GD_Loss_Tracker (parsimony and accumulate, 2,263 rows, both node summaries) |
| Focused tests between the two full runs | only the touched modules' test files |
| Mutation challenges (disposable copies) | 16 mutations, all killed (listed per finding) |

- New tests: 56 cases in six `tests/test_audit_*.py` files.
- `tests/test_gd_detector.py::test_axbb_pattern` was strengthened: it used to accept any model containing A and B.
- Skipped: no test was skipped. HyDe itself was not re-run on real data; Hybrid_Tracer and Hybrid_Visualizer were audited by reading the code plus a PHYLIP-mapping probe.
- Lint: ruff with the repository configuration shows no new finding in any changed file compared with `5d230ea4`. The finding counts per file are unchanged, and the new test files are clean.

## 3. Confirmed bugs (fixed, with regression tests)

### B1 (P1) Numeric IDs in mapping files broke gene-to-species matching
- **Where:** `phylotracer/__init__.py` `read_and_return_dict`, used by every command that reads an imap, GF list or length file. Also `Ortho_Retriever.rename_len_dic` and `Phylo_Tracer._read_gene_lengths`.
- **Minimal reproduction:** an imap `001<TAB>3702` (gene ID `001`, taxon-ID species), or a GF list with family `007`.
- **Expected:** IDs kept as written.
- **Observed:** pandas guessed the types. Gene `001` became `1.0`, species `3702` became an integer, family `007` became `7`, and `NA` became missing. GD_Detector with numeric species names skipped every tree as `unexpected_error` (`TreeError: Node not found`) and exited 1.
- **Biological impact:** runs on NCBI taxon IDs or numeric gene IDs either produce nothing, or (for families) silently rename output files and rows, so joins to the user's family table fail.
- **Fix (d36aec5a):** read both columns as text (`dtype=str, keep_default_na=False`). Ortho_Retriever converts gene lengths to numbers itself and stops with an input error on a non-numeric length.
- **Evidence:**
  - before the fix, 4 of 5 tests in `test_audit_mapping_ids.py` failed; after it, 5 of 5 pass;
  - mutation "drop `keep_default_na`": killed;
  - affected-consumer tests: 263 passed;
  - the example outputs are unchanged, because the examples have non-numeric IDs.

### B2 (P1) Trees without branch lengths were written with `:1` on every branch
- **Where:** `serialize_tree_by_input_branch_length_style` (`__init__.py`) and `BranchLength_NumericConverter`. Consumers: PhyloTree_CollapseExpand, PhyloSupport_Scaler, BranchLength_NumericConverter, Phylo_Rooter, OrthoFilter_LB.
- **Minimal reproduction:** input `((A_1,B_1)90,(C_1,D_1)80);` to any of the five commands.
- **Expected:** a cladogram stays a cladogram.
- **Observed:** `:1` (or `:1.000`) appeared on every branch, because ete3 gives a missing length the default value 1.
- **Biological impact:** downstream tools read these as real unit branch lengths. Dating, branch-length filters and distance-based rooting then work on fabricated lengths.
- **Fix (e5a9510b):** lengths are stripped when the source tree has none. Inputs with lengths, including zero lengths, are written exactly as before.
- **Evidence:**
  - before the fix, 5 of 5 parametrised cases failed; after it, 5 pass;
  - the negative control (zero lengths kept) passes;
  - mutation "always strip": killed;
  - tree-writing tests: 181 passed.

### B3 (P3) GD_Loss_Tracker parsimony gates accepted impossible values
- **Where:** `Phylo_Tracer.py`, `--parsimony_min_support_ratio` and `--parsimony_min_support_species`.
- **Minimal reproduction:** `--parsimony_min_support_ratio 1.5`.
- **Expected:** an error.
- **Observed:** exit 0 with every internal-clade loss removed.
- **Fix (26fa6a2b):** `bounded_float(0, 1)` and `bounded_int(1)`; out-of-range values now give exit 2.
- **Evidence:** the out-of-range test fails before the fix and passes after it.

### B4 (P3) GD_Loss_Visualizer silently dropped terminal-branch losses without the node summary
- **Where:** `GD_Loss_Visualizer.visualizer_sptree`, parsimony fallback.
- **Minimal reproduction:** copy `gd_loss.csv` without `gd_loss_node_summary.tsv` and render it.
- **Expected:** Y P1_0 = 1, as in the tracker's node summary.
- **Observed:** Y P1_0 = 0, with no message. The fallback reads `GD loss pattern`, which by design lists internal nodes only.
- **Fix (4dabce41):** a warning, plus a note in the README and docs. A true fallback would need the tracker's clade-cover logic, so that is left to the author (Q8).
- **Evidence:** the warning test fails before the fix and passes after it. The negative control (no warning when the summary is present) passes.

### Documentation errors fixed (26fa6a2b)
- `--dup_species_proportion` help text in GD_Detector and Tree_Visualizer now says what the code does: shared species divided by the species under the mapped species-tree node. The old text said "overlap ratio between the two child clades".
- Tree_Visualizer's documented default was 0.2; the code default is 0.
- `--gd_node` documentation said invalid pairs are skipped and that an all-invalid list removes the restriction. In fact the run stops with exit 2.

## 4. Test gaps closed (no behaviour change)
- **GD typing, hand-derived (5d7c4683):**
  - AABB, AAXB→AABX, XABB→AXBB;
  - swapped gene-tree children keep the label;
  - strict depth gap with deepvar 0/1/2;
  - proportion 0.25 accepted and 0.30 rejected (denominator = 4 species under the mapped node, not 3);
  - deepvar 1/2/3 → 0/1/1 events.
  - Mutations killed: label swap, slot order, `<` gap, union denominator, deepvar `>=`, reversed order.
- **Phylo_Rooter scoring against a hand-scored candidate table (5c34d084):**
  - covers cost/benefit directions, constant columns (0.5), weight renormalisation and the tie rule.
  - Mutations killed: RF as benefit, constant column 0, no renormalisation.
- **GD_Loss_Tracker hand cases (26fa6a2b):**
  - terminal 2_2 with 3:1 genes; 2→0 vs 2→1→0;
  - a shared drop counted once by parsimony and twice by accumulate;
  - exact-MRCA `--gd_node`; mixed and invalid pairs.
  - Mutations killed: no dedupe, 2_0 counted as 2_1, votes list, presence-any.
- **GD_Loss_Visualizer counts against hand counts in both modes (4dabce41).**

## 5. Verified for the stated cases (no change)
- Phylo_Rooter: rerooting preserves the leaf set, unrooted splits and patristic distances (100 example trees, 0 problems).
- SpeciesCluster_Distance:
  - an equivalent two-copy tree gives 0;
  - the discordant case gives 3/3 = 1.0;
  - the mixed case gives 1/3.
- GD_Visualizer counts equal the `gd_result` table (relaxed and strict).
- TreeTopology_Summarizer: a rotated tree is counted with its equal.
- OrthoFilter_LB formula matches the README.
- Ortho_Retriever: the length rule and the outgroup rule hold on a tiny case.
- Hybrid PHYLIP name truncation is harmless.
- HaploFinder:
  - the position is the WGDI gene order (column 6, as documented);
  - the pair orientation is species_a then species_b;
  - subgenome labels follow the sorted species order (as documented).
- Order/renaming invariance and baseline-vs-patched workflows: identical.

## 6. Method questions and decisions for the author
Evidence is given for each; no behaviour was changed.

1. **HaploFinder red-pair de-duplication is asymmetric.**
   - Speciation pairs are de-duplicated by the species_b gene alone (`token = f"{gene2}-r"`, unchanged since the initial release).
   - Tree `((A_1,A_2),B_1)` writes A_1–B_1 and drops A_2–B_1. Tree `(A_1,(B_1,B_2))` writes both pairs.
   - Swapping `--species_a`/`--species_b` therefore changes which dots are drawn and the counts used for chromosome projection.
   - Decide between one partner per species_b gene and all pairs. If the former, choose the partner by a stated rule rather than tree order.
   - The `D_same` (red duplication) branch is unreachable.
2. **GD_Detector `GD_ratio` can exceed 100 %.** It is GD events divided by the number of mapped clades. With nested duplications at S0 plus a second family: 3/2 = 150 %. The column is undocumented.
3. **OrthoFilter_Mono `--max_remove_fraction`** is applied per round on the pruned tree. In a 33-tip case it removed 2 tips, whereas the documented cap is max(0.05·33, 1) = 1. Is the cap per round or in total?
4. **GD_Loss_Tracker species gate:** clades that fail the gate are dropped, not re-expanded to their members. This is documented, but it lowers loss counts.
5. **Hybrid_Tracer:**
   - Bonferroni correction is applied per HyDe run, not across runs;
   - `--outgroup_species` is ignored without `--mrca_node` (this is logged);
   - a per-GD `except Exception: continue` remains (known item).
6. **Cladograms and polytomies:**
   - Phylo_Rooter BLV/MAD/MinVar and OrthoFilter_LB compute on ete3's unit lengths;
   - Phylo_Rooter resolves input polytomies arbitrarily;
   - CollapseExpand `--revert` returns an arbitrary binary resolution, not the original tree.
7. **Minor inconsistencies:**
   - PhyloSupport_Scaler infers the support scale from all nodes, whereas `infer_support_scale` skips leaves and the root;
   - the `_apply_internal_label_supports` warning says supports are "treated as missing", although they are counted as fully supported (the author's decision);
   - a species named `S<n>` could collide with species-tree internal names (untested).
8. **GD_Loss_Visualizer fallback without the node summary:** keep the warning, or reconstruct terminal losses?
9. **Performance (measured):** Phylo_Rooter is the only slow command (about 1–3 min per 100 example trees; every other command takes under 10 s). Under cProfile, candidate-root deep copies (`_materialize_root_candidate`) take about 28 % and `annotate_gene_tree` about 21 %. Nothing was changed.

Recorded decisions were kept, and no evidence here contradicts them: AABB/AXBB/AABX with A = first-written child, relaxed typing primary, the SpeciesCluster_Distance naming, `outgroup_first`, 0–1 support scale, unsupported = fully supported, and A8.

## 7. Remaining uncertainty
- Hybrid_Tracer and Hybrid_Visualizer were checked by reading the code and with a probe, not against a hand-computed HyDe run.
- HaploFinder conversion-zone statistics (binomial/permutation) were not re-derived.
- The OrthoFilter filters have no truth-based error rate (README already says so).
- The invariance and workflow checks used 100 example trees from one data set.

## 8. Most consequential result
**B1:** with numeric gene, species or family IDs (for example NCBI taxon IDs as species names), every analysis that reads a mapping file either skipped every tree or silently renamed families. Both now work, and the regression tests pin them. B2 (cladograms written with fabricated unit lengths) is next.

## 9. Rerun commands (bl01)
```bash
W=/home/yz3676/yz3676/openclaw/2026-12-11/pt_audit
A=/home/yz3676/yz3676/phylotracer/5_revision/11_single_agent_audit/PhyloTracer
PY=/home/yz3676/yz3676/openclaw/2026-12-10/rev00_release/envs/py312/bin/python
cd $A && git log --oneline 5d230ea4..HEAD
# audit tests only (about 1 min)
PYTHONPATH=$A MPLBACKEND=Agg QT_QPA_PLATFORM=offscreen $PY -m pytest -q -p no:cacheprovider --no-cov tests/test_audit_*.py tests/test_gd_detector.py
# full suite (about 20 min), detached; DONE marker in the output directory
mkdir -p $W/final_suite_rerun && mkdir -p $W/final_suite_rerun && nohup $W/run_suite.sh $W/final_suite_rerun > /dev/null 2>&1 &
# example workflows (step 08 limited to 200 trees)
PT_CODE=$A PHYLOTRACER_EXAMPLE_OUT=$W/ex_rerun bash $W/run_examples.sh
diff -rq $W/ex_baseline $W/ex_rerun -x '*.pdf' -x '*.PDF' -x '*.png' -x '*run_info.json' -x 'std*.log' -x mplcache -x run.log
# order/renaming invariance
$W/perm/perm_run.sh $A $W/perm/out_rerun && cat $W/perm/out_rerun/compare.txt
```
`$W/run_suite.sh` takes an output directory, which must exist (`mkdir -p` first).
