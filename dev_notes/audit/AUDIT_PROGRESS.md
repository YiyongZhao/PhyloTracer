# AUDIT_PROGRESS — single-agent scientific audit (2026-12-11)

- Baseline SHA: `5d230ea4` (tag `v1.1.0-rc1`, branch `release/v1.1.0-prep`)
- Audit branch: `audit/single-agent-20261211` (worktree `5_revision/11_single_agent_audit/PhyloTracer`, created from clean HEAD; the release worktree and its untracked files are not touched)
- Python 3.12.16, ete3 3.1.3, numpy 2.5.5, pandas 3.1.2, PyQt5 5.15.11 (`/home/yz3676/yz3676/openclaw/2026-12-10/rev00_release/envs/py312`); `phylotracer.__file__` resolves to this worktree with `PYTHONPATH=<worktree>`
- Baseline suite: 637 passed, 0 skipped, 0 xfail, 0 failed (17:42, coverage 59 %)
- Baseline examples: 22/22 steps exit 0 (example 08 limited to the first 200 trees; frozen code copy of `5d230ea4`)
- Logs and scratch: `$CLAUDE_WORKDIR/pt_audit/` on bl01 (not part of the report)

Status values: pending / inspected / verified for stated cases / blocked / needs author.

| # | Item | Status | Check / test ID | Finding | Next action |
|---|------|--------|-----------------|---------|-------------|
| 0a | Shared: mapping-file reading (`read_and_return_dict`, `gene_id_transfer`) | verified for stated cases (fixed) | `tests/test_audit_mapping_ids.py` (5); probe `checks/numeric_ids` | **Bug P1, fixed (d36aec5a).** pandas type guessing changed numeric IDs: `001` -> `1.0`, taxon IDs `3702` -> int, family `007` -> `7`, `NA` -> missing. GD_Detector with numeric species skipped every tree (`Node not found`, exit 1) | none |
| 0b | Shared: gene-name -> species, voucher renaming, A/B voucher order | verified for stated cases | mapping tests; HaploFinder label check below | vouchers are sorted and zipped with sorted species names, so sorted voucher order = sorted species order | none |
| 0c | Shared: tree readers, support scale, default support/length | inspected | `test_audit_missing_branch_lengths.py`; reading of `read_tree`, `infer_support_scale` | missing support counts as fully supported (author decision); `_apply_internal_label_supports` warning says "treated as missing" although ete3's default 1.0 is kept (wording only) | author: wording of the warning |
| 0d | Shared: tree writer `serialize_tree_by_input_branch_length_style` | verified for stated cases (fixed) | `tests/test_audit_missing_branch_lengths.py` (5) | **Bug P1, fixed (e5a9510b).** cladograms were written with `:1` on every branch (ete3 default); zero lengths are kept | none |
| 0e | Shared: `find_dup_node`, `annotate_gene_tree` gates (support, overlap, proportion, deepvar) | verified for stated cases | `test_audit_gd_detector_cases.py` CLI tests; mutations killed (union denominator, deepvar `>=`) | denominator = species under the mapped species-tree node (README); deepvar boundary inclusive | none |
| 0f | Shared: `input_checks` preflight, `run_info.json`, `parallel.map_ordered` | inspected | full suite; example runs | no finding | none |
| 1 | PhyloTree_CollapseExpand | verified for stated cases | `test_audit_missing_branch_lengths.py`; example m03 | collapse adds the collapsed length to the children (as documented); `--revert` gives an arbitrary binary resolution with zero-length edges, not the original tree | author: document `--revert` |
| 2 | PhyloSupport_Scaler | inspected | `test_audit_missing_branch_lengths.py`; example m04 | scale is the max support over all nodes incl. leaves/root, `infer_support_scale` excludes them (minor inconsistency) | author |
| 3 | BranchLength_NumericConverter | verified for stated cases (fixed) | `test_audit_missing_branch_lengths.py` | same `:1` bug as 0d, fixed | none |
| 4 | Phylo_Rooter | verified for stated cases | `test_audit_rooter_scoring.py` (5); `checks/check_reroot.py` on example m01 (100 trees: leaf set, unrooted splits, patristic distances preserved, 0 problems) | scoring matches a hand-scored table; BLV/MAD/MinVar use ete3 unit lengths on cladograms; input polytomies get arbitrary resolutions | author: cladogram + polytomy caveats |
| 5 | SpeciesCluster_Distance (+ MulRF_Distance alias) | verified for stated cases | `checks/scd`: equivalent two-copy tree -> 0; `((A,C),(B,C))` vs `((A,B),C)` -> 3/3 = 1.0; mixed -> 1/3 | matches README (normalised by the sum of cluster counts) | none |
| 6 | OrthoFilter_LB | verified for stated cases | `checks/bl`; formula vs README | RRBR/SRBR match README; works on unit lengths for cladograms | none |
| 7 | OrthoFilter_Mono | needs author | `checks/mono/gen_mono.py` (33 tips) | `--max_remove_fraction` is applied per round on the pruned tree: 2 tips removed while the documented cap is max(0.05*33,1) = 1 | author: per-round vs total cap |
| 8 | TreeTopology_Summarizer | verified for stated cases | `checks/topo` (3 trees, one rotated) | rotated tree counted with its equal; counts 2/1; A8 (order-dependent relative groups) kept as decided | none |
| 9 | Tree_Visualizer | inspected | example m09; help/default check | doc default of `--dup_species_proportion` was 0.2, code 0 -> docs fixed (26fa6a2b) | none |
| 10 | GD_Detector | verified for stated cases | `test_audit_gd_detector_cases.py` (26), `test_gd_detector.py::test_axbb_pattern` strengthened; permutation test (234 events) | typing, swapped children, strict gap, 1/4 vs 0.30 threshold, deepvar below/at/above all as hand-derived. `GD_ratio` = GD / NUM can exceed 100 % (nested duplications: 3/2 = 150 %), undocumented | author: define or rename `GD_ratio` |
| 11 | GD_Visualizer | verified for stated cases | example m11 vs `gd_result` | counts = unique `gd_id` per node, equal to the table (relaxed and strict) | none |
| 12 | GD_Loss_Tracker | verified for stated cases (fixed) | `test_audit_gd_loss_cases.py` (10); permutation test (2,263 rows) | hand paths, 2_2 with 3:1 genes, 2->0 vs 2->1->0, parsimony 1 vs accumulate 2, `--gd_node` origin, mixed/invalid pairs exit 2. **Bug P3, fixed (26fa6a2b):** gates had no range check (ratio 1.5 dropped all internal losses, exit 0). Species gate drops (does not re-expand) rejected clades, as documented | author: species-gate semantics |
| 13 | GD_Loss_Visualizer | verified for stated cases (warning added) | `test_audit_loss_visualizer_counts.py` (5) | node-summary counts = hand counts in both modes. **P3, mitigated (4dabce41):** without the node summary, parsimony counts drop terminal-branch losses silently; now warns | author: real fallback, if wanted |
| 14 | Ortho_Retriever | verified for stated cases | mapping tests (numeric family IDs, lengths); tiny case in `checks/ortho` | lengths decide the principal copy; outgroup rule holds; lengths now converted to numbers (part of d36aec5a) | none |
| 15 | Hybrid_Tracer | inspected | `checks/hyde`; code reading | PHYLIP truncation harmless (rows mapped by order); Bonferroni per HyDe run, not global; `--outgroup_species` ignored without `--mrca_node` (logged); per-GD `except Exception: continue` (known) | author: correction scope |
| 16 | Hybrid_Visualizer | inspected | code reading of `parse_hyde_out`, `pool_node_records`, `create_hot_map_leaf` | orientation consistent: both HyDe orientations pooled as share of the row parent; leaf mode keeps the lower-p orientation | none |
| 17 | HaploFinder | needs author | `checks/haplo/probe.py`; code reading | position = WGDI gene order (col 6, as documented); pairs are written species_a then species_b. Speciation (red) pairs are de-duplicated by the species_b gene only: tree `((A_1,A_2),B_1)` writes A_1-B_1 and drops A_2-B_1, while `(A_1,(B_1,B_2))` writes both pairs (asymmetric in species_a/species_b). `D_same` branch is unreachable (pairs are always across the two children). Subgenome labels follow sorted species order (as documented) | author: one partner per species_b gene, or all pairs? |
| 18 | Order / renaming invariance (GD_Detector, GD_Loss_Tracker) | verified for stated cases | `perm/` (100 example trees; sibling shuffle; reversed family order + bijective gene renames) | identical multisets (relaxed, strict, parsimony, accumulate, node summaries); comparator detects relaxed vs strict (8 events) and a 1-row perturbation | none |
| 19 | Matched end-to-end workflows | verified for stated cases | `ex_baseline` vs `ex_patched` (22 steps each, 08 limited to 200 trees) | all text outputs identical; stderr differs only in progress bars/timings; WARNING/ERROR lines identical | none |
| 20 | Performance | inspected | cProfile, Phylo_Rooter on 10 trees | only measured bottleneck: Phylo_Rooter (~1-2 min per 100 trees; others < 10 s). Hot spots: candidate-root deep copies (`_materialize_root_candidate`, ~28 %), `annotate_gene_tree` (~21 %). No change made | author, if speed matters |

Final state: 8 audit commits on top of `5d230ea4`.
- Full suite: 693 passed, 0 skipped, 0 failed (coverage 61 %).
- Examples: 22/22 pass, and the text outputs are identical to baseline.
- Ruff: no new finding in any changed file.
- Details are in `AUDIT_REPORT.md`.
