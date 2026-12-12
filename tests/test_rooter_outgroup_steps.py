"""Phylo_Rooter outgroup handling, user step list of 2026-12-12 (steps 1-5, 7).

Step 1: the root-to-tip spread used to rank statistical candidates is the mean
absolute deviation from the median, not the MAD rooting of Tria et al. 2017; the
helper and the candidate label are renamed (TipDev), and root_main no longer
computes a species-tree basal set only to log it. Rooting is unchanged.
"""

from ete3 import Tree

import phylotracer.Phylo_Rooter as PR


def test_step1_tipdev_name_and_label():
    assert not hasattr(PR, "_tip_distance_mad")
    tree = Tree("((A_1:1,B_1:2):1,(C_1:3,D_1:1):2);")
    assert PR._tip_distance_meandev(tree) >= 0
    tipdev, minvar = PR._select_statistical_root_candidate_descriptors(tree, max_candidates=2)
    assert tipdev and all(c.method == "TipDev" for c in tipdev)
    assert all(c.method == "MinVar" for c in minvar)


def test_step1_root_main_does_not_compute_the_basal_set(monkeypatch, tmp_path):
    def boom(*_a, **_k):
        raise AssertionError("get_species_tree_basal_set called")
    monkeypatch.setattr(PR, "get_species_tree_basal_set", boom)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PHYLTR_OUTPUT_DIR_EXPLICIT", "1")
    sp = Tree("((A,B),C);")
    (tmp_path / "t.nwk").write_text("((A_1:1,B_1:1):1,C_1:1);\n")
    PR.root_main({"t": str(tmp_path / "t.nwk")}, {"A_1": "A_1", "B_1": "B_1", "C_1": "C_1"},
                 {"A_1": "A_1", "B_1": "B_1", "C_1": "C_1"}, sp)
