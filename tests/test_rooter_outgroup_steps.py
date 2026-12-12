"""Phylo_Rooter outgroup handling, user step list of 2026-12-12 (steps 1-5, 7).

Step 1: root_main does not compute a species-tree basal set only to log it.
(The TipDev/MinVar candidates were removed with the composite score in 1.1.0.)
"""

from ete3 import Tree

import phylotracer.Phylo_Rooter as PR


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
