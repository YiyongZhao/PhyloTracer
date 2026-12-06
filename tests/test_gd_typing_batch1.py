"""GD typing must not depend on how trees are written, and strict mode must
check species coverage before depth.

Background (review 2026-12-05):
- relaxed AXBB vs AABX depended on which species-tree child was written first;
- strict mode compared depths only, so a copy that lost a whole child lineage
  was typed AABB, and the result flipped when gene-tree children were swapped.
The asymmetric classes are now reported as one class, ``Asymmetric``, together
with the species-tree lineage that kept only one copy.
"""

import os
import subprocess
import sys

import pandas as pd
import pytest
from ete3 import PhyloTree

from phylotracer import annotate_gene_tree, num_sptree, num_tre_node
from phylotracer.GD_Detector import (
    classify_gd_relaxed,
    classify_gd_strict,
    normalize_model,
)

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

SP = "((a1,a2),(b1,b2));"
SP_REV = "((b2,b1),(a2,a1));"
SP_DEEP = "(((a1,a2),a3),((b1,b2),b3));"


def _gd(gene_newick, sp_newick):
    sp = PhyloTree(sp_newick)
    num_sptree(sp)
    gt = PhyloTree(gene_newick)
    num_tre_node(gt)
    annotate_gene_tree(gt, sp)
    return gt, sp


def _lineage_species(sp, name):
    return set((sp & name).get_leaf_names())


# ---------------------------------------------------------------- normalize


@pytest.mark.parametrize("raw,expected", [
    ("AABB", "AABB"),
    ("AXBB", "Asymmetric"), ("XABB", "Asymmetric"),
    ("AABX", "Asymmetric"), ("AAXB", "Asymmetric"),
    ("AXBX", "Complex"), ("XXBB", "Complex"), ("XXXX", "Complex"),
    # legacy labels from older result files
    ("ABAB", "AABB"), ("ABB", "Asymmetric"), ("AAB", "Asymmetric"),
])
def test_normalize_model(raw, expected):
    assert normalize_model(raw) == expected


# ---------------------------------------------------------------- relaxed


def test_relaxed_symmetric():
    gt, sp = _gd("((a1_1,b1_1),(a1_2,b1_2));", SP)
    gd_type, lineage = classify_gd_relaxed(gt, sp)
    assert gd_type == "AABB" and lineage is None


def test_relaxed_asymmetric_names_the_single_copy_lineage():
    # copy 2 lacks the b lineage -> b lineage kept one copy
    gt, sp = _gd("((a1_1,b1_1),(a1_2,a2_2));", SP)
    gd_type, lineage = classify_gd_relaxed(gt, sp)
    assert gd_type == "Asymmetric"
    assert _lineage_species(sp, lineage) == {"b1", "b2"}


def test_relaxed_does_not_depend_on_species_tree_child_order():
    gene = "((a1_1,b1_1),(a1_2,a2_2));"
    gt1, sp1 = _gd(gene, SP)
    gt2, sp2 = _gd(gene, SP_REV)
    t1, l1 = classify_gd_relaxed(gt1, sp1)
    t2, l2 = classify_gd_relaxed(gt2, sp2)
    assert t1 == t2 == "Asymmetric"
    assert _lineage_species(sp1, l1) == _lineage_species(sp2, l2) == {"b1", "b2"}


def test_relaxed_does_not_depend_on_gene_tree_child_order():
    t1, l1 = classify_gd_relaxed(*_gd("((a1_1,b1_1),(a1_2,a2_2));", SP))
    gt, sp = _gd("((a2_2,a1_2),(b1_1,a1_1));", SP)
    t2, l2 = classify_gd_relaxed(gt, sp)
    assert t1 == t2 and _lineage_species(sp, l2) == {"b1", "b2"}


# ---------------------------------------------------------------- strict


def test_strict_equals_relaxed_without_losses():
    gene = "(((a1_1,a2_1),(b1_1,b2_1)),((a1_2,a2_2),(b1_2,b2_2)));"
    gt, sp = _gd(gene, SP)
    assert classify_gd_strict(gt, sp, 1) == classify_gd_relaxed(gt, sp) == ("AABB", None)


def test_strict_detects_lost_lineage():
    # old strict typed this AABB: copy 2 = (a1,a2) has lost the whole b lineage
    gene = "(((a1_1,a2_1),(b1_1,b2_1)),(a1_2,a2_2));"
    gt, sp = _gd(gene, SP)
    gd_type, lineage = classify_gd_strict(gt, sp, 1)
    assert gd_type == "Asymmetric"
    assert _lineage_species(sp, lineage) == {"b1", "b2"}


def test_strict_does_not_depend_on_gene_tree_child_order():
    g1 = "(((a1_1,a2_1),a3_1),((b1_1,b2_1),b3_1)),(((a1_2,a2_2),a3_2),b1_2);"
    g2 = "(b1_2,((a2_2,a1_2),a3_2)),((b3_1,(b2_1,b1_1)),(a3_1,(a2_1,a1_1)));"
    r1 = classify_gd_strict(*_gd("(" + g1 + ");", SP_DEEP), 1)
    gt, sp = _gd("(" + g2 + ");", SP_DEEP)
    r2 = classify_gd_strict(gt, sp, 1)
    assert r1[0] == r2[0]


def test_strict_depth_rule_marks_shallow_coverage():
    # copy 2 covers the b lineage only through b1 (two levels below the b clade):
    # covered in relaxed mode, but fails the depth check at deepvar=1
    sp_newick = "(((a1,a2),a3),((b1,b2),b3));"
    gene = "((((a1_1,a2_1),a3_1),((b1_1,b2_1),b3_1)),(((a1_2,a2_2),a3_2),b1_2));"
    gt, sp = _gd(gene, sp_newick)
    assert classify_gd_relaxed(gt, sp)[0] == "AABB"
    gd_type, lineage = classify_gd_strict(gt, sp, 1)
    assert gd_type == "Asymmetric"
    assert _lineage_species(sp, lineage) == {"b1", "b2", "b3"}
    # with a looser depth tolerance the shallow coverage is accepted
    assert classify_gd_strict(gt, sp, 2)[0] == "AABB"


# ---------------------------------------------------------------- end to end


def _write_case(tmp_path, trees, sp_newick):
    (tmp_path / "sp.nwk").write_text(sp_newick + "\n")
    lines, leaves = [], set()
    for i, t in enumerate(trees):
        p = tmp_path / f"t{i}.nwk"
        p.write_text(t + "\n")
        lines.append(f"OG{i}\t{p}")
        leaves |= set(PhyloTree(t).get_leaf_names())
    (tmp_path / "gf.imap").write_text("\n".join(lines) + "\n")
    (tmp_path / "g2s.imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(leaves)))


def _cli(tmp_path, *args):
    env = dict(os.environ, PYTHONPATH=REPO_ROOT, PYTHONHASHSEED="0")
    p = subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", *args],
                       cwd=tmp_path, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-2000:]
    return p


SP_E2E = "(((a1,a2),(b1,b2)),c);"
SP_E2E_REV = "(c,((b2,b1),(a2,a1)));"
TREES = [
    # GD with copy 2 lacking the b lineage -> Asymmetric, single-copy lineage = b
    "((((a1_1:1,a2_1:1)90:1,(b1_1:1,b2_1:1)90:1)90:1,(a1_2:1,a2_2:1)90:1)90:1,c_1:1)90;",
    # symmetric GD whose first child clade has support 40 (dropped at --subclade_support 50)
    "((((a1_1:1,a2_1:1)90:1,(b1_1:1,b2_1:1)90:1)40:1,((a1_2:1,a2_2:1)90:1,(b1_2:1,b2_2:1)90:1)90:1)90:1,c_1:1)90;",
]
DET = ["--gd_support", "50", "--subclade_support", "50", "--dup_species_proportion", "0",
       "--dup_species_num", "2", "--deepvar", "1"]


def _detector(tmp_path, sp_newick, out, mode="relaxed"):
    _write_case(tmp_path, TREES, sp_newick)
    _cli(tmp_path, "GD_Detector", "--input_GF_list", "gf.imap", "--input_imap", "g2s.imap",
         "--input_sps_tree", "sp.nwk", *DET, "--gdtype_mode", mode, "--output_dir", out)
    return pd.read_csv(tmp_path / out / f"gd_result_{mode}.txt", sep="\t")


def test_gd_result_has_node_and_lineage_columns_and_is_order_invariant(tmp_path):
    a = _detector(tmp_path, SP_E2E, "o1")
    b = _detector(tmp_path, SP_E2E_REV, "o2")
    assert len(a) and set(a["gd_type"]) == {"Asymmetric"}
    # S-node labels depend on how the species tree is written (as for the `level`
    # column), so compare the single-copy lineage by its species set
    def lineage_species(run, label):
        t = PhyloTree(str(tmp_path / run / "numed_sptree.nwk"), format=1)
        return frozenset((t & label).get_leaf_names())
    la = {lineage_species("o1", x) for x in a["single_copy_lineage"]}
    lb = {lineage_species("o2", x) for x in b["single_copy_lineage"]}
    assert la == lb == {frozenset({"b1", "b2"})}
    assert {"gd_node", "single_copy_lineage"} <= set(a.columns)
    assert list(a.columns[:11]) == ["#tree_ID", "gd_id", "gd_support", "gene1", "gene2", "level",
                                    "species", "GD_dup_sps", "dup_ratio", "gd_type", "comment"]
    assert set(a["gd_type"]) <= {"AABB", "Asymmetric", "Complex"}
    # species-tree child order must not change types; the lineage is named by its species
    key = ["#tree_ID", "gd_node"]
    ta = a.drop_duplicates(key).set_index(key)["gd_type"].to_dict()
    tb = b.drop_duplicates(key).set_index(key)["gd_type"].to_dict()
    assert ta == tb
    summ = pd.read_csv(tmp_path / "o1" / "gd_type_relaxed.tsv", sep="\t")
    assert {"AABB", "Asymmetric", "Complex"} <= set(summ.columns)
    assert not {"AXBB", "AABX"} & set(summ.columns)


def test_loss_tracker_accepts_detector_thresholds_and_shares_event_key(tmp_path):
    det = _detector(tmp_path, SP_E2E, "det")
    assert len(det)
    _cli(tmp_path, "GD_Loss_Tracker", "--input_GF_list", "gf.imap", "--input_imap", "g2s.imap",
         "--input_sps_tree", "sp.nwk", *DET, "--output_dir", "loss")
    loss = pd.read_csv(tmp_path / "loss" / "gd_loss.csv")
    assert "GD node" in loss.columns
    det_keys = set(zip(det["#tree_ID"], det["gd_node"]))
    loss_keys = set(zip(loss["Tree ID"], loss["GD node"]))
    assert det_keys == loss_keys
    # with the tracker's previous built-in child-clade support (0) the low-support GD returns
    _cli(tmp_path, "GD_Loss_Tracker", "--input_GF_list", "gf.imap", "--input_imap", "g2s.imap",
         "--input_sps_tree", "sp.nwk", "--output_dir", "loss_default")
    loss0 = pd.read_csv(tmp_path / "loss_default" / "gd_loss.csv")
    assert set(zip(loss0["Tree ID"], loss0["GD node"])) > loss_keys


def test_gd_visualizer_counts_merged_and_legacy_labels():
    from phylotracer.GD_Visualizer import get_present_gd_types
    count_dic = {"S1": {"AABB": 3, "Asymmetric": 1}, "S2": {"Complex": 2}}
    assert get_present_gd_types(count_dic) == ["AABB", "Asymmetric", "Complex"]


def test_hybrid_tracer_node_selection_uses_merged_class():
    from collections import Counter
    from phylotracer.Hybrid_Tracer import get_process_gd_clade
    types = {"S1": Counter({"AABB": 9, "Asymmetric": 1}), "S2": Counter({"AABB": 9}),
             "S3": Counter({"AABB": 5, "Asymmetric": 4})}
    counts = {"S1": ["g1"], "S2": ["g2"], "S3": ["g3"]}
    assert [k for k, _ in get_process_gd_clade(types, counts)] == ["S1"]
