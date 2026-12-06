"""Every module reads node support with the same tree-level rule.

Background (review 2026-12-05, decision 2026-12-06): GD_Detector, GD_Loss_Tracker,
Phylo_Rooter and Tree_Visualizer decide the support scale once per tree
(``infer_support_scale``) and take the root support from the root edge, while
HaploFinder, Hybrid_Tracer and ``calculate_gd_num`` still used ``judge_support``,
which turns any value <= 1 into 100 % (so a 1 % bootstrap passed a 50 % cutoff)
and read ete3's default 1.0 at the root (so every root duplication passed).
"""

from ete3 import PhyloTree

from phylotracer import (
    annotate_gene_tree,
    calculate_gd_num,
    find_dup_node,
    num_sptree,
    num_tre_node,
    read_phylo_tree,
)

SP = "(((a,b),c),d);"
# 0-100 tree; the GD node (a,b),(a,b) has bootstrap 1, i.e. 1 %
LOW_GD = "((((a_1:1,b_1:1)90:1,(a_2:1,b_2:1)90:1)1:1,c_1:1)90:1,d_1:1);"
# 0-100 tree rooted on a GD whose root edge has bootstrap 30
ROOT_GD = "(((a_1:1,b_1:1)90:1,c_1:1)30:1,((a_2:1,b_2:1)90:1,c_2:1)30:1);"
# same GD node with high support (control)
HIGH_GD = LOW_GD.replace(")1:1,c_1", ")95:1,c_1")


def _annotated(gene_newick, sp_newick=SP):
    sp = PhyloTree(sp_newick)
    num_sptree(sp)
    gt = PhyloTree(gene_newick)
    num_tre_node(gt)
    annotate_gene_tree(gt, sp)
    return gt, sp


def test_find_dup_node_default_reads_one_percent_as_one_percent():
    gt, sp = _annotated(LOW_GD)
    assert find_dup_node(gt, sp) == []
    assert len(find_dup_node(gt, sp, support_scale_mode="legacy")) == 1   # old behaviour
    gt, sp = _annotated(HIGH_GD)
    assert len(find_dup_node(gt, sp)) == 1


def test_find_dup_node_default_uses_root_edge_support():
    gt, sp = _annotated(ROOT_GD)
    assert find_dup_node(gt, sp) == []
    assert len(find_dup_node(gt, sp, support_scale_mode="legacy")) == 1   # ete3 root default 1.0
    assert len(find_dup_node(gt, sp, gd_support=30)) == 1


def test_calculate_gd_num_uses_the_tree_level_rule():
    for nwk, expected in ((LOW_GD, 0), (ROOT_GD, 0), (HIGH_GD, 1)):
        gt, sp = _annotated(nwk)
        assert calculate_gd_num(gt, sp) == expected


def test_hybrid_tracer_counts_only_supported_gds(tmp_path):
    from phylotracer.Hybrid_Tracer import get_gd_count_dic_and_gd_type_dic
    sp = PhyloTree(SP)
    num_sptree(sp)
    tre_dic, genes = {}, set()
    for name, nwk in (("low", LOW_GD), ("high", HIGH_GD), ("root", ROOT_GD)):
        (tmp_path / f"{name}.nwk").write_text(nwk + "\n")
        tre_dic[name] = str(tmp_path / f"{name}.nwk")
        genes |= set(PhyloTree(nwk).get_leaf_names())
    counts, _ = get_gd_count_dic_and_gd_type_dic(tre_dic, {g: g for g in genes}, sp)
    trees = sorted(tid.rsplit("-", 1)[0] for v in counts.values() for tid, _ in v)
    assert trees == ["high"]


# HaploFinder works on renamed genes whose first three letters are the species
# code (ete3's default species naming), so these trees use 3-letter species.
SP3 = "(((aaa,bbb),ccc),ddd);"


def _haplo_tree(tmp_path, nwk):
    nwk = nwk.replace("a_", "aaa_").replace("b_", "bbb_").replace("c_", "ccc_").replace("d_", "ddd_")
    p = tmp_path / "t.nwk"
    p.write_text(nwk + "\n")
    t = read_phylo_tree(str(p))
    sp = PhyloTree(SP3)
    num_sptree(sp)
    annotate_gene_tree(t, sp)
    return t


def test_haplofinder_duplication_nodes_use_the_tree_level_rule(tmp_path):
    from phylotracer.HaploFinder import collect_duplication_nodes_legacy
    assert collect_duplication_nodes_legacy(_haplo_tree(tmp_path, LOW_GD), "aaa", "bbb", 50) == []
    assert collect_duplication_nodes_legacy(_haplo_tree(tmp_path, ROOT_GD), "aaa", "bbb", 50) == []
    assert len(collect_duplication_nodes_legacy(_haplo_tree(tmp_path, HIGH_GD), "aaa", "bbb", 50)) == 1


def test_haplofinder_speciation_pairs_use_the_tree_level_rule(tmp_path):
    from phylotracer.HaploFinder import collect_speciation_pairs
    # 0-100 tree; the a-b speciation node of copy 1 has bootstrap 1 (1 %)
    nwk = "((((a_1:1,b_1:1)1:1,(a_2:1,b_2:1)90:1)90:1,c_1:1)90:1,d_1:1);"
    t = _haplo_tree(tmp_path, nwk)
    lines = []
    collect_speciation_pairs(t, "aaa", "bbb", {g: g for g in t.get_leaf_names()}, lines, set(), 50)
    assert lines == ["aaa_2\tbbb_2\tred\n"]


# ---------------------------------------------------------------- review follow-ups

# 0-100 tree rooted on a GD whose root edge is labelled on one side only (95);
# the other root child holds ete3's default 1.0
ONE_SIDED_ROOT = "(((a_1:1,b_1:1)90:1,c_1:1)95:1,((a_2:1,b_2:1)90:1,c_2:1):1);"


def test_both_root_children_carry_the_root_edge_support():
    from phylotracer import get_node_support, infer_support_scale
    gt, sp = _annotated(ONE_SIDED_ROOT)
    scale = infer_support_scale(gt)
    left, right = gt.get_children()
    assert get_node_support(left, scale) == get_node_support(right, scale) == 95
    # the root GD passes a child-clade cutoff of 50 although one child is unlabelled
    assert len(find_dup_node(gt, sp, clade_support=50)) == 1


def test_haplofinder_reads_a_one_sided_root_label_as_the_root_edge(tmp_path):
    from phylotracer.HaploFinder import collect_duplication_nodes_legacy
    t = _haplo_tree(tmp_path, ONE_SIDED_ROOT)
    assert len(collect_duplication_nodes_legacy(t, "aaa", "bbb", 50)) == 1


def test_haplofinder_rejects_a_gd_whose_child_clade_is_unsupported(tmp_path):
    from phylotracer.HaploFinder import collect_duplication_nodes_legacy
    nwk = "((((a_1:1,b_1:1)1:1,(a_2:1,b_2:1)90:1)95:1,c_1:1)90:1,d_1:1);"
    assert collect_duplication_nodes_legacy(_haplo_tree(tmp_path, nwk), "aaa", "bbb", 50) == []


def test_haplofinder_never_accepts_nodes_inserted_by_polytomy_resolution(tmp_path):
    from phylotracer.HaploFinder import (
        collect_duplication_nodes_legacy,
        resolve_polytomy_marking_new_nodes,
    )
    # unrooted input (trifurcating root): the node ete3 inserts next to a leaf
    # must not be read as the fully supported terminal edge
    nwk = "(aaa_1:1,bbb_1:1,((aaa_2:1,bbb_2:1)90:1,ccc_2:1)95:1);"
    p = tmp_path / "u.nwk"
    p.write_text(nwk + "\n")
    t = read_phylo_tree(str(p))
    resolve_polytomy_marking_new_nodes(t)
    assert sum(getattr(n, "pt_inserted", False) for n in t.traverse()) == 1
    sp = PhyloTree(SP3)
    num_sptree(sp)
    annotate_gene_tree(t, sp)
    assert collect_duplication_nodes_legacy(t, "aaa", "bbb", 50) == []
