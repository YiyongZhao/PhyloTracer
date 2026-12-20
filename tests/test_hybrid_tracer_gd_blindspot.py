"""Known limit (folder 73): Hybrid_Tracer detects duplications with the GD_Detector rule at the
GD_Detector defaults (gd_support 50, dup_species_num 2, deepvar 1), so the duplication created by an
allopolyploidy is missed when one species descends from the hybrid or when the hybrid lineage lies
more than one species-tree level below the node the duplication maps to. The five detection values
are options (--gd_support, --subclade_support, --dup_species_proportion, --dup_species_num,
--deepvar); the defaults stay because relaxing them raised false calls together with detections in
the pre-registered test of folder 73 (5_revision/73_hybrid_tracer_gd_blindspot_docs/OUTCOME.md).
Even when detected, that duplication gives HyDe no column with both parents (last test).
The xfail tests turn green only if the defaults change.
"""

import pytest
from ete3 import PhyloTree

from phylotracer import annotate_gene_tree, find_dup_node, num_sptree, num_tre_node
from phylotracer.Hybrid_Tracer import get_gd_count_dic_and_gd_type_dic

# allopolyploid H (copies sister to P1 and to P2), parents far apart; and a two-species hybrid clade
ONE_HYBRID = ("(((((H,P1),A),B),(P2,C)),O);",
              "(((((H_1,P1_1),A_1),B_1),((H_2,P2_1),C_1)),O_1);")
HYBRID_CLADE = ("((((((H1,H2),P1),A),B),(P2,C)),O);",
                "((((((H1_1,H2_1),P1_1),A_1),B_1),(((H1_2,H2_2),P2_1),C_1)),O_1);")


def _n_gd(case, **kw):
    species_tree, gene_tree = PhyloTree(case[0]), PhyloTree(case[1])
    num_tre_node(species_tree)  # internal species-tree nodes are named in every module
    annotate_gene_tree(gene_tree, species_tree)
    return len(find_dup_node(gene_tree, species_tree, **kw))


@pytest.mark.xfail(strict=True, reason="folder 73: one hybrid species -> no GD at Hybrid_Tracer defaults")
def test_allopolyploid_gd_of_one_hybrid_species_detected_at_hybrid_tracer_settings():
    assert _n_gd(ONE_HYBRID) == 1


@pytest.mark.xfail(strict=True, reason="folder 73: hybrid clade > 1 level deep -> no GD at deepvar 1")
def test_allopolyploid_gd_of_deep_hybrid_clade_detected_at_hybrid_tracer_settings():
    assert _n_gd(HYBRID_CLADE) == 1


def test_the_same_gds_are_found_with_relaxed_settings():
    """The trees do hold the duplication: relaxed settings find it (guards the xfails above)."""
    assert _n_gd(ONE_HYBRID, dup_species_num=1, max_topology_distance=5) == 1
    assert _n_gd(HYBRID_CLADE, max_topology_distance=5) == 1


def _hybrid_tracer_gds(case, **kw):
    species_tree = num_sptree(PhyloTree(case[0], format=1))
    genes = PhyloTree(case[1]).get_leaf_names()
    gd_count_dic, _ = get_gd_count_dic_and_gd_type_dic({"fam1": case[1]}, {g: g for g in genes}, species_tree, **kw)
    return sum(len(v) for v in gd_count_dic.values())


@pytest.mark.parametrize("case, kw", [
    (ONE_HYBRID, dict(dup_species_num=1, deepvar=5)),
    (HYBRID_CLADE, dict(deepvar=5)),
])
def test_hybrid_tracer_detection_options_reach_find_dup_node(case, kw):
    assert _hybrid_tracer_gds(case) == 0
    assert _hybrid_tracer_gds(case, **kw) == 1


def test_hybrid_tracer_support_and_proportion_options_reach_find_dup_node():
    # the GD node and its children carry support 60 (0-100 scale)
    case = ("((((((H,P1),A),B),(P2,C)),O),Q);",
            "((((((H_1,P1_1)60,A_1)60,B_1)60,((H_2,P2_1)60,C_1)60)60,O_1)60,Q_1);")
    kw = dict(dup_species_num=1, deepvar=5)
    assert _hybrid_tracer_gds(case, **kw) == 1
    assert _hybrid_tracer_gds(case, gd_support=70, **kw) == 0
    assert _hybrid_tracer_gds(case, subclade_support=70, **kw) == 0
    assert _hybrid_tracer_gds(case, dup_species_proportion=0.5, **kw) == 0  # 1 shared of 6 species


def _cli_args(*extra):
    from phylotracer.Phylo_Tracer import _parser
    return _parser.parse_args(["Hybrid_Tracer", "--input_GF_list", "gf.txt", "--input_Seq_GF_list", "aln.txt",
                               "--input_sps_tree", "sp.nwk", "--input_imap", "g.imap", *extra])


def test_hybrid_tracer_detection_defaults_equal_gd_detector():
    from phylotracer.Phylo_Tracer import _parser
    gd = _parser.parse_args(["GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "g.imap",
                             "--input_sps_tree", "sp.nwk"])
    ht = _cli_args()
    for opt in ("gd_support", "subclade_support", "dup_species_proportion", "dup_species_num", "deepvar"):
        assert getattr(ht, opt) == getattr(gd, opt), opt
    assert (ht.gd_support, ht.subclade_support, ht.dup_species_proportion, ht.dup_species_num, ht.deepvar) \
        == (50, 0, 0, 2, 1)


@pytest.mark.parametrize("bad", [
    ["--dup_species_num", "0"], ["--deepvar", "-1"], ["--gd_support", "101"],
    ["--subclade_support", "-5"], ["--dup_species_proportion", "1.5"], ["--dup_species_num", "1.5"],
])
def test_hybrid_tracer_detection_options_are_checked(bad):
    with pytest.raises(SystemExit):
        _cli_args(*bad)


def test_hybrid_tracer_handler_passes_detection_options(monkeypatch, tmp_path):
    import phylotracer.Phylo_Tracer as cli

    (tmp_path / "sp.nwk").write_text("((A,B),C);\n")
    (tmp_path / "t.nwk").write_text("((A_1,B_1),C_1);\n")
    (tmp_path / "a.fa").write_text(">A_1\nACGT\n>B_1\nACGT\n>C_1\nACGT\n")
    (tmp_path / "gf.txt").write_text(f"f1\t{tmp_path / 't.nwk'}\n")
    (tmp_path / "aln.txt").write_text(f"f1\t{tmp_path / 'a.fa'}\n")
    (tmp_path / "g.imap").write_text("A_1\tA\nB_1\tB\nC_1\tC\n")
    seen = {}
    monkeypatch.setattr(cli, "hyde_main", lambda *a, **kw: seen.update(kw))
    monkeypatch.chdir(tmp_path)
    args = cli._parser.parse_args([
        "Hybrid_Tracer", "--input_GF_list", "gf.txt", "--input_Seq_GF_list", "aln.txt",
        "--input_sps_tree", "sp.nwk", "--input_imap", "g.imap", "--gd_support", "70",
        "--subclade_support", "20", "--dup_species_proportion", "0.25", "--dup_species_num", "1", "--deepvar", "3"])
    cli.handle_hybrid_tracer(args)
    assert (seen["gd_support"], seen["subclade_support"], seen["dup_species_proportion"],
            seen["dup_species_num"], seen["deepvar"]) == (70, 20, 0.25, 1, 3)


def test_hyde_main_passes_detection_options(monkeypatch):
    import phylotracer.Hybrid_Tracer as ht

    class Stop(Exception):
        pass

    def stub(*args, **kw):
        raise Stop(kw)

    monkeypatch.setattr(ht, "get_gd_count_dic_and_gd_type_dic", stub)
    with pytest.raises(Stop) as stop:
        ht.hyde_main({}, {}, PhyloTree("((A,B),C);"), {}, {}, gd_support=70, subclade_support=20,
                     dup_species_num=1, dup_species_proportion=0.25, deepvar=3)
    assert stop.value.args[0] == dict(gd_support=70, subclade_support=20, dup_species_num=1,
                                      dup_species_proportion=0.25, deepvar=3, audit={}, audit_target=None)


def test_allopolyploid_gd_gives_no_matrix_column_with_both_parents():
    """Even when the allopolyploid duplication is detected, process_one_gd makes one column per
    single-copy child clade, so P1 and P2 never share a column; such columns lack a species of the
    analysed clade and clean_matrix_by_dash_count removes them. The duplication itself gives HyDe
    no site for the (P1, H, P2) triple (folder 73 self-review)."""
    from phylotracer.Hybrid_Tracer import clean_matrix_by_dash_count, get_outgroup_gene, process_one_gd

    species_tree = PhyloTree("((((P1,H),P2),E),O);")
    gene_tree = PhyloTree("((((P1_1,H_1),(H_2,P2_1)),E_1),O_1);")
    annotate_gene_tree(gene_tree, species_tree)
    (gd,) = find_dup_node(gene_tree, species_tree, dup_species_num=1, max_topology_distance=5)
    matrix = process_one_gd(gd, get_outgroup_gene(gd, "E"))
    assert matrix.shape[1] == 2
    assert not any(matrix.loc["P1", c] != "-" and matrix.loc["P2", c] != "-" for c in matrix.columns)
    # min species per column = clade (P1, H, P2) + outgroup = 4
    assert clean_matrix_by_dash_count(matrix, min_species_per_column=4).shape[1] == 0
