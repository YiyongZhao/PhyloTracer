"""Legacy GD helpers remain available. The target-first CLI bypasses the GD gate."""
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


@pytest.mark.parametrize('case,target', [(ONE_HYBRID,'H'),(HYBRID_CLADE,'H1,H2')])
def test_target_first_overcomes_gd_blindspot(tmp_path,monkeypatch,case,target):
    from _release_helpers import run_main
    import json
    assert _n_gd(case)==0
    (tmp_path/'sp').write_text(case[0])
    (tmp_path/'tree').write_text(case[1])
    (tmp_path/'gf').write_text('f\ttree\n')
    (tmp_path/'map').write_text(''.join(f"{g}\t{g.split('_')[0]}\n" for g in PhyloTree(case[1]).get_leaf_names()))
    assert run_main(monkeypatch,tmp_path,'Hybrid_Tracer','--input_GF_list','gf','--input_imap','map',
        '--input_sps_tree','sp','--mrca_node','P1,P2','--target_species',target,'--copy_mode','two_clades',
        '--min_classified','1','--min_pair','1','--output_dir','out')==0
    d=json.loads((tmp_path/'out/hybrid_decision.json').read_text())
    assert d['parents']==['P1','P2'] and d['hyde_status']=='NOT_REQUESTED'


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
    assert _hybrid_tracer_gds(case, dup_species_num=2, deepvar=1) == 0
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
                               "--input_sps_tree", "sp.nwk", "--input_imap", "g.imap", "--target_species", "A", "--mrca_node", "A,B", *extra])


def test_no_gd_filters_in_cli():
    args=_cli_args()
    assert (args.sister_support,args.copy_support,args.hyde)==(50,0,False)
    assert not any(hasattr(args,k) for k in ['gd_support','deepvar','dup_species_num','subclade_support'])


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
    from phylotracer import hybrid_parents
    monkeypatch.setattr(hybrid_parents,'run',lambda args,*a:seen.update(vars(args)))
    monkeypatch.chdir(tmp_path)
    cli.handle_hybrid_tracer(_cli_args('--sister_support','70','--copy_support','20'))
    assert (seen['sister_support'],seen['copy_support'])==(70,20)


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
    assert stop.value.args[0] == dict(
        gd_support=70,
        subclade_support=20,
        dup_species_num=1,
        dup_species_proportion=0.25,
        deepvar=3,
        audit={},
        audit_target=None,
        stages=dict.fromkeys(
            (
                "excluded_nonbranching",
                "excluded_untyped",
                "excluded_node_count",
                "excluded_node_asymmetry",
                "retained",
            ),
            0,
        ),
    )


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
