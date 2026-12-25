"""Tree_Visualizer: what is drawn must match the inputs.

Every ete3 drawing is also written as SVG (``svg_also``) so that the tests can
read the drawn labels, colours, heat-map cells and GD stars.

Hand-built gene tree T1 (species tree (((Aa,Bb),(Cc,Dd)),Ee)) with three GDs:

    GD1 at S(Aa,Bb,Cc,Dd): copy 1 (((Aa_1,Bb_1),(Aa_3,Bb_3)),(Cc_1,Dd_1)) and
                           copy 2 ((Aa_2,Bb_2),((Cc_2,Dd_2),(Cc_4,Dd_4)))
    GD2 at S(Aa,Bb) inside copy 1: (Aa_1,Bb_1) / (Aa_3,Bb_3)
    GD3 at S(Cc,Dd) inside copy 2: (Cc_2,Dd_2) / (Cc_4,Dd_4)

Category files: Family (with header line) F1 = Aa/Bb genes, F2 = Cc/Dd/Ee genes;
"clade" (no header, so the file name is the column title) Eudicot for every gene
except Ee_1. Heat map (columns s1, s2; colour bins 0-10, 10-20, ..., 90-100, >100):

    Aa_1   5    10.5   -> #006599 #408ca6
    Bb_1  95   150     -> #d55623 #cc3300
    Cc_1  10    50     -> #006599 #ffffcc
    Dd_1  (empty) 0    -> white   #006599
    other genes: not in the matrix -> #f5f5f5
"""

import re

import pytest
from ete3 import Tree

from phylotracer import stable_color_for_label
from phylotracer.Tree_Visualizer import (
    create_species_mappings,
    find_combinations,
    generate_string,
    get_matched_value,
    get_new_sorted_dict,
)

from _cov_helpers import (
    example,
    figure_text,
    needs_qt,
    pdf_has_label,
    rows_by_label,
    run,
    svg_also,
    svg_items,
    svg_texts,
)

COPY1 = "(((Aa_1:1,Bb_1:1)90:1,(Aa_3:1,Bb_3:1)90:1)95:1,(Cc_1:1,Dd_1:1)90:1)95:1"
COPY2 = "((Aa_2:1,Bb_2:1)90:1,((Cc_2:1,Dd_2:1)90:1,(Cc_4:1,Dd_4:1)90:1)95:1)95:1"
T1 = "((" + COPY1 + "," + COPY2 + ")99:1,Ee_1:3);"
GENES = re.findall(r"[A-Z][a-z]_\d+", T1)
SPTREE = "(((Aa,Bb),(Cc,Dd)),Ee);"
HEAT = {"Aa_1": ("5", "10.5"), "Bb_1": ("95", "150"), "Cc_1": ("10", "50"), "Dd_1": ("", "0")}
EXPECTED_HEAT = {"Aa_1": ["#006599", "#408ca6"], "Bb_1": ["#d55623", "#cc3300"],
                 "Cc_1": ["#006599", "#ffffcc"], "Dd_1": ["#ffffff", "#006599"]}
GD_CLADES = {
    "GD1": [g for g in GENES if g != "Ee_1"],
    "GD2": ["Aa_1", "Bb_1", "Aa_3", "Bb_3"],
    "GD3": ["Cc_2", "Dd_2", "Cc_4", "Dd_4"],
}


def family(gene):
    return "F1" if gene[0] in "AB" else "F2"


def _inputs(tmp_path, trees=None, heat=HEAT):
    trees = trees or {"T1": T1}
    lines = []
    genes = set()
    for name, nwk in trees.items():
        (tmp_path / f"{name}.nwk").write_text(nwk + "\n")
        lines.append(f"{name}\t{tmp_path / (name + '.nwk')}")
        genes |= set(re.findall(r"[A-Z][a-z]_\d+", nwk))
    (tmp_path / "gf.txt").write_text("\n".join(lines) + "\n")
    (tmp_path / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in sorted(genes)))
    (tmp_path / "sp.nwk").write_text(SPTREE + "\n")
    (tmp_path / "fam.tsv").write_text("gene_id\tFamily\n" + "".join(f"{g}\t{family(g)}\n" for g in sorted(genes)))
    (tmp_path / "clade.tsv").write_text("".join(f"{g}\tEudicot\n" for g in sorted(genes) if g != "Ee_1"))
    (tmp_path / "hm.txt").write_text("gene\ts1\ts2\n" + "".join(f"{g}\t{a}\t{b}\n" for g, (a, b) in heat.items()))
    return tmp_path


def _draw(tmp_path, monkeypatch, *extra, categories=("fam.tsv", "clade.tsv")):
    svg_also(monkeypatch)
    args = ["Tree_Visualizer", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--output_dir", "out"]
    if categories:
        args += ["--gene_categories", *categories]
    return run(monkeypatch, tmp_path, *args, *extra)


@needs_qt
def test_tip_labels_categories_heat_map_and_gd_stars_match_the_inputs(tmp_path, monkeypatch):
    _inputs(tmp_path)
    code = _draw(tmp_path, monkeypatch, "--input_sps_tree", "sp.nwk", "--heatmap_matrix", "hm.txt",
                 "--visual_gd", "--keep_branch", "1")
    assert code == 0
    out = tmp_path / "out"
    assert pdf_has_label(figure_text(out / "T1"), "T1")
    items = svg_items(out / "T1.svg")
    texts = [i for i in items if i["kind"] == "text"]
    labels = {i["text"] for i in texts}

    # column titles: species, the category files (header line or file name), heat-map columns
    for title in ("    Species", "    Family", "    clade", " s1", " s2"):
        assert title in labels, title

    rows = rows_by_label(items, {f" {g}" for g in GENES})
    assert len(rows) == len(GENES)
    for gene in GENES:
        species = gene.split("_")[0]
        row = rows[f" {gene}"]
        row_texts = {(i["text"], i["fill"]) for i in row if i["kind"] == "text"}
        assert (f" {gene}", stable_color_for_label(species)) in row_texts, gene
        assert (f"  ▐  {species}", stable_color_for_label(species)) in row_texts, gene
        assert (f"  ▐  {family(gene)}", stable_color_for_label(family(gene))) in row_texts, gene
        if gene == "Ee_1":  # not in the clade file: an empty white mark
            assert ("  ▐  ", "#ffffff") in row_texts
            assert not any("Eudicot" in t for t, _ in row_texts)
        else:
            assert ("  ▐  Eudicot", stable_color_for_label("Eudicot")) in row_texts, gene
        cells = [i["fill"] for i in sorted((i for i in row if i["kind"] == "rect"), key=lambda i: i["x"])]
        assert cells == EXPECTED_HEAT.get(gene, ["#f5f5f5", "#f5f5f5"]), gene

    # colour bar legend: 11 bins with their lower bounds
    bar = [i for i in items if i["kind"] == "rect" and i["y"] < min(r["y"] for r in texts if r["text"] == " Aa_1") - 50]
    assert [i["fill"] for i in sorted(bar, key=lambda i: i["x"])] == [
        "#006599", "#408ca6", "#7fb2b2", "#bfd9bf", "#ffffcc", "#f7deab", "#eebc88", "#e69966",
        "#dc7845", "#d55623", "#cc3300"]

    # GD stars: one red star per GD node, plus the legend star in the title
    first_row = min(i["y"] for i in texts if i["text"] == " Aa_1")
    stars = [i for i in texts if i["text"] == "★" and i["fill"] == "#ff0000" and i["y"] > first_row - 50]
    assert len(stars) == 3
    assert "Gene duplication event" in labels
    row_y = {g: next(i["y"] for i in texts if i["text"] == f" {g}") for g in GENES}
    by_depth = sorted(stars, key=lambda s: s["x"])
    # GD1 is the shallowest node; GD2 and GD3 lie between the rows of their own leaves
    assert by_depth[0]["x"] < by_depth[1]["x"] == pytest.approx(by_depth[2]["x"])
    for clade in ("GD2", "GD3"):
        low = min(row_y[g] for g in GD_CLADES[clade])
        high = max(row_y[g] for g in GD_CLADES[clade])
        assert sum(low <= s["y"] <= high for s in by_depth[1:]) == 1, clade
    low = min(row_y[g] for g in GD_CLADES["GD1"])
    high = max(row_y[g] for g in GD_CLADES["GD1"])
    assert low <= by_depth[0]["y"] <= high


@needs_qt
def test_without_visual_gd_no_star_is_drawn(tmp_path, monkeypatch):
    _inputs(tmp_path)
    assert _draw(tmp_path, monkeypatch, categories=()) == 0
    texts = svg_texts(tmp_path / "out" / "T1.svg")
    assert not [i for i in texts if i["text"] == "★" and i["fill"] == "#ff0000"]
    assert "Gene duplication event" not in {i["text"] for i in texts}
    # without category files only the species column is titled
    assert "    Species" in {i["text"] for i in texts}
    assert not (tmp_path / "out" / "genefamily_map2_sptree.png").exists()
    assert not (tmp_path / "out" / "genefamily_map2_sptree.svg").exists()
    assert not (tmp_path / "out" / "genefamily_map2_sptree.pdf").exists()


@needs_qt
@pytest.mark.parametrize("extra", [
    ("--tree_style", "c"),
    ("--keep_branch", "0"),
    ("--tree_style", "c", "--keep_branch", "1"),
])
def test_layout_options_draw_every_gene(tmp_path, monkeypatch, extra):
    _inputs(tmp_path)
    assert _draw(tmp_path, monkeypatch, *extra, categories=("fam.tsv",)) == 0
    labels = {i["text"] for i in svg_texts(tmp_path / "out" / "T1.svg")}
    assert {f" {g}" for g in GENES} <= labels
    assert {"  ▐  F1", "  ▐  F2"} <= labels


@needs_qt
def test_unrooted_gene_tree_is_midpoint_rooted_for_gd_marks(tmp_path, monkeypatch):
    unrooted = "((Aa_1:1,Bb_1:1)90:1,(Aa_2:1,Bb_2:1)90:1,Ee_1:6);"
    _inputs(tmp_path, trees={"U": unrooted}, heat={})
    assert _draw(tmp_path, monkeypatch, "--input_sps_tree", "sp.nwk", "--visual_gd", categories=()) == 0
    texts = svg_texts(tmp_path / "out" / "U.svg")
    # midpoint root lies on the long Ee_1 branch: ((Aa,Bb),(Aa,Bb)) is one GD at S(Aa,Bb)
    first_row = min(i["y"] for i in texts if i["text"] in (" Aa_1", " Aa_2"))
    assert len([i for i in texts if i["text"] == "★" and i["fill"] == "#ff0000" and i["y"] > first_row - 50]) == 1


@needs_qt
def test_species_tree_family_map_titles_and_legend(tmp_path, monkeypatch):
    _inputs(tmp_path)
    assert _draw(tmp_path, monkeypatch, "--input_sps_tree", "sp.nwk") == 0
    texts = svg_texts(tmp_path / "out" / "genefamily_map2_sptree.svg")
    figure_text(tmp_path / "out" / "genefamily_map2_sptree")
    pairs = {(i["text"], i["fill"]) for i in texts}
    # legend: families sorted by name, codes A, B in the family colour
    assert ("A F1", stable_color_for_label("F1")) in pairs and ("B F2", stable_color_for_label("F2")) in pairs
    # leaves: species name, then one column per category file (species-level labels)
    for species in ("Aa", "Bb", "Cc", "Dd", "Ee"):
        assert (species, "#000000") in pairs
    assert ("   ▐  F1", stable_color_for_label("F1")) in pairs and ("   ▐  F2", stable_color_for_label("F2")) in pairs


# Fixed 2026-12-12 (was a strict xfail): the species-tree family map marked the MRCA of every pair of
# same-family genes, so speciation nodes (and families without any duplication) were drawn as family
# duplications. Families are now marked only at GD nodes (GD_Detector rule) where they have genes on
# both sides.
@needs_qt
def test_species_tree_family_map_marks_only_duplications(tmp_path, monkeypatch):
    # Family F1 has two orthologs and no duplication: no node may carry its code.
    (tmp_path / "single").mkdir()
    single = _inputs(tmp_path / "single", trees={"S": "((Aa_1:1,Bb_1:1)90:1,Cc_1:2);"}, heat={})
    assert _draw(single, monkeypatch, "--input_sps_tree", "sp.nwk", categories=("fam.tsv",)) == 0
    codes = [i["text"] for i in svg_texts(single / "out" / "genefamily_map2_sptree.svg")]
    assert codes.count("A") == 0

    # T1: true duplications are F1 at S(Aa,Bb,Cc,Dd) (GD1) and S(Aa,Bb) (GD2), F2 at GD1 and S(Cc,Dd) (GD3)
    (tmp_path / "full").mkdir()
    full = _inputs(tmp_path / "full")
    assert _draw(full, monkeypatch, "--input_sps_tree", "sp.nwk", categories=("fam.tsv",)) == 0
    codes = [i["text"] for i in svg_texts(full / "out" / "genefamily_map2_sptree.svg")]
    assert codes.count("A") == 2 and codes.count("B") == 2


def _family_codes(folder):
    return [i["text"] for i in svg_texts(folder / "out" / "genefamily_map2_sptree.svg")]


@needs_qt
def test_family_on_one_side_of_a_gd_only_is_not_marked(tmp_path, monkeypatch):
    # GD at S(Aa,Bb): copy 1 (Aa_1,Bb_1) holds family F1 only, copy 2 (Aa_2,Bb_2) and Cc_1 family F2 only.
    # Neither family was duplicated, so neither may be marked (the old rule marked F1 at the speciation
    # node S(Aa,Bb) and F2 at the root).
    _inputs(tmp_path, trees={"G": "(((Aa_1:1,Bb_1:1)90:1,(Aa_2:1,Bb_2:1)90:1)95:1,Cc_1:2);"}, heat={})
    (tmp_path / "fam.tsv").write_text("gene_id\tFamily\nAa_1\tF1\nBb_1\tF1\nAa_2\tF2\nBb_2\tF2\nCc_1\tF2\n")
    assert _draw(tmp_path, monkeypatch, "--input_sps_tree", "sp.nwk", categories=("fam.tsv",)) == 0
    codes = _family_codes(tmp_path)
    assert codes.count("A") == 0 and codes.count("B") == 0
    assert "A F1" in codes and "B F2" in codes   # the legend still lists both families


@needs_qt
def test_family_map_uses_the_gd_support_threshold(tmp_path, monkeypatch):
    # T1: GD1 has support 99, GD2 and GD3 95. With --gd_support 96 only GD1 is a GD: F1 and F2 once each.
    _inputs(tmp_path)
    assert _draw(tmp_path, monkeypatch, "--input_sps_tree", "sp.nwk", "--gd_support", "96",
                 categories=("fam.tsv",)) == 0
    codes = _family_codes(tmp_path)
    assert codes.count("A") == 1 and codes.count("B") == 1


def test_dup_family_dic_needs_genes_of_the_family_on_both_sides():
    from phylotracer.Tree_Visualizer import get_dup_family_dic
    t = Tree("((a1,b1)n1,(a2,c1)n2)n0;", format=1)
    gene2fam = {"a1": "F1", "a2": "F1", "b1": "F2", "c1": "F3"}
    names = {g: g for g in "a1 a2 b1 c1".split()}
    assert get_dup_family_dic(t, gene2fam, names, dup_nodes=[t]) == {"F1": {"n0"}}
    assert get_dup_family_dic(t, gene2fam, names, dup_nodes=[t & "n1"]) == {}


# Fixed 2026-12-12 (was a strict xfail): heat-map rows were matched with re.search(row_id, gene), so gene
# Aa_10, absent from the matrix, was drawn with the values of row Aa_1.
@needs_qt
def test_gene_missing_from_the_heat_map_is_drawn_empty(tmp_path, monkeypatch):
    _inputs(tmp_path, trees={"P": "((Aa_1:1,Aa_10:1)90:1,Bb_1:2);"}, heat={"Aa_1": ("95", "95")})
    assert _draw(tmp_path, monkeypatch, "--heatmap_matrix", "hm.txt", categories=()) == 0
    items = svg_items(tmp_path / "out" / "P.svg")
    rows = rows_by_label(items, {" Aa_1", " Aa_10", " Bb_1"})
    cells = {g: [i["fill"] for i in rows[f" {g}"] if i["kind"] == "rect"] for g in ("Aa_1", "Aa_10", "Bb_1")}
    assert cells["Aa_1"] == ["#d55623", "#d55623"]
    assert cells["Bb_1"] == ["#f5f5f5", "#f5f5f5"]
    assert cells["Aa_10"] == ["#f5f5f5", "#f5f5f5"]


@needs_qt
def test_heat_map_row_ids_are_not_regular_expressions(tmp_path, monkeypatch):
    # row 'A._1' is not a gene of the tree; as a regex it matched Aa_1
    _inputs(tmp_path, trees={"P": "((Aa_1:1,Bb_1:1)90:1,Cc_1:2);"}, heat={"A._1": ("95", "95"), "Cc_1": ("5", "5")})
    assert _draw(tmp_path, monkeypatch, "--heatmap_matrix", "hm.txt", categories=()) == 0
    rows = rows_by_label(svg_items(tmp_path / "out" / "P.svg"), {" Aa_1", " Bb_1", " Cc_1"})
    cells = {g: [i["fill"] for i in rows[f" {g}"] if i["kind"] == "rect"] for g in ("Aa_1", "Bb_1", "Cc_1")}
    assert cells == {"Aa_1": ["#f5f5f5", "#f5f5f5"], "Bb_1": ["#f5f5f5", "#f5f5f5"], "Cc_1": ["#006599", "#006599"]}


@needs_qt
def test_tip_family_column_uses_exact_gene_ids(tmp_path, monkeypatch):
    # Aa_10 is not in the category file: it gets the empty white mark, not the family of Aa_1
    _inputs(tmp_path, trees={"P": "((Aa_1:1,Aa_10:1)90:1,Bb_1:2);"}, heat={})
    (tmp_path / "fam.tsv").write_text("gene_id\tFamily\nAa_1\tF1\nBb_1\tF2\n")
    assert _draw(tmp_path, monkeypatch, categories=("fam.tsv",)) == 0
    rows = rows_by_label(svg_items(tmp_path / "out" / "P.svg"), {" Aa_1", " Aa_10", " Bb_1"})
    marks = {g: {(i["text"], i["fill"]) for i in rows[f" {g}"] if i["kind"] == "text" and "F" in i["text"]}
             for g in ("Aa_1", "Aa_10", "Bb_1")}
    assert marks["Aa_1"] == {("  ▐  F1", stable_color_for_label("F1"))}
    assert marks["Bb_1"] == {("  ▐  F2", stable_color_for_label("F2"))}
    assert marks["Aa_10"] == set()


def test_family_match_is_exact_not_a_prefix_or_regex():
    assert get_matched_value("Aa_10", {"Aa_1": "F1"}) == (None, None)
    assert get_matched_value("Aa_1", {"A._1": "F1"}) == (None, None)
    assert get_matched_value("Aa_1", {"Aa_1": "F1", "Aa_10": "F2"}) == ("Aa_1", "F1")


@needs_qt
def test_heat_map_csv_is_read_like_tsv(tmp_path, monkeypatch):
    _inputs(tmp_path)
    (tmp_path / "hm.csv").write_text("gene,s1,s2\n" + "".join(f"{g},{a},{b}\n" for g, (a, b) in HEAT.items()))
    assert _draw(tmp_path, monkeypatch, "--heatmap_matrix", "hm.csv", categories=()) == 0
    rows = rows_by_label(svg_items(tmp_path / "out" / "T1.svg"), {" Bb_1"})
    assert [i["fill"] for i in sorted((i for i in rows[" Bb_1"] if i["kind"] == "rect"), key=lambda i: i["x"])] == [
        "#d55623", "#cc3300"]


@pytest.mark.parametrize("extra, message", [
    (("--heatmap_matrix", "hm.json"), "unsupported file type"),
    (("--visual_gd",), "--input_sps_tree is required when --visual_gd is enabled"),
])
def test_unusable_options_stop_with_an_input_error(tmp_path, monkeypatch, caplog, extra, message):
    _inputs(tmp_path)
    (tmp_path / "hm.json").write_text("{}")
    assert run(monkeypatch, tmp_path, "Tree_Visualizer", "--input_GF_list", "gf.txt", "--input_imap", "imap",
               "--output_dir", "out", *extra) == 2
    assert message in caplog.text
    assert not (tmp_path / "out" / "T1.png").exists()
    assert not (tmp_path / "out" / "T1.svg").exists()
    assert not (tmp_path / "out" / "T1.pdf").exists()


@needs_qt
def test_example_trees_are_drawn(tmp_path, monkeypatch):
    folder = "09_Tree_Visualizer"
    trees = [line.split("\t") for line in open(example(folder, "GF_ID2path.visual20.imap")).read().splitlines()][:3]
    (tmp_path / "gf.txt").write_text("".join(f"{i}\t{example(folder, p)}\n" for i, p in trees))
    code = run(monkeypatch, tmp_path, "Tree_Visualizer", "--input_GF_list", "gf.txt",
               "--input_imap", example(folder, "gene2sps.imap"),
               "--gene_categories", example(folder, "Family.imap"), example(folder, "Order.imap"),
               "--input_sps_tree", example(folder, "sptree.nwk"),
               "--heatmap_matrix", example(folder, "heatmap_matrix.txt"),
               "--visual_gd", "--output_dir", "out")
    assert code == 0
    for tree_id, path in trees:
        text = figure_text(tmp_path / "out" / tree_id)
        assert tree_id in text
        some_gene = Tree(example(folder, path), format=1).get_leaf_names()[0]
        assert some_gene in text
    figure_text(tmp_path / "out" / "genefamily_map2_sptree")


# ---------------------------------------------------------------- helpers by hand

@pytest.mark.parametrize("index, expected", [
    (0, "@A"), (25, "@Z"), (26, "@a"), (51, "@z"), (52, "@AA"), (53, "@AB"), (103, "@Az"), (104, "@BA"),
])
def test_legend_codes(index, expected):
    assert generate_string(index) == expected


def test_family_codes_follow_sorted_family_names():
    codes = get_new_sorted_dict({"g1": "Rosaceae", "g2": "Apiaceae", "g3": "Rosaceae"})
    assert list(codes) == ["Apiaceae", "Rosaceae"]
    assert codes["Apiaceae"] == f"{stable_color_for_label('Apiaceae')}@A"
    assert codes["Rosaceae"] == f"{stable_color_for_label('Rosaceae')}@B"


def test_pairs_and_species_level_maps():
    assert find_combinations(["a", "b", "c"]) == [("a", "b"), ("a", "c"), ("b", "c")]
    assert find_combinations(["a"]) == []
    gene2sps = {"g1": "A", "g2": "B", "g3": "C"}
    assert create_species_mappings([gene2sps, {"g1": "F1", "g2": "F2"}, {"g3": "X"}]) == [
        {"A": "F1", "B": "F2"}, {"C": "X"}]


def test_exact_family_match_and_cache():
    cache = {}
    assert get_matched_value("g1", {"g1": "F1"}, cache) == ("g1", "F1")
    assert cache == {"g1": ("g1", "F1")}
    assert get_matched_value("zz", {"g1": "F1"}, cache) == (None, None)
    assert cache["zz"] == (None, None)
