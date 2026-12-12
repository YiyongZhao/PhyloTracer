"""1.1.0 defaults: Phylo_Rooter roots on the outgroup branch; GD_Loss_Tracker classifies species absent from the family
and marks them (Species in family = no)."""

import csv

from _release_helpers import cli, write_inputs

# D has no gene in the family; the GD at the (A,B,C,D) node therefore covers D only by the species tree
TREE_D_ABSENT = (
    "((((A_1:1,B_1:1)90:1,C_1:1)90:1,"
    "((A_2:1,B_2:1)90:1,C_2:1)90:1)95:1,E_1:3);"
)


def test_cli_defaults():
    from phylotracer.Phylo_Tracer import _parser

    a = _parser.parse_args(["Phylo_Rooter", "--input_GF_list", "g", "--input_imap", "i", "--input_sps_tree", "s"])
    assert a.root_mode == "outgroup_first"
    a = _parser.parse_args(["GD_Loss_Tracker", "--input_GF_list", "g", "--input_imap", "i", "--input_sps_tree", "s"])
    assert a.include_unobserved_species is True
    a = _parser.parse_args(["GD_Loss_Tracker", "--input_GF_list", "g", "--input_imap", "i", "--input_sps_tree", "s",
                            "--no-include_unobserved_species"])
    assert a.include_unobserved_species is False


def test_rooter_default_writes_root_basis(tmp_path):
    write_inputs(tmp_path, {"F1": "((A_1:1,B_1:1)90:1,(C_1:1,D_1:1)90:1,E_1:3);"})
    p = cli(tmp_path, "Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "o")
    assert p.returncode == 0, p.stderr[-1500:]
    rows = list(csv.DictReader(open(tmp_path / "o" / "root_basis.tsv"), delimiter="\t"))
    assert [(r["tree_id"], r["root_basis"]) for r in rows] == [("F1", "outgroup")]


def _loss_rows(tmp_path, out, *extra):
    p = cli(tmp_path, "GD_Loss_Tracker", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", out, *extra)
    assert p.returncode == 0, p.stderr[-1500:]
    with open(tmp_path / out / "gd_loss.csv") as fh:
        rows = list(csv.DictReader(fh))
    with open(tmp_path / out / "gd_loss_events.tsv") as fh:
        events = list(csv.DictReader(fh, delimiter="\t"))
    return rows, events


def test_absent_species_classified_and_marked_by_default(tmp_path):
    write_inputs(tmp_path, {"F1": TREE_D_ABSENT})
    rows, events = _loss_rows(tmp_path, "on")
    by_sp = {r["Species"]: r for r in rows}
    assert by_sp["D"]["Species in family"] == "no"
    assert by_sp["D"]["Species final loss type"] != "NA"
    assert by_sp["D"]["Lost copy"] == "AB"
    assert all(by_sp[s]["Species in family"] == "yes" for s in ("A", "B", "C"))
    absent = {s for e in events for s in e["Affected species absent from family"].split(",") if s and s != "NA"}
    assert absent == {"D"}


def test_absent_species_na_when_option_off(tmp_path):
    write_inputs(tmp_path, {"F1": TREE_D_ABSENT})
    rows, _ = _loss_rows(tmp_path, "off", "--no-include_unobserved_species")
    by_sp = {r["Species"]: r for r in rows}
    assert by_sp["D"]["Species final loss type"] == "NA"
    assert by_sp["D"]["Species in family"] == "no"
