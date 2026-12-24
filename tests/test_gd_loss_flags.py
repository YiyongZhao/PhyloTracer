"""Flags describe observed conflicts. They must not remove losses or affect plots."""
import csv

from ete3 import Tree
from test_audit_gd_loss_cases import _run

from phylotracer.gd_loss_flags import annotate_loss_flags
from phylotracer.GD_Loss_Visualizer import load_loss_events_counts


def _read(folder, name):
    with (folder / name).open() as f:
        return list(csv.DictReader(f, delimiter="," if name.endswith(".csv") else "\t"))


def test_opt_in_invariant_paths_events_and_counts(tmp_path):
    _run(tmp_path, "plain")
    _run(tmp_path, "checked", "--ils_check")
    _run(tmp_path, "workers", "--ils_check", "--threads", "3")
    a, b = tmp_path / "plain", tmp_path / "checked"
    for name in ("gd_loss.csv", "gd_loss_events.tsv"):
        assert (b / name).read_bytes() == (tmp_path / "workers" / name).read_bytes()
        old = _read(a, name)
        new = _read(b, name)
        assert "Loss check" not in old[0]
        assert {r["Loss check"] for r in new} >= {"conflict"}
        assert [{k: v for k, v in r.items() if k not in ("Loss check", "Check note")} for r in new] == old
    assert list(_read(b, "gd_loss.csv")[0])[-1] == "GD loss path"
    assert (a / "gd_loss_node_summary.tsv").read_bytes() == (b / "gd_loss_node_summary.tsv").read_bytes()
    assert load_loss_events_counts(a / "gd_loss_events.tsv", None) == load_loss_events_counts(
        b / "gd_loss_events.tsv", None)
    events = {(r["Tree ID"], r["Loss type"]): r["Loss check"] for r in _read(b, "gd_loss_events.tsv")}
    assert events == {("F1", "2_0"): "conflict", ("F2", "2_1"): "mixed", ("F2", "1_0"): "conflict"}


def test_target_filter_does_not_reclassify_shared_event(tmp_path):
    _run(tmp_path, "only", "--target_species", "X", "--ils_check")
    event, = [r for r in _read(tmp_path / "only", "gd_loss_events.tsv") if r["Tree ID"] == "F2"]
    assert event["Loss check"] == "mixed" and event["Affected species"] == "X"


FIRST = ("S5", "2_1", "A")
LAST = ("Y", "1_0", "B")


def row(name, keys=(FIRST,), absent=False):
    return dict(species_voucher=name, loss_type="2_0" if absent else "2_1",
                loss_confidence="unobserved_in_family_included" if absent else "observable",
                effective_copy_keys=keys)


def test_unknown_alone_preserves_both_transitions_and_double():
    gd = Tree("((C_1,D_1),(C_2,D_2));")
    pair = [row("X", absent=True), row("Y", (FIRST, LAST), True)]
    annotate_loss_flags(pair, gd, [gd])
    assert all(v[0] == "unobserved" for r in pair for v in r["event_checks"].values())
    dual = row("Y", (("Y", "2_0", "AB"),), True)
    annotate_loss_flags([dual], gd, [gd])
    assert dual["loss_check"] == "unobserved"


def test_upstream_conflict_marks_dependent_loss_only():
    gd = Tree("(((X_1,C_1),(X_2,D_1)),(C_2,D_2));")
    x, y = row("X"), row("Y", (FIRST, LAST), True)
    annotate_loss_flags([x,y], gd, [gd])
    assert x["loss_note"] == "multiple_effective_copies"
    assert y["event_checks"][FIRST][0] == "conflict"
    assert y["event_checks"][LAST][0] == "upstream_conflict"
    assert y["loss_check"] == "unobserved"


def test_monophyletic_tandem_and_nondefault_support_gate():
    gd = Tree("((((X_1,X_2),C_1),D_1),(C_2,D_2));")
    x, y = row("X"), row("Y", (LAST,), True)
    annotate_loss_flags([x,y], gd, [gd])
    assert x["loss_check"] == "no_conflict"
    assert "prior_not_assigned" in y["event_checks"][LAST][1]


def test_nested_duplicate_has_separate_reason():
    outer = Tree("(((X_1,C_1),(C_2,D_1)),(X_2,D_2));")
    inner = outer.children[0]
    outer.map = inner.map = "S2"
    x = row("X")
    annotate_loss_flags([x], inner, [inner,outer])
    assert x["loss_note"] == "nested_same_level"
    assert x["event_checks"][FIRST][0] == "conflict"
