"""Event batches keep their members under biologically equivalent input orders."""
import csv
from collections import Counter

from ete3 import Tree

from phylotracer.Hybrid_Tracer import event_batches
from _cli_comparison_helpers import build_case, run_cli
from test_cli_determinism import CASES


def test_batch_keys_are_independent_of_ids_and_child_order():
    original = {"x": "c", "y": "b", "z": "a", "w": "d"}
    a = [("f-a-7", Tree("((x,y),w);")), ("f-a-0", Tree("(z,w);")), ("f-b-9", Tree("(z,y);"))]
    b = [("f-b-0", Tree("(y,z);")), ("f-a-8", Tree("(w,z);")), ("f-a-3", Tree("(w,(y,x));"))]

    def leaves(events, groups):
        return [[sorted(node.get_leaf_names()) for _, node in batch]
                for batch in event_batches(events, groups, original)]

    assert event_batches(a, 1, original) == [a]
    assert leaves(a, 2) == leaves(b, 2) == [[["w", "z"], ["w", "x", "y"]], [["y", "z"]]]
    assert list(map(len, event_batches(a, 5, original))) == [1, 1, 1]


def _rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_grouped_results_are_invariant(tmp_path):
    baseline = None
    for variant in ("base", "gf_order", "child_order", "sptree_child_order"):
        work = tmp_path / variant
        args = build_case(str(work), CASES["Hybrid_Tracer"], variant)
        options = [] if variant == "base" else ["--split_groups", "5"]
        proc = run_cli(work, [*args, *options, "--mrca_node", "ard,ari",
                              "--outgroup_species", "MED", "--output_dir", "out"])
        assert proc.returncode == 0, proc.stderr[-1000:]
        out = work / "out"
        rows = _rows(out / "hyde_out.txt")
        passed = _rows(out / "hyde_filtered_out.txt")
        links = _rows(out / "hyde_batches.tsv")
        events = _rows(out / "hyde_event_assignments.tsv")
        assert [Counter(e["batch"] for e in events)[str(i)] for i in range(1, 6)] == [128, 128, 128, 128, 127]
        assert len(links) == len(rows) == 15
        assert [int(x["batch"]) for x in links] == [i for i in range(1, 6) for _ in range(3)]
        assert [int(x["result_row"]) for x in links] == list(range(1, 16))
        selected = [(int(x["filtered_row"]), r) for x, r in zip(links, rows) if x["filtered_row"]]
        assert selected == list(enumerate(passed, 1))
        from _cross_run_checks import read_ids
        ids = read_ids(out)
        assert len(ids) == len(events)
        membership = {}
        for e in events:
            record = ids[e["gd_event_id"]]
            assert record["batch"] == int(e["batch"])
            membership[record["event_key"]] = (record["batch"], e["tree_id"], e["outgroup"])
        observed = rows, passed, membership
        if baseline is None:
            baseline = observed
        assert observed == baseline, variant
