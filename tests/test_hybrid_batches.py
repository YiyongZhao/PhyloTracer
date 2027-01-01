"""Event batches keep their members under biologically equivalent input orders."""
import csv
from collections import Counter

from ete3 import Tree

from phylotracer.Hybrid_Tracer import event_batches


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
    from test_hybrid_workflow import fixture_files, run
    baseline=None
    for variant in ('base','gf_order','child_order','sptree_child_order'):
        work=tmp_path/variant
        work.mkdir()
        fixture_files(work,11)
        if variant=='gf_order':
            p=work/'trees'
            p.write_text(''.join(reversed(p.read_text().splitlines(True))))
        if variant=='child_order':
            for p in work.glob('*.nwk'):
                t=Tree(p.read_text())
                for node in t.traverse():node.children.reverse()
                p.write_text(t.write(format=9))
        if variant=='sptree_child_order':(work/'sp').write_text('(O,(C,(B,A)));')
        assert run(work,'out','--split_groups','5')==0
        out=work/'out/diagnostics'
        members=[r for r in _rows(out/'stage2_family_assignments.tsv') if r['arm']=='eligible_2copy']
        assert sorted(Counter(r['batch'] for r in members).values())==[2,2,2,2,3]
        observed=members,_rows(out/'hyde_stage2_results.tsv'),_rows(out/'stage2_batch_summary.tsv')
        if baseline is None:baseline=observed
        assert observed==baseline
