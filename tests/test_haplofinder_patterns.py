from ete3 import Tree
from phylotracer.haplofinder_panel import Genome, extract
from phylotracer.haplofinder_patterns import classify, runs


def layout(states, support="bootstrap", reverse=False):
    n = len(states)
    G = {
        sp: Genome(
            {
                p + str(i): ["1" + p.upper(), i * 100 + 1, i * 100 + 50, "+", i + 1]
                for p in seq
                for i in range(n)
            },
            [["1" + p.upper(), n] for p in seq],
        )
        for sp, seq in [("A", "A"), ("C", "C"), ("T", "ac")]
    }
    roles = {p: {("1" + p, "1" + q): "primary" if p == q else "homeologous" for q in "AC"} for p in "AC"}
    sp = {g: k for k in G for g in G[k].genes}
    F = {}
    raw = {"A": {}, "C": {}}
    for i, s in enumerate(states):
        a, c, x, y, o = [z + str(i) for z in "ACaco"]
        sp[o] = "O"
        nodes = {
            "N": f"(({a},{x})99,({c},{y})99)99",
            "X": f"(({a},{y})99,({c},{x})99)99",
            "A": f"(({a},({x},{y})99)99,{c})99",
            "P": f"(({a},{y})99,{c})99",
        }
        t = Tree(f"({nodes[s]},{o});", format=1)
        fam = F[str(i)] = extract(t, sp, "T", ["A", "C"], kind=support)
        for (g, h), color in fam.raw.items():
            raw[sp[g]][g + ":" + h] = color

    if reverse:
        F = dict(reversed(list(F.items())))
        raw = dict(reversed(list(raw.items())))
        roles = dict(reversed(list(roles.items())))
    return classify(F, G, "T", roles, raw, kind=support)


def events(s, **kw):
    return [r for r in layout("N" * 15 + s + "N" * 15, **kw) if "Event_ID" in r]


def test_crossed():
    z = events("X" * 6)
    assert len(z) == 12 and all(
        r["Pattern"] == "Crossed" and r["N_families"] == 6 and "Direction" not in r for r in z
    )
    assert len({r["Event_ID"] for r in z}) == 1
    assert events("X" * 6, reverse=True) == z


def test_directed():
    z = events("A" * 6)
    assert len(z) == 6 and all(r["Event_direction"] == "A_to_C" and r["Pattern"] == "Replacement" for r in z)
    assert events("A" * 6, reverse=True) == z


def test_single():
    assert not events("P")
    assert not events("A", support="unknown")
    assert events("A")[0]["Pattern"] == "Singleton"
    assert not events("N" * 6)


def test_inversion_gap_normal_and_family_cap():
    points = [(i, 20 - i, str(i)) for i in range(0, 12, 2)]
    assert len(list(runs(points, [], 5))) == 1
    assert not list(runs(points, [(5, 15)], 5))
    assert not list(runs([(x, y, "one") for x, y, _ in points], [], 5))
    assert not list(runs(points[:3] + [(x, y - 60, z) for x, y, z in points[3:]], [], 5))


def test_weak_links_never_vote(monkeypatch):
    from phylotracer.haplofinder_panel import Positions

    monkeypatch.setattr(Positions, "support", lambda *args: 0)
    z = layout("N" * 15 + "A" * 6 + "N" * 15)
    assert not any("_anchor" in r or r.get("Event_direction", ".") != "." for r in z)
    assert any(r.get("Reason") == "insufficient_anchors" for r in z)
    assert any("Chain_ID" in r for r in z)


def test_third_lineage_and_missing_reference():
    from phylotracer.haplofinder_panel import projections

    for topology, ok in [
        ("(((A,Y)99,(B,(X,C)99)99)99,Z)99", False),
        ("(((A,Y)99,(B,X)99)99,(C,Z)99)99", True),
        ("((A,Y)99,(B,X)99)99", True),
    ]:
        n = 50
        genomes = {
            sp: Genome(
                {
                    f"{g}{i}": ["1" + c, i * 10 + 1, i * 10 + 5, "+", i + 1]
                    for c, g in zip(ch, genes)
                    for i in range(n)
                },
                [["1" + c, n] for c in ch],
            )
            for sp, ch, genes in [("A", "A", "A"), ("B", "B", "B"), ("C", "C", "C"), ("H", "ABC", "XYZ")]
        }
        families = {}
        for i in range(n):
            tree = topology if 20 <= i < 27 else "(((A,X)99,(B,Y)99)99,(C,Z)99)99"
            sp = {}
            for g in "ABCXYZO":
                name = g + str(i)
                tree = tree.replace(g, name)
                sp[name] = "H" if g in "XYZ" else g
            families[str(i)] = extract(Tree(f"({tree},O{i});", format=1), sp, "H", "ABC", kind="bootstrap")
        roles, raw = projections(families, genomes, "H")
        rows = classify(families, genomes, "H", roles, raw, kind="bootstrap")
        assert sum(r.get("Pattern") == "Crossed" for r in rows) == (14 if ok else 0)


def test_nested_chain_independent_of_reference_name(monkeypatch):
    from phylotracer import haplofinder_patterns as mod

    for big, small in [("A", "C"), ("C", "A")]:
        monkeypatch.setattr(
            mod,
            "legacy_spans",
            lambda *args, big=big, small=small: [
                (big, "primary", {f"c{i}" for i in range(15, 26)}),
                (small, "homeologous", {f"c{i}" for i in range(18, 23)}),
            ],
        )
        z = events("A" * 11)
        assert len(z) == 11 and {r["N_families"] for r in z} == {11}
        assert len({r["Event_ID"] for r in z}) == 1


def test_axis_swap_with_local_reordering():
    from phylotracer.haplofinder_patterns import reciprocal_runs

    points = [(i, j, str(i), f"x{i}", f"y{i}") for i, j in enumerate([0, 1, 2, 4, 5, 3])]
    swapped = [(j, i, f, y, x) for i, j, f, x, y in points]
    hits = list(reciprocal_runs(points, [], 5))
    assert len(hits) == 1 and len(hits[0]) == 10
    assert hits == list(reciprocal_runs(swapped, [], 5))


def test_panel_cli_links_both_arms_without_assigning_a_donor(tmp_path):
    import csv
    from _release_helpers import cli

    n = 40
    panel = tmp_path / "references"
    panel.mkdir()
    (panel / "refs.tsv").write_text("A\tA.gff\tA.lens\nB\tB.gff\tB.lens\n")
    for sp, prefixes in (("A", "A"), ("B", "B"), ("H", "ab")):
        folder = tmp_path if sp == "H" else panel
        (folder / f"{sp}.gff").write_text("".join(
            f"1{p.upper()}\t{p}{i}\t{i*100+1}\t{i*100+50}\t+\t{i+1}\n"
            for p in prefixes for i in range(n)
        ))
        (folder / f"{sp}.lens").write_text("".join(f"1{p.upper()}\t{n}\n" for p in prefixes))
    (tmp_path / "map.tsv").write_text("".join(
        f"{p}{i}\t{sp}\n" for p, sp in zip("ABabO", "ABHHO") for i in range(n)
    ))
    (tmp_path / "sp.nwk").write_text("(((A,B),H),O);\n")
    (tmp_path / "gf").write_text("".join(f"F{i}\t{i}.nwk\n" for i in range(n)))
    for i in range(n):
        x, y = ("b", "a") if 15 <= i < 21 else ("a", "b")
        (tmp_path / f"{i}.nwk").write_text(f"(((A{i},{x}{i})99,(B{i},{y}{i})99)99,O{i});\n")
    result = cli(tmp_path, "HaploFinder", "--input_GF_list", "gf", "--input_imap", "map.tsv",
                 "--input_sps_tree", "sp.nwk", "--species_b", "H", "--species_b_gff", "H.gff",
                 "--species_b_lens", "H.lens", "--reference_panel", "references/refs.tsv",
                 "--evidence_support", "bootstrap", "--output_dir", "audit")
    assert result.returncode == 0, result.stderr
    output = tmp_path / "audit"
    with (output / "haplofinder_output.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == len({r["Gene"] for r in rows}) == 2 * n
    arms = [r for r in rows if r["Pattern"] == "Crossed"]
    assert len(arms) == 12 and len({r["Event_ID"] for r in arms}) == 1
    assert {r["Event_direction"] for r in arms} == {"A<->B"}
    assert all(r["Direction"] == "." and r["N_votes"] == "6" for r in arms)
    assert (output / "haplofinder_pairs_dotplot.png").read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
    assert b"<svg" in (output / "haplofinder_pairs_dotplot.svg").read_bytes()
    assert not (output / "haplofinder_pairs_dotplot.pdf").exists()
