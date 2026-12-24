"""The shared lookups return exactly what the ete3 calls and the general code they replace return."""
import random

import pytest
from ete3 import PhyloTree

from phylotracer import _NodeIndex, SpeciesTreeLookup, gene_id_transfer, map_species_set_to_node
from phylotracer import HaploFinder, input_checks


def random_tree(rng, n, species=None, polytomy=False):
    names = [f"{rng.choice(species)}_{i}" for i in range(n)] if species else [f"s{i}" for i in range(n)]
    nodes = names[:]
    while len(nodes) > 1:
        k = min(len(nodes), rng.choice([2, 2, 3]) if polytomy else 2)
        picked = [nodes.pop(rng.randrange(len(nodes))) for _ in range(k)]
        nodes.append("(" + ",".join(f"{p}:{rng.random():.10g}" for p in picked) + ")")
    return PhyloTree(nodes[0] + ";")


def ete3_ancestor(tree, names):
    try:
        return tree.get_common_ancestor(list(names)) if len(names) > 1 else tree & names[0]
    except Exception:
        return None


@pytest.mark.parametrize("seed", range(40))
def test_ancestor_and_find_equal_ete3(seed):
    rng = random.Random(seed)
    tree = random_tree(rng, rng.randint(2, 40), polytomy=seed % 2 == 1)
    if seed % 4 == 0:                                     # a repeated name
        rng.choice(tree.get_leaves()).name = tree.get_leaves()[0].name
    for i, node in enumerate(n for n in tree.traverse() if not n.is_leaf()):
        node.name = f"S{i}" if seed % 3 else ""
    index, lookup = _NodeIndex(tree), SpeciesTreeLookup(tree)
    pool = [n.name for n in tree.traverse()] + ["absent"]
    for _ in range(60):
        names = list(dict.fromkeys(rng.choices(pool, k=rng.randint(1, 8))))
        expected = ete3_ancestor(tree, names)
        assert index.ancestor_of_names(names) is expected
        assert lookup.mapped_node(names) is expected
        assert lookup.overlap_node(names) is map_species_set_to_node(tree, names)
        assert index.find(names[0]) is ete3_ancestor(tree, names[:1])


def test_family_index_is_local():
    tree = PhyloTree("((A,B),C);")
    shared = SpeciesTreeLookup(tree)
    first = shared.for_family()
    first.mapped_node(["A", "B"])
    first.overlap_node(["A", "C"])
    second = shared.for_family()
    assert first.index is second.index
    assert not second._lca and not second._overlap_map and not shared._lca
    (tree & "B").name = "D"
    rebuilt = SpeciesTreeLookup(tree)
    assert rebuilt.mapped_node(["A", "B"]) is None
    assert rebuilt.mapped_node(["A", "D"]) is tree.get_common_ancestor("A", "D")


def test_repeated_targets_and_ambiguous_names():
    tree = PhyloTree("((A,B),(C,C));")
    query = HaploFinder._ancestor_finder(tree)
    for names in (["A"], ["A", "A"], ["A", "B", "A"], ["A", "C"], ["A", "missing"]):
        try:
            expected = tree.get_common_ancestor(names)
        except Exception as exc:
            with pytest.raises(type(exc)) as err:
                query(iter(names))
            assert str(exc) == str(err.value)
        else:
            assert query(iter(names)) is expected


def test_imap_rereads_and_preserves_errors(tmp_path, caplog):
    import os
    path = tmp_path / "map"
    path.write_bytes(b"g1\tA\ng2\tC\n")
    info = path.stat()
    mapping = input_checks.read_gene_to_species(str(path))
    mapping["g1"] = "B"
    assert set(gene_id_transfer(str(path))[3]) == {"A", "C"}
    input_checks.read_gene_to_species(str(path))
    path.write_bytes(b"g1\tB\ng2\tC\n")
    os.utime(path, ns=(info.st_atime_ns, info.st_mtime_ns))
    assert set(gene_id_transfer(str(path))[3]) == {"B", "C"}
    path.write_text("\ufeffg\tA \r\n g \tA\ng2 C\n")
    assert input_checks.read_gene_to_species(str(path)) == {"g": "A", "g2": "C"}
    assert "repeats 1 gene line" in caplog.text
    path.write_text("g\tA\ng\tB\nfoo\t\n")
    with pytest.raises(input_checks.InputError, match="line 3.*second column is empty"):
        input_checks.read_gene_to_species(str(path))
    path.write_text("g\tA\ng\tB\n")
    with pytest.raises(input_checks.InputError, match="line 1 and to 'B' on line 2"):
        input_checks.read_gene_to_species(str(path))
