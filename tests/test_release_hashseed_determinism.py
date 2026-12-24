"""Text outputs must not depend on PYTHONHASHSEED (audit report, section 3.3).

Before: ``get_gene_pairs`` iterated a set of species, so the rows of
``gd_result_*.txt`` came in a seed-dependent order, and the species rows of
``gd_loss_node_summary.tsv`` shared one sort key and kept set order.
Each command is run under several hash seeds and every text output is compared
byte for byte.
"""

import os

import pytest

from phylotracer import get_gene_pairs
from ete3 import Tree

from _release_helpers import cli, write_inputs

SPECIES_TREE_9 = "((((A,B),(C,D)),((E,F),(G,H))),O);"
COPY_1 = ("(((A_1:1,B_1:1)100:1,(C_1:1,D_1:1)100:1)100:1,"
          "((E_1:1,F_1:1)100:1,(G_1:1,H_1:1)100:1)100:1)100:1")
# copy 2 has lost B, D, E and G: four terminal losses, four tied rows in the node summary
COPY_2 = "((A_2:1,C_2:1)100:1,(F_2:1,H_2:1)100:1)100:1"
FAMILIES = {
    "GF1": f"(({COPY_1},{COPY_2})100:1,O_1:3);",
    "GF2": f"(({COPY_2},{COPY_1})100:1,O_1:3);",
    "GF3": f"({COPY_1},O_1:3);",
}
TEXT = (".txt", ".tsv", ".csv", ".nwk")


def _text_outputs(directory):
    found = {}
    for base, _, files in os.walk(directory):
        for name in files:
            if name.endswith(TEXT) and name != "skipped_trees.tsv":
                path = os.path.join(base, name)
                with open(path, "rb") as handle:
                    found[os.path.relpath(path, directory)] = handle.read()
    return found


COMMANDS = {
    "gd_relaxed": ["GD_Detector", "--input_sps_tree", "sp.nwk"],
    "gd_strict": ["GD_Detector", "--input_sps_tree", "sp.nwk", "--gdtype_mode", "strict"],
    "loss_parsimony": ["GD_Loss_Tracker", "--input_sps_tree", "sp.nwk"],
    "loss_exclude_missing": ["GD_Loss_Tracker", "--input_sps_tree", "sp.nwk", "--no-include_unobserved_species"],
    "rooter": ["Phylo_Rooter", "--input_sps_tree", "sp.nwk"],
    "ortho": ["Ortho_Retriever", "--input_gene_length", "len"],
}


@pytest.mark.parametrize("tag", sorted(COMMANDS))
def test_text_outputs_are_identical_under_different_hash_seeds(tmp_path, tag):
    write_inputs(tmp_path, FAMILIES, species_tree=SPECIES_TREE_9)
    outputs = {}
    for seed in (1, 2, 3):
        out = tmp_path / f"{tag}_seed{seed}"
        p = cli(tmp_path, *COMMANDS[tag], "--input_GF_list", "gf.txt", "--input_imap", "imap",
                "--output_dir", out, hashseed=seed)
        assert p.returncode == 0, p.stderr[-1500:]
        outputs[seed] = _text_outputs(out)
        assert outputs[seed], f"no text output for {tag}"
    assert outputs[1].keys() == outputs[2].keys() == outputs[3].keys()
    different = sorted(
        name for name in outputs[1]
        if not (outputs[1][name] == outputs[2][name] == outputs[3][name])
    )
    assert different == [], f"{tag}: outputs depend on PYTHONHASHSEED: {different}"


def test_gene_pairs_come_in_species_order():
    node = Tree("((H_1,C_1,A_1,E_1,B_1),(A_2,E_2,C_2));")
    node.children[0].resolve_polytomy()
    node.children[1].resolve_polytomy()
    species = [sp for sp, _, _ in get_gene_pairs(node)]
    assert species == sorted(species) == ["A", "B", "C", "E", "H"]


def test_node_summary_rows_are_species_by_name_then_internal_nodes_descending(tmp_path):
    write_inputs(tmp_path, FAMILIES, species_tree=SPECIES_TREE_9)
    p = cli(tmp_path, "GD_Loss_Tracker", "--input_GF_list", "gf.txt", "--input_imap", "imap",
            "--input_sps_tree", "sp.nwk", "--output_dir", "out", hashseed=5)
    assert p.returncode == 0, p.stderr[-1500:]
    nodes = [l.split("\t")[0] for l in (tmp_path / "out" / "gd_loss_node_summary.tsv").read_text().splitlines()[1:]]
    species = [n for n in nodes if not (n.startswith("S") and n[1:].isdigit())]
    internal = [int(n[1:]) for n in nodes if n.startswith("S") and n[1:].isdigit()]
    assert len(species) >= 4 and species == sorted(species)
    assert nodes[:len(species)] == species and internal == sorted(internal, reverse=True)
