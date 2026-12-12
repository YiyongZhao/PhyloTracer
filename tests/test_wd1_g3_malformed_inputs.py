"""G3 no silent error (watchdog round 1, 5_revision/57_watchdog_r1).

Each malformed input is given to several commands. Accepted outcomes:

* ``error``   exit code != 0 with a message and no Python traceback;
* ``warned``  exit code 0 and a WARNING on stderr or a row in skipped_trees.tsv;
* ``same``    exit code 0 and text outputs identical to those of the clean input (a harmless
              variation such as CRLF, a byte-order mark or trailing blanks was read correctly).

Anything else (exit 0, no warning, output different from the clean run) is a silent change
of the result, and a traceback is an uncontrolled crash. Combinations that fail today are
marked ``xfail(strict=True, reason="WD1-<id>")`` (FINDINGS.md).
"""

import os
import re
import shutil

import pytest

from _wd1_helpers import run_cli, text_outputs

SPECIES_TREE = "((((A,B),C),D),E);\n"
# GD at the (A,B,C,D) node; supports 0-100
GF1 = "(((((A_1:1,B_1:1)90:1,C_1:1)90:1,D_1:1)95:1,(((A_2:1,B_2:1)90:1,C_2:1)90:1,D_2:1)95:1)99:1,E_1:3);"
# no GD
GF2 = "((((A_3:1,B_3:1)80:1,C_3:1)85:1,D_3:1)90:1,E_3:2);"
# GD at (A,B) with C,D,E single
GF3 = "(((((A_4:1,B_4:1)88:1,(A_5:1,B_5:1)77:1)66:1,C_4:1)91:1,D_4:1)93:1,E_4:2);"
CLEAN = {"GF1": GF1, "GF2": GF2, "GF3": GF3}
TAXA = {"A": "L1", "B": "L1", "C": "L2", "D": "L2", "E": "L3"}


def write_clean(d):
    os.makedirs(d, exist_ok=True)
    genes = []
    for fam, nwk in CLEAN.items():
        with open(os.path.join(d, f"{fam}.nwk"), "w") as h:
            h.write(nwk + "\n")
        genes += re.findall(r"[A-E]_\d+", nwk)
    genes = sorted(set(genes))
    with open(os.path.join(d, "gf.txt"), "w") as h:
        h.writelines(f"{fam}\t{fam}.nwk\n" for fam in CLEAN)
    with open(os.path.join(d, "imap"), "w") as h:
        h.writelines(f"{g}\t{g.split('_')[0]}\n" for g in genes)
    with open(os.path.join(d, "taxa"), "w") as h:
        h.writelines(f"{g}\t{TAXA[g.split('_')[0]]}\n" for g in genes)
    with open(os.path.join(d, "len"), "w") as h:
        h.writelines(f"{g}\t{100 + i}\n" for i, g in enumerate(genes))
    with open(os.path.join(d, "sp.nwk"), "w") as h:
        h.write(SPECIES_TREE)


COMMANDS = {
    "GD_Detector": ["GD_Detector", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk"],
    "GD_Loss_Tracker": ["GD_Loss_Tracker", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                        "--input_sps_tree", "sp.nwk"],
    "Phylo_Rooter": ["Phylo_Rooter", "--input_GF_list", "gf.txt", "--input_imap", "imap", "--input_sps_tree", "sp.nwk"],
    "Tree_Comparator": ["Tree_Comparator", "--mode", "2", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                        "--input_sps_tree", "sp.nwk"],
    "OrthoFilter_LB": ["OrthoFilter_LB", "--input_GF_list", "gf.txt", "--input_imap", "imap"],
    "OrthoFilter_Mono": ["OrthoFilter_Mono", "--input_GF_list", "gf.txt", "--input_taxa", "taxa", "--input_imap", "imap",
                         "--input_sps_tree", "sp.nwk"],
    "Ortho_Retriever": ["Ortho_Retriever", "--input_GF_list", "gf.txt", "--input_imap", "imap",
                        "--input_gene_length", "len"],
    "PhyloTree_CollapseExpand": ["PhyloTree_CollapseExpand", "--input_GF_list", "gf.txt", "--support_value", "85"],
}


# --- perturbations: functions of the work directory ---------------------------------

def _rw(d, name, fn, mode="t"):
    p = os.path.join(d, name)
    if mode == "b":
        data = open(p, "rb").read()
        open(p, "wb").write(fn(data))
    else:
        data = open(p, encoding="utf-8").read()
        open(p, "w", encoding="utf-8", newline="").write(fn(data))


def _tree(d, fam, nwk):
    open(os.path.join(d, f"{fam}.nwk"), "w").write(nwk + "\n")


CASES = {
    # file-level
    "empty_gf_list": lambda d: _rw(d, "gf.txt", lambda s: ""),
    "empty_imap": lambda d: _rw(d, "imap", lambda s: ""),
    "empty_tree_file": lambda d: _rw(d, "GF2.nwk", lambda s: ""),
    "not_newick": lambda d: _rw(d, "GF2.nwk", lambda s: "this is not a tree\n"),
    "imap_missing_column": lambda d: _rw(d, "imap", lambda s: s.replace("C_3\tC\n", "C_3\n")),
    "gf_missing_column": lambda d: _rw(d, "gf.txt", lambda s: s.replace("GF2\tGF2.nwk\n", "GF2.nwk\n")),
    "imap_crlf": lambda d: _rw(d, "imap", lambda s: s.replace("\n", "\r\n")),
    "gf_crlf": lambda d: _rw(d, "gf.txt", lambda s: s.replace("\n", "\r\n")),
    "tree_crlf": lambda d: _rw(d, "GF1.nwk", lambda s: s.replace("\n", "\r\n")),
    "imap_bom": lambda d: _rw(d, "imap", lambda b: b"\xef\xbb\xbf" + b, "b"),
    "gf_bom": lambda d: _rw(d, "gf.txt", lambda b: b"\xef\xbb\xbf" + b, "b"),
    "tree_bom": lambda d: _rw(d, "GF1.nwk", lambda b: b"\xef\xbb\xbf" + b, "b"),
    "sptree_bom": lambda d: _rw(d, "sp.nwk", lambda b: b"\xef\xbb\xbf" + b, "b"),
    "imap_trailing_ws": lambda d: _rw(d, "imap", lambda s: s.replace("\n", "  \n")),
    "gf_trailing_ws": lambda d: _rw(d, "gf.txt", lambda s: s.replace("\n", " \t\n")),
    "tree_spaces": lambda d: _rw(d, "GF1.nwk", lambda s: s.replace(",", ", ").replace(";", " ;  \n\n")),
    # content-level
    "unknown_species": lambda d: _rw(d, "imap", lambda s: s.replace("E_3\tE", "E_3\tZ")),
    "species_case_differs": lambda d: _rw(d, "imap", lambda s: s.replace("E_3\tE", "E_3\te")),
    "gene_not_in_imap": lambda d: _rw(d, "imap", lambda s: s.replace("C_3\tC\n", "")),
    "imap_conflict": lambda d: _rw(d, "imap", lambda s: s + "C_3\tD\n"),
    "duplicate_gene_in_tree": lambda d: _tree(d, "GF2", GF2.replace("B_3", "A_3")),
    "duplicate_family_id": lambda d: _rw(d, "gf.txt", lambda s: s + "GF1\tGF2.nwk\n"),
    "unrooted_gene_tree": lambda d: _tree(d, "GF2", "(((A_3:1,B_3:1)80:1,C_3:1)85:1,D_3:1,E_3:2);"),
    "polytomy_gene_tree": lambda d: _tree(d, "GF1", "((((A_1:1,B_1:1,A_2:1,B_2:1)90:1,(C_1:1,C_2:1)90:1)95:1,"
                                                    "(D_1:1,D_2:1)95:1)99:1,E_1:3);"),
    "unary_node": lambda d: _tree(d, "GF2", "(((((A_3:1,B_3:1)80:1)70:0.5,C_3:1)85:1,D_3:1)90:1,E_3:2);"),
    "support_0_1": lambda d: [_tree(d, f, n.replace(")99:", ")0.99:").replace(")95:", ")0.95:")
                                    .replace(")93:", ")0.93:").replace(")91:", ")0.91:").replace(")90:", ")0.90:")
                                    .replace(")88:", ")0.88:").replace(")85:", ")0.85:").replace(")80:", ")0.80:")
                                    .replace(")77:", ")0.77:").replace(")66:", ")0.66:")) for f, n in CLEAN.items()],
    "support_mixed_scale": lambda d: _tree(d, "GF1", GF1.replace(")90:1,C_1", ")0.9:1,C_1")),
    "support_missing_some": lambda d: _tree(d, "GF1", GF1.replace(")90:1,C_1", "):1,C_1")),
    "support_above_100": lambda d: _tree(d, "GF1", GF1.replace(")99:", ")990:")),
    "negative_branch_length": lambda d: _tree(d, "GF2", GF2.replace("E_3:2", "E_3:-2")),
    "nan_branch_length": lambda d: _tree(d, "GF2", GF2.replace("E_3:2", "E_3:nan")),
    "no_branch_lengths": lambda d: _tree(d, "GF2", "((((A_3,B_3)80,C_3)85,D_3)90,E_3);"),
    "non_utf8_imap": lambda d: (_rw(d, "imap", lambda b: b.replace(b"C_3\tC", b"C_3\tC\xe9"), "b")),
    "non_utf8_gene_name": lambda d: (_rw(d, "imap", lambda b: b.replace(b"C_3\t", b"C_3\xe9\t"), "b"),
                                     _rw(d, "GF2.nwk", lambda b: b.replace(b"C_3:", b"C_3\xe9:"), "b")),
    "sptree_polytomy": lambda d: _rw(d, "sp.nwk", lambda s: "(((A,B,C),D),E);\n"),
    "sptree_duplicate_species": lambda d: _rw(d, "sp.nwk", lambda s: "((((A,B),C),(D,A)),E);\n"),
    "sptree_unrooted": lambda d: _rw(d, "sp.nwk", lambda s: "(((A,B),C),D,E);\n"),
    "tree_path_missing": lambda d: os.remove(os.path.join(d, "GF2.nwk")),
}

# commands each case is meaningful for
NOT_APPLICABLE = {
    "PhyloTree_CollapseExpand": {c for c in CASES if "imap" in c or "species" in c or "sptree" in c}
    | {"gene_not_in_imap", "non_utf8_gene_name"},
    "OrthoFilter_LB": {c for c in CASES if "sptree" in c},
    "Ortho_Retriever": {c for c in CASES if "sptree" in c},
}

# What a correct run may do, per case (default: error / warned / same):
# valid inputs that legitimately change the result: only a traceback fails
VALID_VARIANT = {"polytomy_gene_tree", "unary_node", "no_branch_lengths"}
# commands whose result depends on supports / branch lengths / a rooted gene tree / the species-tree leaves
USES_SUPPORT = {"GD_Detector", "GD_Loss_Tracker", "PhyloTree_CollapseExpand", "OrthoFilter_Mono"}
USES_LENGTHS = {"OrthoFilter_LB", "Phylo_Rooter"}
NEEDS_ROOTED = {"GD_Detector", "GD_Loss_Tracker", "Tree_Comparator", "OrthoFilter_Mono", "OrthoFilter_LB"}
SUPPORT_CASES = {"support_0_1", "support_above_100", "support_mixed_scale"}


def expectation(command, case):
    """'any' (no traceback), 'equivalent' (error/warned/same after removing supports) or 'strict'."""
    if case in VALID_VARIANT:
        return "any"
    if case == "support_0_1" or (case in SUPPORT_CASES and command not in USES_SUPPORT):
        return "equivalent"
    if case == "negative_branch_length" and command not in USES_LENGTHS:
        return "any"
    if case == "unrooted_gene_tree" and command not in NEEDS_ROOTED:
        return "any"
    if case == "sptree_polytomy" and command == "Tree_Comparator":
        return "any"  # RF to a non-binary species tree is defined
    return "strict"


# Combinations that fail today (FINDINGS.md of 5_revision/57_watchdog_r1).
KNOWN = {
    ("OrthoFilter_LB", "negative_branch_length"): "WD1-06",
    ("OrthoFilter_LB", "unrooted_gene_tree"): "WD1-07",
    ("OrthoFilter_Mono", "unrooted_gene_tree"): "WD1-07",
    ("Phylo_Rooter", "negative_branch_length"): "WD1-08",
    ("OrthoFilter_Mono", "support_above_100"): "WD1-09",
    ("OrthoFilter_Mono", "support_mixed_scale"): "WD1-09",
    ("PhyloTree_CollapseExpand", "support_above_100"): "WD1-09",
    ("PhyloTree_CollapseExpand", "support_mixed_scale"): "WD1-09",
    ("Tree_Comparator", "unknown_species"): "WD1-10",
    ("Tree_Comparator", "species_case_differs"): "WD1-10",
    ("Tree_Comparator", "non_utf8_imap"): "WD1-10",
    ("Tree_Comparator", "sptree_unrooted"): "WD1-11",
}


def _warnings(text):
    return sum(1 for line in text.splitlines() if "WARNING" in line.upper())


def classify(clean_dir, work, proc):
    if "Traceback (most recent call last)" in proc.stderr:
        return "traceback"
    if proc.returncode != 0:
        return "error"
    skipped = os.path.join(work, "out", "skipped_trees.tsv")
    clean_warnings = _warnings(open(os.path.join(clean_dir, "stderr.txt")).read())
    if _warnings(proc.stderr) > clean_warnings or (
            os.path.exists(skipped) and len(open(skipped).read().splitlines()) > 1):
        return "warned"
    a, b = text_outputs(os.path.join(clean_dir, "out")), text_outputs(os.path.join(work, "out"))
    if a == b:
        return "same"
    if _strip_supports(a) == _strip_supports(b):
        return "same_without_supports"
    return "silent_change"


def _strip_supports(outputs):
    out = {}
    for name, text in outputs.items():
        lines = text.splitlines()
        sep = "," if name.endswith(".csv") else "\t"
        drop = [i for i, h in enumerate(lines[0].split(sep)) if "support" in h.lower()] if lines else []
        new = []
        for line in lines:
            if "(" in line and ";" in line:
                line = re.sub(r"\)[^:,;()\t]*", ")", line)
            elif drop:
                cells = line.split(sep)
                line = sep.join(c for i, c in enumerate(cells) if i not in drop)
            new.append(line)
        out[name] = "\n".join(sorted(new))  # row order is checked by the G2 harness
    return out


_CLEAN = {}


def _clean_run(command, root):
    if command not in _CLEAN:
        d = os.path.join(root, f"clean-{command}")
        write_clean(d)
        p = run_cli(d, [*COMMANDS[command], "--output_dir", "out"])
        assert p.returncode == 0, p.stderr[-2000:]
        open(os.path.join(d, "stderr.txt"), "w").write(p.stderr)
        _CLEAN[command] = d
    return _CLEAN[command]


def _params():
    for command in COMMANDS:
        for case in CASES:
            if case in NOT_APPLICABLE.get(command, set()):
                continue
            marks = []
            if (command, case) in KNOWN:
                marks.append(pytest.mark.xfail(strict=True, reason=KNOWN[(command, case)]))
            yield pytest.param(command, case, id=f"{command}-{case}", marks=marks)


@pytest.mark.parametrize("command, case", list(_params()))
def test_malformed_input_is_not_silent(command, case, tmp_path_factory):
    clean = _clean_run(command, str(tmp_path_factory.getbasetemp()))
    work = str(tmp_path_factory.mktemp(f"{command}-{case}"))
    shutil.rmtree(work)
    write_clean(work)
    CASES[case](work)
    proc = run_cli(work, [*COMMANDS[command], "--output_dir", "out"], timeout=300)
    outcome = classify(clean, work, proc)
    allowed = {"strict": ("error", "warned", "same"),
               "equivalent": ("error", "warned", "same", "same_without_supports"),
               "any": ("error", "warned", "same", "same_without_supports", "silent_change")}[expectation(command, case)]
    assert outcome in allowed, (
        f"{command}/{case}: {outcome}, exit {proc.returncode}; stderr: {proc.stderr[-600:]}")


@pytest.mark.xfail(strict=True, reason="WD1-12")
def test_duplication_inside_a_gene_tree_polytomy_is_reported_or_warned(tmp_path):
    """A and B both have two copies under one polytomy: every binary resolution has a duplication,
    the most parsimonious one ((A_1,B_1),(A_2,B_2)) a duplication shared by two species. Today no GD
    is written for GF1 and nothing is said."""
    write_clean(str(tmp_path))
    CASES["polytomy_gene_tree"](str(tmp_path))
    proc = run_cli(tmp_path, [*COMMANDS["GD_Detector"], "--output_dir", "out"])
    assert proc.returncode == 0, proc.stderr[-1000:]
    rows = [line.split("\t") for line in open(tmp_path / "out" / "gd_result_relaxed.txt").read().splitlines()[1:]]
    reported = any(r[0] == "GF1" for r in rows)
    warned = any("polytom" in line.lower() for line in proc.stderr.splitlines() if "WARNING" in line.upper())
    assert reported or warned
