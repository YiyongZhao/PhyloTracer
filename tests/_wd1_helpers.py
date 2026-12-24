"""Shared helpers for command-line checks.

G2 (determinism): build a small work directory from an example (first N families),
optionally perturbed (family-list order, imap line order, Newick child order of the
gene trees or of the species tree, --threads), run one command and collect its text
outputs. Newick strings are re-ordered with a small text-level parser so that every
label, support and branch length keeps its exact characters.
"""

import os
import random
import shutil
import subprocess
import sys

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EXAMPLES = os.path.join(REPO, "example_data")
TEXT_SUFFIXES = (".txt", ".tsv", ".csv", ".nwk", ".imap", ".tre", ".tree", ".treefile", ".newick", ".log")
NOT_COMPARED = {"run_info.json", "stdout.log", "stderr.log"}


# ----------------------------------------------------------------------
# Newick text parser (no quoted labels with brackets needed for the examples)
# ----------------------------------------------------------------------

def _parse(text, i=0):
    """Return ((children, label), next_index) for the subtree starting at ``text[i]``."""
    children = []
    if text[i] == "(":
        i += 1
        while True:
            child, i = _parse(text, i)
            children.append(child)
            if text[i] == ",":
                i += 1
                continue
            if text[i] == ")":
                i += 1
                break
            raise ValueError(f"bad Newick at {i}: {text[i:i + 20]!r}")
    start = i
    depth = 0
    while i < len(text):
        c = text[i]
        if c == "[":
            depth += 1
        elif c == "]":
            depth -= 1
        elif depth == 0 and c in ",);":
            break
        elif c == "'" and depth == 0:
            i = text.index("'", i + 1)
        i += 1
    return (children, text[start:i]), i


def parse_newick(text):
    text = text.strip()
    node, i = _parse(text, 0)
    rest = text[i:].strip()
    if rest not in (";", ""):
        raise ValueError(f"trailing text after Newick: {rest[:30]!r}")
    return node


def write_newick(node):
    children, label = node
    if children:
        return "(" + ",".join(write_newick(c) for c in children) + ")" + label
    return label


def reverse_children(node):
    children, label = node
    return ([reverse_children(c) for c in reversed(children)], label)


def rotate_children(node, rng):
    """Shuffle children at every node (seeded)."""
    children, label = node
    kids = [rotate_children(c, rng) for c in children]
    rng.shuffle(kids)
    return (kids, label)


def canonical(node):
    """Children sorted by their own canonical text: equal trees give equal strings."""
    children, label = node
    kids = sorted(canonical(c) for c in children)
    return "(" + ",".join(kids) + ")" + label if kids else label


def canonical_newick_text(text):
    out = []
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("(") and s.endswith(";"):
            try:
                out.append(canonical(parse_newick(s)) + ";")
                continue
            except (ValueError, IndexError):
                pass
        out.append(line)
    return "\n".join(out)


def perturb_newick_text(text, how, seed=7):
    tree = parse_newick(text)
    if how == "reverse":
        tree = reverse_children(tree)
    elif how == "shuffle":
        tree = rotate_children(tree, random.Random(seed))
    return write_newick(tree) + ";\n"


# ----------------------------------------------------------------------
# Work directories
# ----------------------------------------------------------------------

def read_pairs(path):
    rows = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                a, b = line.rstrip("\r\n").split("\t")[:2]
                rows.append((a, b))
    return rows


def build_case(dest, case, variant="base", n_trees=None):
    """Write the inputs of ``case`` into ``dest`` with one perturbation; return the argument list.

    ``case``: dict with ``dir`` (example folder), ``gf`` (family list in it), ``n`` (families
    taken), ``args`` (list; ``{gf}`` = family list, ``{f:NAME}`` = auxiliary file NAME of the
    example folder copied into ``dest``), ``imaps`` (aux names whose line order the
    ``imap_order`` variant shuffles), ``seq`` (optional alignment list in the folder).
    """
    os.makedirs(dest, exist_ok=True)
    src = os.path.join(EXAMPLES, case["dir"])
    gf_rows = read_pairs(os.path.join(src, case["gf"]))[: n_trees or case["n"]]
    os.makedirs(os.path.join(dest, "trees"), exist_ok=True)
    lines = []
    for fam, rel in gf_rows:
        path = rel if os.path.isabs(rel) else os.path.normpath(os.path.join(src, rel))
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        if variant == "child_order":
            text = perturb_newick_text(text, "reverse")
        elif variant == "child_shuffle":
            text = perturb_newick_text(text, "shuffle")
        name = os.path.basename(path)
        with open(os.path.join(dest, "trees", name), "w", encoding="utf-8") as out:
            out.write(text)
        lines.append(f"{fam}\ttrees/{name}\n")
    if variant == "gf_order":
        lines = lines[::-1]
    with open(os.path.join(dest, "gf.txt"), "w", encoding="utf-8") as out:
        out.writelines(lines)
    if case.get("seq"):
        seq_rows = dict(read_pairs(os.path.join(src, case["seq"])))
        with open(os.path.join(dest, "seq.txt"), "w", encoding="utf-8") as out:
            for fam, _ in gf_rows:
                if fam in seq_rows:
                    out.write(f"{fam}\t{os.path.normpath(os.path.join(src, seq_rows[fam]))}\n")
    args = []
    for token in case["args"]:
        if token == "{gf}":
            args.append("gf.txt")
        elif token == "{seq}":
            args.append("seq.txt")
        elif token.startswith("{f:"):
            name = token[3:-1]
            target = os.path.join(dest, os.path.basename(name))
            if not os.path.exists(target):
                with open(os.path.join(src, name), encoding="utf-8") as handle:
                    text = handle.read()
                if variant == "imap_order" and name in case.get("imaps", ()):
                    body = text.splitlines(keepends=True)
                    random.Random(11).shuffle(body)
                    body = [b if b.endswith("\n") else b + "\n" for b in body]
                    text = "".join(body)
                if variant == "sptree_child_order" and name == case.get("sptree"):
                    text = perturb_newick_text(text, "reverse")
                with open(target, "w", encoding="utf-8") as out:
                    out.write(text)
            args.append(os.path.basename(name))
        else:
            args.append(token)
    if variant == "threads":
        args += ["--threads", "3"]
    return args


def run_cli(cwd, args, timeout=900):
    env = dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0", QT_QPA_PLATFORM="offscreen",
               MPLBACKEND="Agg", OMP_NUM_THREADS="1")
    return subprocess.run([sys.executable, "-m", "phylotracer.Phylo_Tracer", *args], cwd=str(cwd), env=env,
                          capture_output=True, text=True, timeout=timeout)


def text_outputs(directory, canonical_trees=False):
    found = {}
    for base, _, files in os.walk(directory):
        for name in files:
            if name in NOT_COMPARED or not name.endswith(TEXT_SUFFIXES):
                continue
            path = os.path.join(base, name)
            with open(path, encoding="utf-8", errors="replace") as handle:
                text = handle.read()
            if canonical_trees:
                text = canonical_newick_text(text)
            found[os.path.relpath(path, directory)] = text
    return found


def diff_outputs(a, b):
    """Names of files that differ or exist on one side only."""
    names = sorted(set(a) | set(b))
    return [n for n in names if a.get(n) != b.get(n)]


def first_difference(a, b):
    la, lb = a.splitlines(), b.splitlines()
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return f"line {i + 1}: {x[:160]!r} != {y[:160]!r}"
    return f"lengths {len(la)} vs {len(lb)}"


def copy_tree(src, dst):
    shutil.copytree(src, dst)


# ----------------------------------------------------------------------
# Content-level normalisation (G2 content test): order, running IDs and labels removed
# ----------------------------------------------------------------------

def species_node_sets(numed_sptree_text):
    """``{S#: '{leaf,...}'}`` from a numed_sptree.nwk text."""
    out = {}

    def walk(node):
        children, label = node
        leaves = [] if children else [label.split(":")[0]]
        for c in children:
            leaves += walk(c)
        name = label.split(":")[0]
        if children and name:
            out[name] = "{" + "|".join(sorted(leaves)) + "}"
        return leaves

    if numed_sptree_text:
        walk(parse_newick(numed_sptree_text.strip()))
    return out


def normalise_content(outputs):
    """Sorted rows; ID columns dropped; S# -> leaf set; N#, A/B copy letters, event numbers masked;
    comma lists and Newick cells in canonical order; cells of a row sorted."""
    import csv
    import re
    smap = species_node_sets(outputs.get("numed_sptree.nwk", ""))
    out = {}
    for name, text in outputs.items():
        if name.endswith("numed_sptree.nwk"):
            continue
        lines = text.splitlines()
        if not lines:
            out[name] = []
            continue
        if not name.endswith((".txt", ".tsv", ".csv")):
            out[name] = sorted(canonical_newick_text(text).splitlines())
            continue
        sep = "," if name.endswith(".csv") else "\t"
        header = next(csv.reader([lines[0]], delimiter=sep))
        # running IDs, and the columns that name a copy A or B (gene-tree child order decides which is A)
        drop = {i for i, c in enumerate(header)
                if c.strip("#").strip().lower().replace(" ", "_") in ("gd_id",)
                or any(k in c.lower() for k in ("subclade a", "subclade b", "lost copy", "retained copy", "by copy"))}
        rows = []
        for line in lines:
            cells = next(csv.reader([line], delimiter=sep)) if line else [""]
            norm = []
            for i, c in enumerate(cells):
                if i in drop:
                    continue
                # Keep every padding cell in wide GD matrices. Empty fields
                # cannot contain labels or IDs that need normalization.
                if not c:
                    norm.append(c)
                    continue
                if c.startswith("(") and c.endswith(";"):
                    try:
                        c = canonical(parse_newick(c)) + ";"
                    except (ValueError, IndexError):
                        pass
                c = re.sub(r"\bS\d+\b", lambda m: smap.get(m.group(0), m.group(0)), c)
                c = re.sub(r"\bN\d+\b", "N?", c)
                c = re.sub(r"(_T)\d+(_\d+)\b", r"\1?\2", c)       # Ortho_Retriever sub-tree numbers
                c = re.sub(r"^(\S+)-\d+$", r"\1-?", c)             # Hybrid_Tracer event numbers
                c = re.sub(r"\((AB|A|B)\)", "(copy)", c)
                if c in ("A", "B"):
                    c = "copy"
                if "," in c and "(" not in c:
                    c = ",".join(sorted(c.split(",")))
                norm.append(c)
            rows.append(sep.join(sorted(norm)))
        out[name] = sorted(rows)
    return out
