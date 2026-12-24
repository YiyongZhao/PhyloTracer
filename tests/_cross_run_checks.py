"""Compare the meaning of rotated trees without sorting fields inside a row."""
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from _cli_comparison_helpers import canonical_newick_text


def rows(file):
    with file.open() as stream:
        yield from csv.DictReader(stream, delimiter="," if file.suffix == ".csv" else "\t")


def read_ids(folder):
    with (folder / "duplication_ids.jsonl").open() as stream:
        entries = [json.loads(line) for line in stream]
    ids = {str(r["local_id"]): r for r in entries}
    assert len(ids) == len(entries) == len({r["event_key"] for r in entries}) > 0
    return ids


def rotated_content(work):
    d = Path(work) / "out"
    sp = json.loads((d / "lineage_ids.json").read_text())
    ids = read_ids(d)

    def resolve(text):
        return re.sub(r"\bS\d+\b", lambda m: sp[m[0]]["clade_key"], text)

    def key(row):
        return row["event_key"]

    data = {
        "clades": {r["clade_key"]: r["sides"] for r in sp.values()},
        "events": Counter((key(r), r["family"], resolve(r["species_node"])) for r in ids.values()),
    }
    tree = (d / "numed_sptree.nwk").read_text()
    data["tree"] = canonical_newick_text(resolve(tree))
    if (d / "gd_lineages.json").exists():
        def code(label, node):
            if sp[node]["lineage_1"] == "B":
                base = label.removesuffix("_ils_checked")
                suffix = label[len(base):]
                return {"AABX": "AXBB", "AXBB": "AABX"}.get(base, base) + suffix
            return label

        pairs = []
        for r in rows(next(d.glob("gd_result_*.txt"))):
            e = ids[r.pop("gd_id")]
            assert (r.pop("gd_node"), r["#tree_ID"], r["level"]) == (
                e["gene_node"], e["family"], e["species_node"])
            if e["copy_1"] == "B":
                r["gene1"], r["gene2"] = r["gene2"], r["gene1"]
            r["gd_type"] = code(r["gd_type"], r["level"])
            assert r["gd_type"] == e["stable_type"]
            if "gd_type_ils_checked" in r:
                r["gd_type_ils_checked"] = code(r["gd_type_ils_checked"], r["level"])
                assert r["gd_type_ils_checked"] == e["stable_ils_type"]
            pairs.append((key(e), tuple((k, resolve(v)) for k, v in r.items())))
        data["pairs"] = Counter(pairs)
        totals = []
        for r in rows(next(d.glob("gd_type_*.tsv"))):
            node = r.pop("Newick_label")
            totals.append((resolve(node), tuple(sorted((code(k, node), v) for k, v in r.items()))))
        data["totals"] = Counter(totals)
    elif (d / "gd_loss.csv").exists():
        for name in ("gd_loss.csv", "gd_loss_events.tsv", "gd_loss_node_summary.tsv"):
            records = []
            for r in rows(d / name):
                if "GD ID" in r:
                    e = ids[r.pop("GD ID")]
                    assert (r.pop("GD node"), r["Tree ID"], r["GD burst node"]) == (
                        e["gene_node"], e["family"], e["species_node"])
                    r["split"] = key(e)
                    if e["copy_1"] == "B":
                        for suffix in ("genes", "gene count"):
                            a, b = ("GD subclade " + c + " " + suffix for c in "AB")
                            if a in r:
                                r[a], r[b] = r[b], r[a]
                        flip = {"A": "B", "B": "A"}
                        for k in ("Lost copy", "Retained copy"):
                            if k in r:
                                r[k] = flip.get(r[k], r[k])
                        for k in ("Retained copy path", "GD loss pattern by copy"):
                            if k in r:
                                r[k] = re.sub(r"(?<=[\[(])[AB](?=[\])])", lambda m, swap=flip: swap[m[0]], r[k])
                records.append(tuple(sorted((resolve(k), resolve(v)) for k, v in r.items())))
            data[name] = Counter(records)
    else:
        # Species-tree rotation changes S numbers. Compare the same clade in
        # each result row, preserving order, batch, filtered row and outgroup.
        if (d / "hyde_batches.tsv").exists():
            data["batches"] = [
                dict(r, gd_node=sp[r["gd_node"]]["clade_key"]) for r in rows(d / "hyde_batches.tsv")
            ]
        assignments = {}
        for r in rows(d / "hyde_event_assignments.tsv"):
            e = ids[r.pop("gd_event_id")]
            assert (r["tree_id"], r["gd_node"]) == (e["family"], e["species_node"])
            assert int(r.get("batch", 1)) == e["batch"]
            assignments[key(e)] = tuple((k, resolve(v)) for k, v in r.items())
        matrices = defaultdict(dict)
        for r in rows(d / "hyde_gene_matrices_unified.csv"):
            e = ids[r["gd_event_id"]]
            assert (r["tree_id"], r["gd_node"]) == (e["family"], e["species_node"])
            group = matrices[key(e), r["outgroup"]]
            assert r["species"] not in group
            group[r["species"]] = [v for k, v in r.items() if k.startswith("ortholog_group_")]
        data["assignments"] = assignments
        data["matrices"] = {}
        for event, mat in matrices.items():
            species = sorted(mat)
            # Whole columns may move. A single gene moving between columns must fail.
            cols = zip(*(mat[s] for s in species), strict=True)
            data["matrices"][event] = (species, Counter(c for c in cols if any(c)))
        data["summary"] = Counter(resolve(t) for t in (d / "hyde_summary.txt").read_text().splitlines())
    return data
