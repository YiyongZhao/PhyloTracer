"""Read-only topology diagnostics for copy-resolved losses.

Do not infer an ILS probability. Extra copies can also arise from duplications
and tree error. Missing observations alone cannot identify a biological loss.
"""
from collections import Counter, defaultdict

from phylotracer.gd_ils_check import _masked_copy_count, ils_context


def _diagnose(row, nested, masked, outside):
    if row["loss_type"] == "2_2":
        return "not_applicable", "none"
    species = row["species_voucher"]
    absent = row["loss_confidence"].startswith("unobserved")
    reasons = []
    if nested:
        reasons.append("nested_same_level")
    if masked[species] > 1:
        reasons.append("multiple_effective_copies")
    if outside[species]:
        reasons.append("outside_gene")
    if absent:
        reasons.append("absent_from_family")
    if nested or masked[species] > 1 or outside[species]:
        return "conflict", ",".join(reasons)
    if absent:
        return "unobserved", "absent_from_family"
    return "no_conflict", "none"


def annotate_loss_flags(rows, duplication, accepted):
    """Annotate one full GD before target filtering, without editing its assignments."""
    nested, envelope = ils_context(duplication, accepted)
    masked = _masked_copy_count(duplication)
    inside = set(duplication.get_leaf_names())
    outside = Counter(g.split("_", 1)[0] for g in envelope.get_leaf_names() if g not in inside)
    members = defaultdict(list)
    for row in rows:
        row["loss_check"], row["loss_note"] = _diagnose(row, nested, masked, outside)
        row["event_checks"] = {}
        for key in row["effective_copy_keys"]:
            members[key].append(row)

    # Unknown species do not vote for or against a topology conflict.
    for key, group in members.items():
        observed = [r for r in group if not r["loss_confidence"].startswith("unobserved")]
        affected = sum(r["loss_check"] == "conflict" for r in observed)
        if nested or (observed and affected == len(observed)):
            status = "conflict"
        elif not observed:
            status = "unobserved"
        elif affected:
            status = "mixed"
        else:
            status = "no_conflict"
        notes = sorted({reason for r in group for reason in r["loss_note"].split(",")
                        if reason != "none"})
        for row in group:
            row["event_checks"][key] = (status, ",".join(notes) or "none")

    # Legacy 1 -> 0 chain check: formal gd_loss_events.tsv exports only 2_1 and
    # 2_0 losses, while direct callers or legacy inputs carrying 1_0 keys still
    # retain upstream-conflict annotation without ever mapping 1_0 to 2_2.
    for key, group in members.items():
        if key[1] != "1_0":
            continue
        if not any(k[1] == "2_1" for r in group for k in r["event_checks"]):
            for row in group:
                status, notes = row["event_checks"][key]
                row["event_checks"][key] = (
                    status, "prior_not_assigned" if notes == "none" else notes + ",prior_not_assigned"
                )
        elif any(k[1] == "2_1" and val[0] == "conflict"
               for r in group for k, val in r["event_checks"].items()):
            for row in group:
                status, notes = row["event_checks"][key]
                row["event_checks"][key] = (
                    "conflict" if status == "conflict" else "upstream_conflict",
                    "prior_2_1" if notes == "none" else notes + ",prior_2_1",
                )
