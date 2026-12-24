"""Descriptive diagnostics for the integrated workflow. Never select or rank a GD here."""

from collections import Counter, defaultdict
import json
import math

from phylotracer import (
    SpeciesTreeLookup, cross_run, get_node_support_percent, infer_support_scale,
    normalize_support_threshold, species_sets_by_node,
)

FIELDS = ("family target event_key gd copy_1 species_A species_B shared_species shared_count target_count "
          "depth_difference support support_A support_B actual_failures ordinary_failures "
          "outgroup outgroup_gene complete_trio_possible extraction used_fragments quartet_sites "
          "H_lineage H_shared_members H_shared H_observed H_total")
DEFAULTS = dict(gd_support=50, clade_support=0, dup_species_num=1, dup_species_percent=0,
                max_topology_distance=math.inf)


def failures(supports, shared, total, depth, settings):
    """All unmet conditions, including ones after the first exclusion."""
    node, *children = supports
    reasons = []
    for key, values in (("gd_support", [node]), ("clade_support", children)):
        cutoff = normalize_support_threshold(settings[key])
        if cutoff > 0 and not all(value >= cutoff for value in values):
            reasons.append(key)
    if shared < settings["dup_species_num"]:
        reasons.append("shared_species")
    if shared / total < settings["dup_species_percent"]:
        reasons.append("overlap_fraction")
    if depth is None:
        reasons.append("no_overlap_lca")
    elif depth > settings["max_topology_distance"]:
        reasons.append("deepvar")
    return ",".join(reasons)


def _names(values):
    return json.dumps(sorted(values), ensure_ascii=False, separators=(",", ":"))


def inspect_splits(tree, species_tree, target, events, family, original, vouchers, labels, settings,
                   outgroup, get_out, lookup=None):
    """Inspect the unfiltered postorder traversal, retaining accepted IDs from the full tree."""
    inverse = {v: s for s, v in vouchers.items()}
    scale = infer_support_scale(tree)
    lookup = lookup or SpeciesTreeLookup(species_tree)
    total = len(lookup.species_below(target))
    sets = species_sets_by_node(tree)
    observed = {inverse[s] for s in sets[tree]}
    members = defaultdict(set)
    for species, lineage in labels.items():
        members[lineage].add(species)
    local = {gd: i for i, gd in enumerate(events, 1)}
    # Same terminal single-copy subtrees as process_one_gd, irrespective of
    # outgroup availability, sequence quality or nested duplicate ownership.
    complete = {}
    sizes = {}
    for node in tree.traverse("postorder"):
        sizes[node] = sum(sizes[c] for c in node.children) if node.children else 1
        if sizes[node] == len(sets[node]):
            complete[node] = len({labels.get(inverse[s]) for s in sets[node]} - {None}) == 3
        else:
            complete[node] = any(complete[c] for c in node.children)
        if node.is_leaf() or node.map != target:
            continue
        left, right = node.children
        common = sets[left] & sets[right]
        lca = lookup.overlap_node(common) if common else None
        depth = abs(node.depth - lca.depth) if lca is not None else None
        shared = {inverse[s] for s in common}
        supports = [get_node_support_percent(c, scale) for c in (node, left, right)]
        actual, ordinary = (failures(supports, len(shared), total, depth, rule)
                            for rule in (settings, DEFAULTS))
        identity = cross_run.event(family, node, original)
        status = "not_gd" if not shared else "filtered" if node not in local else "accepted"
        prefix = (family, target, identity["event_key"], local.get(node), identity["copy_1"],
                  _names(inverse[s] for s in sets[left]), _names(inverse[s] for s in sets[right]),
                  _names(shared), len(shared), total, depth,
                  *(s if math.isfinite(s) else None for s in supports),
                  actual, ordinary, outgroup, original.get(get_out(node)), int(complete[node]))
        for name, group in sorted(members.items()):
            yield prefix, status, (name, _names(group & shared), len(group & shared),
                                   len(group & observed), len(group))


def diagnostic_rows(splits, audit):
    """Repeat the event-wide extraction counts for each of the three possible H lineages."""
    outcomes = defaultdict(Counter)
    for row in audit:
        gd, sites, reason = row[1], row[-2], row[-1]
        outcomes[gd][reason] += 1
        outcomes[gd]["sites"] += sites
    for prefix, status, lineage in splits:
        if status == "accepted":
            counts = outcomes[prefix[3]]
            status = ",".join(sorted(set(counts) - {"sites"}))
            yield (*prefix, status, counts["used"], counts["sites"], *lineage)
        else:
            yield (*prefix, status, None, None, *lineage)
