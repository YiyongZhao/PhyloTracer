"""Map local traversal labels to reproducible gene splits and species clades."""
from __future__ import annotations

import hashlib
import json


def _key(parts):
    # Explicit boundaries distinguish IDs containing punctuation and nested sets.
    return hashlib.sha256(json.dumps(parts, ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()


def daughters(node, original):
    """Both children in local A/B order, retaining every original gene ID."""
    return tuple(tuple(sorted(original[g] for g in child.get_leaf_names())) for child in node.children)


def event(family, node, original):
    left, right = daughters(node, original)
    return {"event_key": _key([family, sorted((left, right))]),
            "copy_1": "A" if left < right else "B"}


def species_index(tree):
    """Use the numbered tree before renaming leaves, in the classifier's child order."""
    index = {}
    for node in tree.traverse():
        if node.is_leaf():
            continue
        children = sorted(node.children, key=lambda x: x.num)
        sides = [sorted(child.get_leaf_names()) for child in children]
        index[node.name] = {"clade_key": _key(sorted(node.get_leaf_names())),
                            "sides": sorted(sides),
                            "lineage_1": ("A" if sides[0] < sides[1] else "B") if len(sides) == 2 else None}
    with open("lineage_ids.json", "w", encoding="utf-8") as out:
        json.dump(index, out, ensure_ascii=False, sort_keys=True, indent=2)
    return index


def canonical_type(label, lineage_1):
    if lineage_1 == "B":
        return {"AXBB": "AABX", "AABX": "AXBB"}.get(label, label)
    return label


def write_event(stream, family, local_id, level, identity, **fields):
    row = dict(family=family, local_id=local_id, species_node=level, **identity, **fields)
    print(json.dumps(row, ensure_ascii=False, separators=(",", ":")), file=stream)
