"""
Optional ILS check for GD types (GD_Detector ``--ils_check``).

Incomplete lineage sorting between the two copies of a duplication can put both
copies of a species into one GD child, or move genes of the duplicated clade
just outside the GD node. The default rules then report a single-copy lineage
(AXBB / AABX) although both copies survive. The
check reads only the gene tree and adds a second label next to the default one;
it never changes the default columns.

Definitions for one accepted duplication node ``d`` (accepted = returned by
``find_dup_node`` with the run's options):

- inner: ``d`` lies below another accepted duplication node with the same
  species-tree mapping. Its label is ``uncertain`` (the outer node holds the
  duplication; the inner one is the same event split by ILS, or a nested event
  that cannot be told apart from it).
- envelope: climb from ``d`` while the parent is not an accepted duplication
  node; the highest node reached. "Outside genes" of a species are its genes in
  the envelope that are not under ``d``.

GD type (relaxed coverage): a child lineage that the default rule covers with
fewer than two copies is counted as carrying both copies when one of its
species has two or more copies under ``d``; a lineage that is still single-copy
but has genes of its species outside ``d`` gives ``uncertain``. Copies are
counted after monophyly masking (Yang & Smith 2014): every clade under ``d``
whose genes all belong to one species counts as one copy. Two sister genes of
one species are a species-specific (terminal) duplication; under DLCoal
(Rasmussen & Kellis 2012) ILS between the two WGD copies cannot make them
sisters, so they are not read as the second copy.

Tested against simulations with known retention (5_revision/39_gd_type_and_loss_ils;
masking re-evaluated in 53_ilscheck_haplofinder_fixes): a small-scale duplication
shared by several species of one lineage is still read as a retained copy. GD_Loss_Tracker reuses the
local context and masking helpers for annotations only (see gd_loss_flags).
"""

from collections import Counter

from phylotracer import get_species_list

ILS_UNCERTAIN = "uncertain"
NO_NOTE = "-"
_LOST = {"2_2": 0, "2_1": 1, "2_0": 2}
_STATE = {2: "2_2", 1: "2_1", 0: "2_0"}


def ils_context(dup_node, accepted_nodes):
    """Return ``(inner, envelope)`` for one accepted duplication node."""
    accepted = {id(n) for n in accepted_nodes}
    node_map = getattr(dup_node, "map", None)
    inner = any(
        id(a) in accepted and getattr(a, "map", None) == node_map
        for a in dup_node.get_ancestors()
    )
    envelope = dup_node
    while envelope.up is not None and id(envelope.up) not in accepted:
        envelope = envelope.up
    return inner, envelope


def _masked_copy_count(clade):
    """Copies per species under ``clade``: each maximal single-species clade counts once."""
    species_of = {}
    for node in clade.traverse("postorder"):
        if node.is_leaf():
            species_of[node] = {node.name.split("_")[0]}
        else:
            species_of[node] = set().union(*(species_of[c] for c in node.children))
    return Counter(
        next(iter(species_of[node]))
        for node in clade.iter_leaves(is_leaf_fn=lambda n: len(species_of[n]) == 1)
    )


def _type_from_levels(level_a, level_b):
    if level_a == 2 and level_b == 2:
        return "AABB"
    if level_a == 1 and level_b == 2:
        return "AXBB"
    if level_a == 2 and level_b == 1:
        return "AABX"
    return "Complex"


def classify_gd_ils_checked(clade, raw_model, lineage_a, lineage_b, accepted_nodes):
    """ILS-checked GD type of one duplication node.

    Parameters
    ----------
    clade : ete3 node
        Accepted duplication node (gene tree annotated by ``annotate_gene_tree``).
    raw_model : str
        Relaxed four-slot code of the node (``copy1-A, copy2-A, copy1-B, copy2-B``).
    lineage_a, lineage_b : ete3 nodes
        Child lineages A and B of the mapped species-tree node (GD_Detector order).
    accepted_nodes : list
        All accepted duplication nodes of the gene tree.

    Returns
    -------
    tuple
        ``(label, note, lineages)``: label AABB / AXBB / AABX / Complex /
        ``uncertain``; note ``-``, ``nested_same_level``,
        ``second_copy_in_gd_clade`` or ``genes_outside_gd_clade``; lineages =
        names of the lineage nodes the note refers to (empty for ``-``).
    """
    inner, envelope = ils_context(clade, accepted_nodes)
    if inner:
        return ILS_UNCERTAIN, "nested_same_level", []
    in_count = Counter(get_species_list(clade))
    copy_count = _masked_copy_count(clade)
    env_count = Counter(get_species_list(envelope))
    levels = []
    corrected, outside = [], []
    for slots, lineage in ((raw_model[0:2], lineage_a), (raw_model[2:4], lineage_b)):
        level = sum(1 for x in slots if x != "X")
        species = set(lineage.get_leaf_names())
        if level < 2 and any(copy_count[s] >= 2 for s in species):
            level = 2
            corrected.append(lineage.name)
        if level < 2 and any(env_count[s] > in_count[s] for s in species):
            outside.append(lineage.name)
        levels.append(level)
    if outside:
        return ILS_UNCERTAIN, "genes_outside_gd_clade", outside
    if corrected:
        return _type_from_levels(*levels), "second_copy_in_gd_clade", corrected
    return _type_from_levels(*levels), NO_NOTE, []
