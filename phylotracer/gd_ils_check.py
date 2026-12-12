"""
Optional ILS check for GD types (GD_Detector) and per-species loss states
(GD_Loss_Tracker), switched on with ``--ils_check``.

Incomplete lineage sorting between the two copies of a duplication can put both
copies of a species into one GD child, or move genes of the duplicated clade
just outside the GD node. The default rules then report a single-copy lineage
(AXBB / AABX) or a lost copy (2_1 / 2_0) although both copies survive. The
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
species has two or more genes under ``d``; a lineage that is still single-copy
but has genes of its species outside ``d`` gives ``uncertain``.

Loss state of species ``s``: retained copies = 2 - lost copies of the default
state. When ``s`` has more genes under ``d`` than retained copies, retained
copies are raised to that number (at most 2); when only genes outside ``d``
contradict the default state, the state is ``uncertain``.

Tested against simulations with known retention (5_revision/39_gd_type_and_loss_ils):
small-scale duplications inside one lineage are read as retained copies, so the
check can under-call losses and over-call AABB when such duplications are frequent.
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
    env_count = Counter(get_species_list(envelope))
    levels = []
    corrected, outside = [], []
    for slots, lineage in ((raw_model[0:2], lineage_a), (raw_model[2:4], lineage_b)):
        level = sum(1 for x in slots if x != "X")
        species = set(lineage.get_leaf_names())
        if level < 2 and any(in_count[s] >= 2 for s in species):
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


def ils_checked_loss_state(loss_type, species, dup_node, accepted_nodes, context=None):
    """ILS-checked copy state (``2_2`` / ``2_1`` / ``2_0`` / ``uncertain`` / NA) of one species.

    ``context`` may hold ``(inner, in_count, env_count)`` precomputed for the node.
    Returns ``(state, note)``.
    """
    if loss_type not in _LOST:
        return loss_type, NO_NOTE
    if context is None:
        inner, envelope = ils_context(dup_node, accepted_nodes)
        context = (inner, Counter(get_species_list(dup_node)), Counter(get_species_list(envelope)))
    inner, in_count, env_count = context
    if inner:
        return ILS_UNCERTAIN, "nested_same_level"
    retained = 2 - _LOST[loss_type]
    n_in, n_env = in_count[species], env_count[species]
    if retained < min(n_in, 2):
        return _STATE[min(2, max(retained, n_in))], "second_copy_in_gd_clade"
    if retained < min(n_env, 2):
        return ILS_UNCERTAIN, "genes_outside_gd_clade"
    return loss_type, NO_NOTE


def loss_context(dup_node, accepted_nodes):
    """Precompute ``(inner, in_count, env_count)`` for ``ils_checked_loss_state``."""
    inner, envelope = ils_context(dup_node, accepted_nodes)
    return inner, Counter(get_species_list(dup_node)), Counter(get_species_list(envelope))
