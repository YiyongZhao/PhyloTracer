"""Known limit (folder 73): Hybrid_Tracer detects duplications with fixed GD_Detector settings
(gd_support 50, dup_species_num 2, deepvar 1), so the duplication created by an allopolyploidy is
missed when one species descends from the hybrid or when the hybrid lineage lies more than one
species-tree level below the node the duplication maps to. Documented in README (Hybrid_Tracer),
docs/analyze.rst and docs/limitations.rst. The xfail tests turn green only if this changes; a
change needs a pre-registered test of the false-positive rate (more duplications from tree error).
"""

import pytest
from ete3 import PhyloTree

from phylotracer import annotate_gene_tree, find_dup_node

# allopolyploid H (copies sister to P1 and to P2), parents far apart; and a two-species hybrid clade
ONE_HYBRID = ("(((((H,P1),A),B),(P2,C)),O);",
              "(((((H_1,P1_1),A_1),B_1),((H_2,P2_1),C_1)),O_1);")
HYBRID_CLADE = ("((((((H1,H2),P1),A),B),(P2,C)),O);",
                "((((((H1_1,H2_1),P1_1),A_1),B_1),(((H1_2,H2_2),P2_1),C_1)),O_1);")


def _n_gd(case, **kw):
    species_tree, gene_tree = PhyloTree(case[0]), PhyloTree(case[1])
    annotate_gene_tree(gene_tree, species_tree)
    return len(find_dup_node(gene_tree, species_tree, **kw))


@pytest.mark.xfail(strict=True, reason="folder 73: one hybrid species -> no GD at Hybrid_Tracer settings")
def test_allopolyploid_gd_of_one_hybrid_species_detected_at_hybrid_tracer_settings():
    assert _n_gd(ONE_HYBRID) == 1


@pytest.mark.xfail(strict=True, reason="folder 73: hybrid clade > 1 level deep -> no GD at deepvar 1")
def test_allopolyploid_gd_of_deep_hybrid_clade_detected_at_hybrid_tracer_settings():
    assert _n_gd(HYBRID_CLADE) == 1


def test_the_same_gds_are_found_with_relaxed_settings():
    """The trees do hold the duplication: relaxed settings find it (guards the xfails above)."""
    assert _n_gd(ONE_HYBRID, dup_species_num=1, max_topology_distance=5) == 1
    assert _n_gd(HYBRID_CLADE, max_topology_distance=5) == 1
