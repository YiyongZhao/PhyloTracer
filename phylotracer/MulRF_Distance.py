"""
Deprecated names of the species-cluster distance.

The distance computed here was called "MulRF" in earlier versions. It is a
rooted species-cluster distance, not the MulRF distance, so the module, the
command and the output columns were renamed (see
``phylotracer.SpeciesCluster_Distance``, command ``SpeciesCluster_Distance``).
This module keeps the old function names and the old result keys for existing
scripts. The numbers are the same.
"""

from __future__ import annotations

import warnings
from typing import Any, Dict, Optional

from ete3 import Tree

from phylotracer.SpeciesCluster_Distance import (  # noqa: F401  (re-exported)
    LEGACY_COLUMN_NAMES,
    build_species_map,
    compute_species_cluster_distance,
    compute_species_cluster_distance_between_gene_trees,
    get_bipartitions_species_level,
    get_bipartitions_species_tree,
    infer_species_from_name,
    load_gene2sp_map,
    species_cluster_distance_main,
)

DEPRECATION_MESSAGE = (
    "'MulRF' is a deprecated name: the value is a rooted species-cluster distance, not the MulRF "
    "distance. Use {new} instead of {old}; the numbers are the same."
)


def _warn(old: str, new: str) -> None:
    warnings.warn(DEPRECATION_MESSAGE.format(old=old, new=new), DeprecationWarning, stacklevel=3)


def compute_mulrf(
    gene_tree: Tree,
    sp_tree: Tree,
    gene2sp_map: Optional[Dict[str, str]] = None,
    separator: str = "_",
    position: str = "last",
) -> Dict[str, object]:
    """Deprecated: ``compute_species_cluster_distance`` with the old result keys."""
    _warn("compute_mulrf", "phylotracer.SpeciesCluster_Distance.compute_species_cluster_distance")
    result = compute_species_cluster_distance(gene_tree, sp_tree, gene2sp_map, separator, position)
    renamed = {"distance": "mulrf", "max_distance": "max_rf", "normalized_distance": "normalized_mulrf"}
    return {renamed.get(key, key): value for key, value in result.items()}


def compute_mulrf_between_gene_trees(
    gene_tree_1: Optional[Tree],
    gene_tree_2: Optional[Tree],
    gene2sp_map_1: Optional[Dict[str, str]] = None,
    gene2sp_map_2: Optional[Dict[str, str]] = None,
    separator: str = "_",
    position: str = "last",
    precomputed_1: Optional[Dict[str, Any]] = None,
    precomputed_2: Optional[Dict[str, Any]] = None,
) -> Dict[str, object]:
    """Deprecated: ``compute_species_cluster_distance_between_gene_trees`` with the old result keys."""
    _warn(
        "compute_mulrf_between_gene_trees",
        "phylotracer.SpeciesCluster_Distance.compute_species_cluster_distance_between_gene_trees",
    )
    result = compute_species_cluster_distance_between_gene_trees(
        gene_tree_1, gene_tree_2, gene2sp_map_1, gene2sp_map_2, separator, position,
        precomputed_1=precomputed_1, precomputed_2=precomputed_2,
    )
    return {LEGACY_COLUMN_NAMES.get(key, key): value for key, value in result.items()}


def mulrf_main(
    tre_dic: Dict[str, str],
    species_tree_path: Optional[str] = None,
    gene2sp_map_path: Optional[str] = None,
    mode: str = "1",
    output_file: str = "mulrf_distance.tsv",
    separator: str = "_",
    position: str = "last",
) -> None:
    """Deprecated: ``species_cluster_distance_main`` writing the old column names."""
    _warn("mulrf_main", "phylotracer.SpeciesCluster_Distance.species_cluster_distance_main")
    species_cluster_distance_main(
        tre_dic,
        species_tree_path=species_tree_path,
        gene2sp_map_path=gene2sp_map_path,
        mode=mode,
        output_file=output_file,
        separator=separator,
        position=position,
        legacy_column_names=True,
    )
