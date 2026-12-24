"""
Command-line entry point for the PhyloTracer toolkit.

This module defines subcommands, CLI arguments, and command dispatch for
phylogenetic tree processing, orthology filtering, duplication detection,
hybridization analyses, and visualization workflows.
"""

import argparse
import math
import logging
import os
import sys
import tempfile
import textwrap
import time

logger = logging.getLogger(__name__)

import pandas as pd
from ete3 import PhyloTree, Tree
from tqdm import tqdm

from phylotracer import (
    gene_id_transfer,
    num_sptree,
    read_and_return_dict,
    read_phylo_tree,
    read_tree,
    rename_input_tre,
)
from phylotracer._version import __version__
from phylotracer.run_info import RUN_INFO_FILE, RunInfo
from phylotracer import cross_run
from phylotracer.input_checks import (
    EXIT_INPUT_ERROR,
    EXIT_RUN_ERROR,
    SKIP_ERRORS_OPTION,
    SKIPPED_TREES_FILE,
    UNEXPECTED_ERROR,
    InputError,
    PhyloTracerError,
    RunError,
    check_input_files,
    preflight,
    reset_skipped_trees,
    skipped_counts_by_category,
    skipped_trees,
    unexpected_errors,
    write_skipped_trees,

    check_heatmap_matrix,
    check_matrix_columns,
    read_gene_categories,
    read_gene_lengths,
    read_gene_to_lineage,
    read_gene_to_species,
    read_name_list,
    read_two_columns,
)
from phylotracer.BranchLength_NumericConverter import branch_length_numeric_converter_main
from phylotracer.GD_Detector import write_gene_duplication_results, order_children_by_name
from phylotracer.GD_Loss_Tracker import (
    get_path_str_num_dic,
    write_gd_loss_csv,
    write_gd_loss_node_summary_tsv,
    write_gd_loss_events_tsv,
)
from phylotracer.GD_Loss_Visualizer import load_visualizer_species_tree, visualizer_sptree
from phylotracer.GD_Visualizer import gd_visualizer_main
from phylotracer.HaploFinder import (
    check_orders_within_lens,
    generate_dotplot,
    process_gd_result,
    read_gff,
    read_lens,
    split_sequences,
)
from phylotracer.haplofinder_microsynteny import (
    gd_link_pairs,
    microsynteny_main,
    parse_region,
    read_synteny,
    precheck as microsynteny_precheck,
    species_in_imap,
)
from phylotracer.Hybrid_Event import hybrid_event_main
from phylotracer.Hybrid_Tracer import hyde_main
from phylotracer.Hybrid_Visualizer import hyde_visual_leaf_main, hyde_visual_node_main
from phylotracer.Ortho_Retriever import rename_len_dic, split_main
from phylotracer.OrthoFilter_LB import prune_main_LB
from phylotracer.OrthoFilter_Mono import prune_main_Mono
from phylotracer.Tree_Comparator import METRICS as TREE_COMPARATOR_METRICS, tree_comparator_main
from phylotracer.Phylo_Rooter import root_main
from phylotracer.PhyloSupport_Scaler import support_scaler_main
from phylotracer.PhyloTree_CollapseExpand import collapse_expand_main
from phylotracer.Tree_Visualizer import mark_gene_to_sptree_main, view_main
from phylotracer.TreeTopology_Summarizer import statistical_main

# Explicit imports above eliminate wildcard collision risk.

##################################################################

BANNER = textwrap.dedent("""
###############################################################################################
#                                                                                             #
# ██████╗ ██╗  ██╗██╗   ██╗██╗      ██████╗ ████████╗██████╗  █████╗  ██████╗███████╗██████╗  #
# ██╔══██╗██║  ██║╚██╗ ██╔╝██║     ██╔═══██╗╚══██╔══╝██╔══██╗██╔══██╗██╔════╝██╔════╝██╔══██╗ #
# ██████╔╝███████║ ╚████╔╝ ██║     ██║   ██║   ██║   ██████╔╝███████║██║     █████╗  ██████╔╝ #
# ██╔═══╝ ██╔══██║  ╚██╔╝  ██║     ██║   ██║   ██║   ██╔══██╗██╔══██║██║     ██╔══╝  ██╔══██╗ #
# ██║     ██║  ██║   ██║   ███████╗╚██████╔╝   ██║   ██║  ██║██║  ██║╚██████╗███████╗██║  ██║ #
# ╚═╝     ╚═╝  ╚═╝   ╚═╝   ╚══════╝ ╚═════╝    ╚═╝   ╚═╝  ╚═╝╚═╝  ╚═╝ ╚═════╝╚══════╝╚═╝  ╚═╝ #
#                                                                                             #
#    PhyloTracer: A User-Friendly Toolkit for Gene Tree Rooting, Gene Duplication             #
#    Identification, Ortholog Retrieval, Phylogenetic Noise Elimination, Species              #
#    Hybridization Detection,and Visualization.                                               #
#                                                                                             #
#    Pypi: https://pypi.org/project/PhyloTracer                                               #
#    Github: https://github.com/YiyongZhao/PhyloTracer                                        #
#    Licence: MIT license                                                                     #
#    {version_line}#
#    Citation: see CITATION.cff in the repository                                             #
#    Contacts: Tao Li (l948777439@gmail.com); Yiyong Zhao (yz3676@cornell.edu)                #
#                                                                                             #
###############################################################################################
""").replace("{version_line}", f"Version: {__version__}".ljust(89))

# Custom help formatter for better formatting of subcommands and section titles


class CustomHelpFormatter(argparse.RawTextHelpFormatter):
    """Unified CLI help formatter with stable alignment across subcommands."""

    def __init__(self, prog):
        super().__init__(prog, max_help_position=34, width=120)

    def _format_action(self, action):
        if action.dest == 'command' and action.choices:
            # Format the list of available subcommands
            choices = ', '.join(action.choices)
            return f"Available programs:\n  {choices}\n"
        return super()._format_action(action)

    def add_usage(self, usage, actions, groups, prefix=None):
        # Customize the "usage" section prefix
        if prefix is None:
            prefix = "Usage: "  # Change "usage" to "Usage"
        super().add_usage(usage, actions, groups, prefix)

    def start_section(self, heading):
        # Customize section titles
        if heading == "options":
            heading = "Options"  # Change "options" to "Options"
        super().start_section(heading)


def bounded_int(min_value: int = None, max_value: int = None):
    """Create an argparse int type with inclusive bounds."""
    def _validator(value: str) -> int:
        parsed = int(value)
        if min_value is not None and parsed < min_value:
            raise argparse.ArgumentTypeError(f"must be >= {min_value}")
        if max_value is not None and parsed > max_value:
            raise argparse.ArgumentTypeError(f"must be <= {max_value}")
        return parsed
    return _validator


def bounded_float(min_value: float = None, max_value: float = None):
    """Create an argparse float type with inclusive bounds; nan and inf are refused.

    ``float("nan")`` passed both bound checks (every comparison with nan is false), so
    ``--gd_support nan`` ran and returned an empty result with exit 0 (Duet R3-34).
    """
    def _validator(value: str) -> float:
        parsed = float(value)
        if not math.isfinite(parsed):
            raise argparse.ArgumentTypeError(f"must be a finite number, not {value}")
        if min_value is not None and parsed < min_value:
            raise argparse.ArgumentTypeError(f"must be >= {min_value}")
        if max_value is not None and parsed > max_value:
            raise argparse.ArgumentTypeError(f"must be <= {max_value}")
        return parsed
    return _validator


# Create the main parser
parser = argparse.ArgumentParser(
    prog='PhyloTracer',
    description='A comprehensive toolkit for phylogenetic tree analysis, gene family evolution inference, and visualization, supporting tree transformation, rooting, topology summarization, duplication-loss analysis, and hybridization detection.',
    formatter_class=CustomHelpFormatter,
    add_help=False,
)

parser.add_argument('--version', action='version', version=f'PhyloTracer {__version__}')

# Add subparsers for commands
subparsers = parser.add_subparsers(dest='command', help='Available subcommands')


# PhyloTree_CollapseExpand command
PhyloTree_CollapseExpand_parser = subparsers.add_parser('PhyloTree_CollapseExpand', help='Collapse low-support branches or restore resolved binary trees', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer PhyloTree_CollapseExpand --input_GF_list GF_ID2path.imap')
PhyloTree_CollapseExpand_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
PhyloTree_CollapseExpand_parser.add_argument('--support_value', metavar='NUM', type=bounded_float(0.0, 100.0), default=50, help='Node support cutoff in percent used for collapsing internal branches (default=50).\nSupports are read on each tree\'s own scale (0-1 or 0-100); a value strictly between 0 and 1 is read as a fraction (0.5 = 50).\n0 collapses nothing; with a positive cutoff a node without a support label in a tree that has supports (unknown support) is collapsed.')
PhyloTree_CollapseExpand_parser.add_argument('--revert', action='store_true', help='If set, after collapsing, resolve every polytomy into an arbitrary binary order (inserted branches: length 0, support 0). This does not restore the original topology or supports, default = False')
PhyloTree_CollapseExpand_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
PhyloTree_CollapseExpand_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# PhyloSupport_Scaler command
PhyloSupport_Scaler_parser = subparsers.add_parser('PhyloSupport_Scaler', help='Rescale branch support values for all gene trees', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer PhyloSupport_Scaler --input_GF_list GF_ID2path.imap --scale_to 100')
PhyloSupport_Scaler_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
PhyloSupport_Scaler_parser.add_argument('--scale_to', metavar='1|100', choices=['1', '100'], required=True, help='Target support scale: "1" for [0,1], "100" for [0,100]')
PhyloSupport_Scaler_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
PhyloSupport_Scaler_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# BranchLength_NumericConverter command
BranchLength_NumericConverter_parser = subparsers.add_parser('BranchLength_NumericConverter', help='Standardize branch-length precision for all gene trees', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer BranchLength_NumericConverter --input_GF_list GF_ID2path.imap')
BranchLength_NumericConverter_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
BranchLength_NumericConverter_parser.add_argument('--decimal_place', metavar='INT', type=bounded_int(0), default=10, help='Number of decimal places to keep for branch lengths, default = 10')
BranchLength_NumericConverter_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
BranchLength_NumericConverter_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# Phylo_Rooter command
Phylo_Rooter_parser = subparsers.add_parser('Phylo_Rooter', help='Root gene trees using species-tree guidance', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer Phylo_Rooter --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk')
Phylo_Rooter_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
Phylo_Rooter_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
Phylo_Rooter_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
# removed in 1.1.0 (composite score); accepted only to refuse them with an explanation
Phylo_Rooter_parser.add_argument('--weights', nargs='*', default=None, help=argparse.SUPPRESS)
Phylo_Rooter_parser.add_argument('--root_mode', default=None, help=argparse.SUPPRESS)
Phylo_Rooter_parser.add_argument('--outgroup', metavar='FILE', default=None, help='Outgroup species, one name per line (names as in --input_imap). Trees that contain any of them are rooted on these species instead of the dynamic outgroup layer; a tree with none of them uses its dynamic layer (outgroup_source = manual_absent in root_basis.tsv)')
Phylo_Rooter_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
Phylo_Rooter_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# Tree_Comparator command
TREE_COMPARATOR_HELP = 'Topological distance between gene trees (mode 1) or between gene trees and the species tree (mode 2)'
TREE_COMPARATOR_DESCRIPTION = (
    'Topological distance between gene trees (mode 1: all pairs of the list) or between every gene tree and '
    'the species tree (mode 2). --metric species_rf (default): rooted species-cluster distance; every internal '
    'node gives the set of species below it, restricted to the shared species (copies of a species count once); '
    'the distance is the number of such clusters found in only one of the two trees. It is not the MulRF '
    'distance. --metric mulrf: every gene copy is a leaf; RF for two single-copy trees, MulRF (Chaudhary et al. '
    '2013) for a multi-copy against a single-copy tree (mode 2: against the species tree), and the edge-side '
    'multiset distance (a lower bound of the multi-labelled-tree RF) for two multi-copy trees; unrooted unless '
    '--rooted. MulRF is above 0 for a duplication even without any conflict (see copy_structure_term). Every pair '
    'gets a row: no shared species gives NA; a maximum of 0 gives a normalized distance of NA.'
)
Tree_Comparator_parser = subparsers.add_parser(
    'Tree_Comparator',
    allow_abbrev=False,  # the removed --output must not silently mean --output_dir
    help=TREE_COMPARATOR_HELP,
    description=TREE_COMPARATOR_DESCRIPTION,
    formatter_class=CustomHelpFormatter,
    epilog='Example:\n  PhyloTracer Tree_Comparator --mode 1 --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap',
)
Tree_Comparator_parser.add_argument('--mode', choices=['1', '2'], required=True, help='Comparison mode: 1=Gene Tree vs Gene Tree (all pairs), 2=Gene Tree vs Species Tree')
Tree_Comparator_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
Tree_Comparator_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
Tree_Comparator_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=False, help='Species tree file in Newick format (required when --mode 2)')
Tree_Comparator_parser.add_argument('--metric', choices=list(TREE_COMPARATOR_METRICS), default='species_rf', help='Distance: species_rf (default) = rooted species-cluster distance (copies of a species count once); mulrf = RF / MulRF / edge-side multiset distance on gene copies')
Tree_Comparator_parser.add_argument('--rooted', action='store_true', help='mulrf: compare rooted clusters instead of unrooted splits (default unrooted). species_rf is always rooted')
Tree_Comparator_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes, default = 1. The output file is byte-identical for any value')
Tree_Comparator_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory (files tree_comparator_mode1.tsv / tree_comparator_mode2.tsv). default: tree_comparator/ in the current working directory')

# OrthoFilter_LB command
OrthoFilter_LB_parser = subparsers.add_parser('OrthoFilter_LB', help='Remove long-branch outliers from gene trees', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer OrthoFilter_LB --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --rrbr_cutoff 5 --srbr_cutoff 2.5')
OrthoFilter_LB_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
OrthoFilter_LB_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
OrthoFilter_LB_parser.add_argument('--rrbr_cutoff', metavar='FLOAT', type=bounded_float(0.0), default=5, help='RRBR cutoff based on root-to-tip distance, default = 5. RRBR is at most n_leaves - 1, so a tree with at most cutoff + 1 leaves (6 with the default cutoff) loses no tip by RRBR; SRBR still applies')
OrthoFilter_LB_parser.add_argument('--srbr_cutoff', metavar='FLOAT', type=bounded_float(0.0), default=2.5, help='SRBR cutoff based on sister-relative branch ratio, default = 2.5; SRBR counts only for tips with RRBR >= 0.25 (at least 1.25 x the mean root-to-tip distance)')
OrthoFilter_LB_parser.add_argument('--lb_mode', choices=['or', 'and'], default='or', help='Long-branch decision mode: or=RRBR OR SRBR, and=RRBR AND SRBR, default = or')
OrthoFilter_LB_parser.add_argument('--visual', action='store_true', help='If set, export before/after tree visualization PDFs, default = False')
OrthoFilter_LB_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
OrthoFilter_LB_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# OrthoFilter_Mono command
OrthoFilter_Mono_parser = subparsers.add_parser('OrthoFilter_Mono', help='Prune alien lineages inside dominant clades', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer OrthoFilter_Mono --input_GF_list GF_ID2path.imap --input_taxa Clade.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk')
OrthoFilter_Mono_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
OrthoFilter_Mono_parser.add_argument('--input_taxa', metavar='TAXA_LIST', required=True, help='Two-column mapping file (gene_id<TAB>clade_or_lineage_label)')
OrthoFilter_Mono_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
OrthoFilter_Mono_parser.add_argument('--method', choices=['nested', 'purity'], default='nested', help='nested: remove a gene whose sister and aunt subtrees both belong to one other lineage (per gene, independent of lineage size); purity: legacy dominant-lineage purity rule, default = nested')
OrthoFilter_Mono_parser.add_argument('--support_cutoff', metavar='FLOAT', type=bounded_float(0.0, 100.0), default=70.0, help='nested only: minimum support (0-100) of the split that nests a gene, default = 70')
OrthoFilter_Mono_parser.add_argument('--remove_clusters', action='store_true', help='nested only: also remove nested clades of two or more genes (smaller than the host lineage and displaced from their own lineage, or smaller than the host genes beside them); they are always reported; default = False')
OrthoFilter_Mono_parser.add_argument('--purity_cutoff', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=0.95, help='purity only: target purity for dominant lineage, default = 0.95')
OrthoFilter_Mono_parser.add_argument('--max_remove_fraction', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=0.5, help='purity only: maximum fraction of tips removed, per dominant lineage and in total per tree over all pruning rounds (at least one tip), default = 0.5')
OrthoFilter_Mono_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
OrthoFilter_Mono_parser.add_argument('--visual', action='store_true', help='If set, export before/after pruning visualization PDFs, default = False')
OrthoFilter_Mono_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
OrthoFilter_Mono_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# TreeTopology_Summarizer command
TreeTopology_Summarizer_parser = subparsers.add_parser('TreeTopology_Summarizer', help='Summarize and rank gene-tree topologies', description='Summarize single-copy gene-tree topologies (rooted). absolute_topology.txt: identical topologies. relative_topology.txt: trees are taken in a fixed order\n(more species first, then topology string, then tree ID); each unassigned tree with RF = 0 to the seed on the shared species joins the seed\'s group.\nThe groups do not depend on the input order; with partial trees, group sizes are a deterministic assignment, not topology frequencies.', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer TreeTopology_Summarizer --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap')
TreeTopology_Summarizer_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
TreeTopology_Summarizer_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
TreeTopology_Summarizer_parser.add_argument('--visual_top', metavar='INT', type=bounded_int(1), required=False, default=10, help='Number of top-ranked topologies to visualize, default = 10')
TreeTopology_Summarizer_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# Tree_Visualizer command
Tree_Visualizer_parser = subparsers.add_parser(
    'Tree_Visualizer',
    help='Render gene-tree figures with optional metadata overlays',
    formatter_class=CustomHelpFormatter,
    epilog='Example:\n'
           '  PhyloTracer Tree_Visualizer --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap'
)
Tree_Visualizer_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
Tree_Visualizer_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
Tree_Visualizer_parser.add_argument(
    '--gene_categories',
    metavar='TAXA_LIST',
    nargs='+',
    help='One or more files (gene_id<TAB>category_label); each file is one annotation layer. Optional header rule: first line must be gene_id<TAB>HeaderName, where HeaderName is the column title shown on the plot (recommended: Family, Order, Clade; avoid spaces/special chars). For species-tree family-duplication summary, the first file is used as the family mapping.'
)
Tree_Visualizer_parser.add_argument('--keep_branch', metavar='0|1', choices=['0', '1'], help='Whether to preserve branch lengths in plotting: 1=yes, 0=no')
Tree_Visualizer_parser.add_argument('--tree_style', metavar='r|c', choices=['r', 'c'], default='r', help='Tree layout style: r=rectangular, c=circular')
Tree_Visualizer_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', help='Species tree file in Newick format')
Tree_Visualizer_parser.add_argument('--heatmap_matrix', metavar='MATRIX_FILE', help='Gene-associated numeric matrix file (recommended: .txt/.tsv tab-delimited; also supports .csv/.xls/.xlsx), genes as row index (exact gene IDs; a gene that is not a row gets empty cells)')
Tree_Visualizer_parser.add_argument('--visual_gd', action='store_true', help='If set, overlay predicted GD nodes on gene-tree figures, default = False')
Tree_Visualizer_parser.add_argument('--gd_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=50, help='Minimum support of a GD candidate node used by --visual_gd and by the species-tree family map (accepted range: 0-100), default = 50')
Tree_Visualizer_parser.add_argument('--subclade_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=0, help='Minimum support required in GD child subclades used by --visual_gd and by the species-tree family map (accepted range: 0-100), default = 0')
Tree_Visualizer_parser.add_argument('--dup_species_proportion', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=0, help='Minimum number of shared species divided by the number of species under the mapped species-tree node, used by --visual_gd and by the species-tree family map (same meaning as in GD_Detector; range: 0-1), default = 0')
Tree_Visualizer_parser.add_argument('--dup_species_num', metavar='INT', type=bounded_int(1), default=2, help='Minimum number of overlapping duplicated species under a GD node used by --visual_gd and by the species-tree family map, default = 2')
Tree_Visualizer_parser.add_argument('--deepvar', metavar='INT', type=bounded_int(0), default=1, help='Maximum depth difference used by --visual_gd and by the species-tree family map (same meaning as in GD_Detector), default = 1')
Tree_Visualizer_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for drawing the gene trees, default = 1. Each tree is drawn into its own file')
Tree_Visualizer_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# GD_Detector command
GD_Detector_parser = subparsers.add_parser('GD_Detector', help='Detect gene-duplication events and classify GD types', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer GD_Detector --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_sps_tree sptree.nwk --gd_support 50 --subclade_support 50 --dup_species_proportion 0 --dup_species_num 2 --deepvar 1')
GD_Detector_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
GD_Detector_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
GD_Detector_parser.add_argument('--gd_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=50, help='Minimum support of a GD candidate node (accepted range: 0-100; typical: 50-100), default = 50')
GD_Detector_parser.add_argument('--subclade_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=0, help='Minimum support required in GD child subclades (accepted range: 0-100), default = 0')
GD_Detector_parser.add_argument('--dup_species_proportion', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=0, help='Minimum number of shared species divided by the number of species under the mapped species-tree node\n(not the union of the two child clades; range: 0-1), default = 0')
GD_Detector_parser.add_argument('--dup_species_num', metavar='INT', type=bounded_int(1), default=2, help='Minimum number of overlapping duplicated species under a GD node, default = 2')
GD_Detector_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
GD_Detector_parser.add_argument('--deepvar', metavar='INT', type=bounded_int(0), default=1, help='Maximum depth difference (species-tree levels) between the node to which the GD clade maps\nand the LCA of the species found in both child clades, default = 1')
GD_Detector_parser.add_argument('--gdtype_mode', choices=['relaxed', 'strict'], default='relaxed', help='GD type mode: relaxed (species overlap only) or strict (overlap + depth constraint), default = relaxed')
GD_Detector_parser.add_argument('--ils_check', action='store_true', default=False, help='Add the columns gd_type_ils_checked and ils_check_note to gd_result_relaxed.txt (relaxed mode only; default: off).\nA lineage typed single-copy (AXBB/AABX) counts as carrying both copies when one of its species has two genes under the GD node;\nit is labelled uncertain when its species have genes just outside the GD node, and a GD nested in another GD of the same level is uncertain.\nTested on simulated WGDs with incomplete lineage sorting; lineage-specific small duplications are read as retained copies.\nThe default columns and gd_type_relaxed.tsv are unchanged.')
GD_Detector_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
GD_Detector_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')
# GD_Visualizer command
GD_Visualizer_parser = subparsers.add_parser(
    'GD_Visualizer',
    help='Visualize GD counts or GD-type summaries on a species tree',
    formatter_class=CustomHelpFormatter,
    epilog='Example:\n  PhyloTracer GD_Visualizer --input_sps_tree numed_sptree.nwk --gd_result gd_result_relaxed.txt --input_imap gene2sps.imap'
)
GD_Visualizer_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Numbered species tree file in Newick format (use the numbered tree output from GD_Detector, e.g., numed_sptree.nwk); the run stops with an error if a GD level of --gd_result is not a node of this tree')
GD_Visualizer_parser.add_argument('--gd_result', metavar='GD_RESULT', required=True, help='GD result table produced by GD_Detector')
GD_Visualizer_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
GD_Visualizer_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory; the figure is written as gd_visualizer.pdf. default: gd_visualizer/ in the current working directory')
GD_Visualizer_parser.add_argument('--output', metavar='PDF', default=None, help='Deprecated, use --output_dir. Write the figure to this PDF path instead (run_info.json is then <PDF>.run_info.json); cannot be combined with --output_dir')

# GD_Loss_Tracker command
GD_Loss_Tracker_parser = subparsers.add_parser(
    'GD_Loss_Tracker',
    help='Track inferred post-GD lineage states and loss transitions',
    description=(
        'Trace the two child lineages of each GD event on a species tree.\n'
        'Path states 0/1/2 count represented GD child lineages, not individual genes.\n'
        'Loss transitions: 2_1 = two to one; 1_0 = one to zero; 2_0 = two directly to zero.\n'
        'A 2_0 transition counts once, not twice; absence alone does not prove biological loss.'
    ),
    formatter_class=CustomHelpFormatter,
    epilog=(
        'Examples:\n'
        '  PhyloTracer GD_Loss_Tracker --input_GF_list GF_ID2path.imap '
        '--input_sps_tree sptree.nwk --input_imap gene2sps.imap\n'
        '  Add --gd_node "SpeciesA,SpeciesB" --node_count_mode accumulate '
        'to select GDs born at that MRCA.\n\n'
        'Outputs: gd_loss.csv (event/species rows and numeric paths), '
        'gd_loss_node_summary.tsv (mode-specific loss counts), '
        'gd_loss_events.tsv (one row per loss event with the lost GD copy A/B), numed_sptree.nwk.\n'
        'Parsimony counts clade-cover loss assignments once per GD/node/type; '
        'accumulate counts every descendant-species path transition.\n'
        'Neither mode directly exports cumulative inherited-state histories or 2_2 retention counts.\n'
        'Detailed English and Chinese definitions: docs/gd_loss_tracker.rst'
    ),
)
GD_Loss_Tracker_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
GD_Loss_Tracker_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
GD_Loss_Tracker_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
GD_Loss_Tracker_parser.add_argument('--target_species', metavar='SP', action='append', default=None, help='Keep output rows/paths ending in SP; repeat to select several species.\nUse exact input species names. Filtering is applied after per-GD transition inference.')
GD_Loss_Tracker_parser.add_argument('--gd_node', '--mrca_node', dest='gd_node', metavar='SP1,SP2', action='append', default=None, help='Keep GD events born exactly at the MRCA of SP1 and SP2, then trace their descendants.\nUse two exact input species names separated by a comma; repeat to select several GD nodes.\nNot a loss-location filter; does not accept an S-node ID. --mrca_node is a legacy alias.')
GD_Loss_Tracker_parser.add_argument('--include_unobserved_species', action=argparse.BooleanOptionalAction, default=True, help='Classify species absent from the entire gene family by GD-child presence (default: on); gd_loss.csv marks them with Species in family = no.\n--no-include_unobserved_species gives them Species final loss type NA (internal reason: missing_data), the behaviour before 1.1.0; use it when genomes or transcriptomes are incomplete.\nDoes not change GD detection or numeric paths; it does change terminal classification labels.')
GD_Loss_Tracker_parser.add_argument('--node_count_mode', choices=['parsimony', 'accumulate'], default='parsimony', help='Loss-transition counting mode (default: parsimony).\nparsimony: group species sharing a transition type into fully affected clades; count each\n           assigned Tree ID + GD ID + node + type once in the node summary.\naccumulate: count each descendant-species path transition, including repeated ancestral steps.\nChanges GD loss pattern and node-summary counts, not numeric path states or GD detection.\nCounts are transition records, not numbers of lost genes or cumulative inherited states.')
GD_Loss_Tracker_parser.add_argument('--parsimony_min_support_species', metavar='INT', type=bounded_int(1), default=2, help='Minimum affected descendant-species count for an internal parsimony node (default: 2).\nA rejected clade is skipped, not re-expanded into terminal assignments.\nTerminal assignments are exempt; ignored in accumulate mode.')
GD_Loss_Tracker_parser.add_argument('--gd_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=50, help='GD detection: minimum support of a GD candidate node (same meaning as GD_Detector), default = 50')
GD_Loss_Tracker_parser.add_argument('--subclade_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=0, help='GD detection: minimum support of both GD child clades (same meaning as GD_Detector), default = 0')
GD_Loss_Tracker_parser.add_argument('--dup_species_proportion', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=0, help='GD detection: minimum shared-species fraction (same meaning as GD_Detector), default = 0')
GD_Loss_Tracker_parser.add_argument('--dup_species_num', metavar='INT', type=bounded_int(1), default=2, help='GD detection: minimum number of shared species (same meaning as GD_Detector), default = 2')
GD_Loss_Tracker_parser.add_argument('--deepvar', metavar='INT', type=bounded_int(0), default=1, help='GD detection: maximum depth difference (same meaning as GD_Detector), default = 1.\nUse the same five detection values as GD_Detector so both outputs describe the same events\n(join them on Tree ID + GD node).')
GD_Loss_Tracker_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes for the per-tree work, default = 1. The output files are byte-identical for any value')
GD_Loss_Tracker_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# GD_Loss_Visualizer command
GD_Loss_Visualizer_parser = subparsers.add_parser('GD_Loss_Visualizer', help='Visualize GD-loss tracker results on species tree topology', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer GD_Loss_Visualizer --input_sps_tree numed_sptree.nwk --gd_loss_result gd_loss.csv')
GD_Loss_Visualizer_parser.add_argument('--gd_loss_result', metavar='GD_LOSS_RESULT', required=True, help='CSV table generated by GD_Loss_Tracker (gd_loss.csv). When present, the neighboring gd_loss_node_summary.tsv is also used to recover mode-specific node-loss counts.')
GD_Loss_Visualizer_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Numbered species tree file in Newick format (required for species tree layout)')
GD_Loss_Visualizer_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory; the figure is written as gd_loss_visualizer.pdf. default: gd_loss_visualizer/ in the current working directory')
GD_Loss_Visualizer_parser.add_argument('--output', metavar='PDF', default=None, help='Deprecated, use --output_dir. Write the figure to this PDF path instead (run_info.json is then <PDF>.run_info.json); cannot be combined with --output_dir')

# Ortho_Retriever command
Ortho_Retriever_parser = subparsers.add_parser('Ortho_Retriever', help='Retrieve ortholog sets from rooted gene trees', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer Ortho_Retriever --input_GF_list GF_ID2path.imap --input_imap gene2sps.imap --input_gene_length gene2length.imap')
Ortho_Retriever_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
Ortho_Retriever_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
Ortho_Retriever_parser.add_argument('--input_gene_length', metavar='GENE_LENGTH_LIST', required=True, help='Two-column mapping file (gene_id<TAB>gene_length)')
Ortho_Retriever_parser.add_argument('--input_synteny_blocks', metavar='FILE_OR_DIR', default=None, help='Raw synteny file or directory of SpeciesA.SpeciesB.anchors files. An optional third anchors column is the raw pair score.')
Ortho_Retriever_parser.add_argument('--synteny_threshold', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=None, help='Minimum fraction of all candidate cross-species gene pairs supported by synteny (0-1, default = 0.2). Requires --input_synteny_blocks.')
Ortho_Retriever_parser.add_argument('--add_outgroup', action='store_true', default=False, help='Attach strict sister-clade outgroup genes to output trees. Outgroup species must not overlap with ingroup species and must be single-copy within the candidate sister clade.')
Ortho_Retriever_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# Hybrid_Tracer
class _HybridSetting(argparse.Action):
    """Keep explicit GD cutoffs, including zero, independent of argument order."""
    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, values)
        setattr(namespace, self.dest + '_specified', True)


Hybrid_Tracer_parser = subparsers.add_parser('Hybrid_Tracer', help='Prepare HYDE input from GD-supported candidate triplets', description='Screen GD-derived gene sets with HyDe and summarize admixture-compatible triplets.\nThe output is a summary and visualisation of HyDe output, not evidence of hybrid origin on its own.\nFor its call rates in a pre-registered simulation test see the README, section "Hybrid_Tracer".', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer Hybrid_Tracer --input_GF_list gf.txt --input_Seq_GF_list gf_aln.txt --input_sps_tree sptree.nwk --input_imap gene2sps.imap')
Hybrid_Tracer_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
Hybrid_Tracer_parser.add_argument('--input_Seq_GF_list', metavar='ALIGNMENT_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>alignment_path), aligned with --input_GF_list IDs')
Hybrid_Tracer_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
Hybrid_Tracer_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
Hybrid_Tracer_parser.add_argument('--mrca_node', metavar='SP1,SP2', action='append', default=None, help='Restrict Hybrid_Tracer to the MRCA of SP1 and SP2. Format: SpeciesA,SpeciesB (comma-separated, no space). If multiple are provided, only the first valid pair is used.')
Hybrid_Tracer_parser.add_argument('--outgroup_species', metavar='SPECIES', default=None, help='Outgroup species for the GD node chosen with --mrca_node: only genes of this species are used as outgroup genes. Requires --mrca_node.')
Hybrid_Tracer_parser.add_argument('--gd_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=50, help='GD detection: minimum support of a GD candidate node (same meaning as GD_Detector), default = 50')
Hybrid_Tracer_parser.add_argument('--subclade_support', metavar='NUM', type=bounded_float(0.0, 100.0), default=0, help='GD detection: minimum support of both GD child clades (same meaning as GD_Detector), default = 0')
Hybrid_Tracer_parser.add_argument('--dup_species_proportion', metavar='FLOAT', type=bounded_float(0.0, 1.0), default=0, help='GD detection: minimum shared-species fraction (same meaning as GD_Detector), default = 0')
Hybrid_Tracer_parser.add_argument('--dup_species_num', action=_HybridSetting, metavar='INT', type=bounded_int(1), default=2, help='GD detection: minimum number of shared species (same meaning as GD_Detector), default = 2')
Hybrid_Tracer_parser.add_argument('--deepvar', action=_HybridSetting, metavar='INT', type=bounded_int(0), default=1, help='GD detection: maximum depth difference (same meaning as GD_Detector), default = 1')
Hybrid_Tracer_parser.add_argument('--split_groups', action=_HybridSetting, type=bounded_int(1), required=False, default=1, help='Number of partitions for HYDE batch processing, default = 1')
integrated = Hybrid_Tracer_parser.add_argument_group('Integrated focal analysis (exploratory)')
integrated.add_argument('--integrated', action='store_true',
    help='Test all three roles at one --mrca_node using grouped HyDe and Hybrid_Event. '
         'Defaults in this mode: --dup_species_num 1, unlimited depth, --split_groups 5.')
integrated.add_argument('--lineage_map', metavar='FILE', help='species<TAB>lineage for three focal clades')
integrated.add_argument('--gene_blocks', metavar='FILE', help='gene_id<TAB>block_id for linkage-aware grouping')
integrated.add_argument('--threads', type=bounded_int(1), help='Worker processes (default 1)')
integrated.add_argument('--seed', type=bounded_int(0), help='Grouping and resampling seed (default 1)')
integrated.add_argument('--n_boot', type=bounded_int(100), help='Event bootstrap replicates (default 500)')
integrated.add_argument('--visualize', action='store_true', help='Draw grouped HyDe results in SVG and PDF')
Hybrid_Tracer_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# Hybrid_Event
Hybrid_Event_parser = subparsers.add_parser(
    'Hybrid_Event',
    help='Origin of the copies of a candidate polyploid: allopolyploid P1 x P2, unsampled parent, autopolyploid or no event',
    description='Compare event histories of one candidate hybrid species with two candidate parent species by a composite\n'
                'likelihood of rooted quintet topologies (two hybrid genes, one gene of each parent, one outgroup gene)\n'
                'under the multispecies coalescent. Families are selected by copy number, not by duplication nodes.\n'
                'Output: hypotheses ranked by resampling support, the support set (cumulative support >= 0.95)\n'
                'and a call, which is "undetermined" unless the support set lies in one class. Gene trees must be rooted, or give --root_species.',
    formatter_class=CustomHelpFormatter,
    epilog='Example:\n  PhyloTracer Hybrid_Event --input_GF_list gf.txt --input_imap gene2sps.imap --hybrid Ha '
           '--parents P1a P2a --outgroup_species E --root_species O')
Hybrid_Event_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path); one gene tree path per line')
Hybrid_Event_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
Hybrid_Event_parser.add_argument('--hybrid', metavar='SPECIES', required=True, help='Candidate hybrid (polyploid) species')
Hybrid_Event_parser.add_argument('--parents', metavar='SPECIES', nargs=2, required=True, help='Two candidate parent species, P1 and P2')
Hybrid_Event_parser.add_argument('--outgroup_species', metavar='SPECIES', required=True, help='Outgroup species E of the quintets (outside the hybrid and both parents, and outside the shared duplication)')
Hybrid_Event_parser.add_argument('--root_species', metavar='SPECIES', default=None, help='Root every gene tree on the genes of this species (they must form one clade; otherwise the family is skipped). Default: the trees are used as rooted')
Hybrid_Event_parser.add_argument('--subgenome_labels', metavar='FILE', default=None, help='gene_id<TAB>label for genes of --hybrid, exactly two label values (e.g. subgenomes from synteny). Only pairs of hybrid genes with different labels are used and the labels are kept in the topology')
Hybrid_Event_parser.add_argument('--gene_blocks', metavar='FILE', default=None, help='gene_id<TAB>block_id (e.g. synteny blocks). A family is put in the block of its first hybrid gene and blocks are resampled as units, so that linked families do not count as independent. Default: families are resampled')
Hybrid_Event_parser.add_argument('--max_copies', metavar='INT', type=bounded_int(2), default=4, help='Skip families with more than INT genes of the hybrid, of either parent or of the outgroup (large families hold older duplications the hypotheses do not model, and their quintets grow as the product of the copy numbers), default = 4')
Hybrid_Event_parser.add_argument('--n_boot', metavar='INT', type=bounded_int(100), default=500, help='Number of resamples for the support values, default = 500')
Hybrid_Event_parser.add_argument('--seed', metavar='INT', type=bounded_int(0), default=1, help='Random seed (optimiser starts and resampling), default = 1')
Hybrid_Event_parser.add_argument('--threads', metavar='INT', type=bounded_int(1), default=1, help='Number of worker processes (one hypothesis each), default = 1. The output files are byte-identical for any value')
Hybrid_Event_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# Hybrid_Visualizer
Hybrid_Visualizer_parser = subparsers.add_parser('Hybrid_Visualizer', help='Visualize HyDe admixture summaries on the species tree', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer Hybrid_Visualizer --hyde_out hyde_out.txt --input_sps_tree sptree.nwk')
Hybrid_Visualizer_parser.add_argument('--hyde_out', metavar='HYDE_OUT', required=True, help='HYDE output table file')
Hybrid_Visualizer_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
Hybrid_Visualizer_parser.add_argument('--node', action="store_true", default=False, help="Use node-mode heatmaps (monophyletic clade stacking) instead of leaf-mode output")
Hybrid_Visualizer_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')

# HaploFinder
haplofinder_parser = subparsers.add_parser('HaploFinder', help='Unified GD-pair extraction, projection-aware dotplot rendering, candidate conversion-like zone scan, subgenome assignment, and optional FASTA partitioning', formatter_class=CustomHelpFormatter, epilog='Example:\n  PhyloTracer HaploFinder --input_GF_list gf.txt --input_imap gene2sps.imap --input_sps_tree sptree.nwk --species_a ARD --species_b ARH --species_a_gff ARD.gff --species_b_gff ARH.gff --species_a_lens ARD.lens --species_b_lens ARH.lens')
haplofinder_parser.add_argument('--input_GF_list', metavar='GENE_TREE_LIST', required=True, help='Tab-delimited mapping file (GF_ID<TAB>gene_tree_path)')
haplofinder_parser.add_argument('--input_imap', metavar='IMAP', required=True, help='Two-column mapping file (gene_id<TAB>species_name)')
haplofinder_parser.add_argument('--input_sps_tree', metavar='NEWICK_TREE', required=True, help='Species tree file in Newick format')
haplofinder_parser.add_argument('--species_a', metavar='SPECIES_A', type=str, required=False, help='Name of species A (typically the diploid/donor)')
haplofinder_parser.add_argument('--species_b', metavar='SPECIES_B', type=str, required=True, help='Name of species B (typically the polyploid/hybrid)')
haplofinder_parser.add_argument('--species_a_gff', metavar='GFF', required=False, help='Gene position table for species A, WGDI style: chr, gene_id, start, end, strand, order (6 columns; not raw GFF3)')
haplofinder_parser.add_argument('--species_b_gff', metavar='GFF', required=True, help='Gene position table for species B, same 6-column WGDI style')
haplofinder_parser.add_argument('--species_a_lens', metavar='LENS', required=False, help='Chromosome file for species A: chr<TAB>number of genes (WGDI lens)')
haplofinder_parser.add_argument('--species_b_lens', metavar='LENS', required=True, help='Chromosome file for species B: chr<TAB>number of genes (WGDI lens)')
haplofinder_parser.add_argument('--visual_chr_a', metavar='CHR_LIST', required=False, help='Optional chromosome list file (one name per line): draw only these species A chromosomes in the dotplot. Plotting only: haplofinder_output.tsv and the other analysis outputs do not change. May be given without --visual_chr_b (species B then shows all chromosomes)')
haplofinder_parser.add_argument('--visual_chr_b', metavar='CHR_LIST', required=False, help='Optional chromosome list file (one name per line): draw only these species B chromosomes in the dotplot. Plotting only: the analysis outputs do not change. May be given without --visual_chr_a')
haplofinder_parser.add_argument('--gd_support', metavar='NUM', type=bounded_float(0.0, 100.0), required=False, default=50, help='Minimum support of GD nodes used for pair extraction (accepted range: 0-100, default = 50)')
haplofinder_parser.add_argument('--pair_support', metavar='NUM', type=bounded_float(0.0, 100.0), required=False, default=50, help='Minimum support of ortholog/speciation pair nodes (accepted range: 0-100, default = 50)')
haplofinder_parser.add_argument('--size', metavar='FLOAT', type=bounded_float(0.0), required=False, default=0.0005, help='Point size in dotplot rendering (positive float, default = 0.0005)')
# Subgenome assignment and FASTA split arguments
haplofinder_parser.add_argument('--hyb_sps', metavar='HYBRID_SPECIES', type=str, required=False, help='Hybrid species name for subgenome assignment. Requires --parental_sps')
haplofinder_parser.add_argument('--parental_sps', metavar='PARENTAL_SPECIES', type=str, required=False, help='Parental species names for subgenome assignment; space-separated, quoted string (e.g., "ARD ARI"). Subgenome labels A, B, ... follow the names sorted as text, not the order given (e.g., ARD = A, ARI = B). Requires --hyb_sps')
haplofinder_parser.add_argument('--input_fasta', metavar='FASTA_FILE', required=False, help='Input FASTA file (.fa/.fasta). If provided, triggers per-subgenome FASTA partitioning')
haplofinder_parser.add_argument('--output_dir', metavar='DIR', default=None, help='Output directory. If provided, write results directly in DIR (no extra nested module folder). default: command-specific subfolder in current working directory')
# --- gene conversion detection (refactored) ---
haplofinder_parser.add_argument('--min_shared_pairs', metavar='INT', type=bounded_int(1), default=5, help='Minimum gene pairs required between two chromosomes to infer a supported chromosome-pair projection by collinear coverage (default = 5). Increase for noisy datasets.')
haplofinder_parser.add_argument('--min_conv_pairs', metavar='INT', type=bounded_int(1), default=10, help='Minimum gene pairs on a chromosome pair to attempt gene conversion detection (default = 10).')
haplofinder_parser.add_argument('--min_conv_run', metavar='INT', type=bounded_int(1), default=5, help='Minimum length, in genes (the smaller of the distinct species_a and species_b gene counts), of a run of signal-colour pairs reported as a candidate conversion-like zone (default = 5)')
haplofinder_parser.add_argument('--reference_panel', metavar='TSV', help='Opt in to ancestry-pattern audit. Rows: reference, GFF, lens (tab-separated).')
haplofinder_parser.add_argument('--evidence_support', choices=('unknown','bootstrap','ufboot','fasttree','posterior'), default='unknown', help='Support type for panel evidence grades.')
haplofinder_parser.add_argument('--panel_alignments', metavar='TSV', help='Optional family and aligned DNA FASTA paths for panel diagnostics.')
haplofinder_parser.add_argument('--synteny', nargs='+', metavar='FILE', help='Optional anchor files for panel positional matching.')
# --- microsynteny plot of one hybrid region (optional) ---
haplofinder_parser.add_argument('--micro_region', metavar='CHR:START-END', default=None, help='Draw a microsynteny plot of this species_b (hybrid) region: species_a region above it, optional --micro_parent2 region below; writes microsynteny_<chr>_<start>_<end>.pdf, .tsv (every drawn link, link counts) and the JCVI inputs .blocks, .bed, .layout. START/END in bp or with a k/M suffix, e.g. chr05:540000-1200000 or chr05:0.54-1.2Mb. Links, decided per gene pair at its lowest common ancestor L: blue = GD paralog (L is a duplication node, supported with both children at --gd_support, whose two children both hold the hybrid and whose species lie within the species-tree clade of the hybrid and the parents species_a, --micro_parent2, --parental_sps), red = GD ortholog (L is a speciation node supported at --pair_support below such a duplication), grey = syntenic pair from --micro_synteny')
haplofinder_parser.add_argument('--micro_parent_region', metavar='CHR:START-END', default=None, help='species_a region of the microsynteny plot. Default: the species_a chromosome with the most partners of the --micro_region genes (syntenic partners from --micro_synteny, else red/blue GD partners), spanning the longest collinear chain of those pairs (consecutive pairs at most 50 genes apart on both genomes)')
haplofinder_parser.add_argument('--micro_synteny', metavar='FILE', nargs='+', default=None, help='Collinearity file(s) for the grey links of the microsynteny plot and for choosing parent regions: MCScanX .collinearity, JCVI .anchors, WGDI blocks or two-column gene pairs; pairs are assigned to a parent by their gene IDs, so one file may hold both parents. Without it no grey links are drawn')
haplofinder_parser.add_argument('--micro_parent2', metavar='SPECIES', default=None, help='Second parent drawn below the hybrid in the microsynteny plot; its red/blue links come from the same gene trees by the same GD rule. Requires --micro_region and --micro_parent2_gff')
haplofinder_parser.add_argument('--micro_parent2_gff', metavar='GFF', default=None, help='Gene position table of --micro_parent2 (same 6-column format as --species_a_gff)')
haplofinder_parser.add_argument('--micro_scale', choices=['bp', 'gene'], default='bp', help='x axis of the microsynteny plot: bp = genes at their positions (default); gene = equal-width gene columns aligned on species_b: the longest one-to-one non-crossing chain of links of each parent is drawn vertical and gaps are inserted where a track has extra genes (gene order, not distance). Links are ribbons spanning the two gene boxes; gene boxes are outlined and coloured by the strand as drawn')
haplofinder_parser.add_argument('--micro_parent2_region', metavar='CHR:START-END', default=None, help='--micro_parent2 region of the microsynteny plot (default: chosen as for --micro_parent_region)')
# Genes missing from --input_imap: every command that reads a gene-tree list and
# a gene-to-species map stops before any output (exit code 2) unless this option
# is given; a species is never guessed from a gene name.
COMMANDS_WITH_TREE_LIST_AND_MAP = (
    'Phylo_Rooter', 'Tree_Comparator', 'OrthoFilter_LB', 'OrthoFilter_Mono',
    'TreeTopology_Summarizer', 'Tree_Visualizer', 'GD_Detector', 'GD_Loss_Tracker', 'Ortho_Retriever',
    'Hybrid_Tracer', 'HaploFinder', 'Hybrid_Event',
)
for _command_name in COMMANDS_WITH_TREE_LIST_AND_MAP:
    subparsers.choices[_command_name].add_argument(
        '--skip_trees_with_unmapped_genes',
        action='store_true',
        help='Skip gene trees that contain genes missing from --input_imap and list them in skipped_trees.tsv.\n'
             'Default: such genes stop the run before any output (exit code 2); the message names the trees\n'
             'and genes. A species is never guessed from a gene name.',
    )

# A gene tree that fails with an unexpected error (an exception that is not an
# expected input problem) is skipped and listed; the exit code is then 1 unless
# this option is given. Only commands that isolate the work of each tree.
COMMANDS_ISOLATING_TREE_ERRORS = (
    'PhyloTree_CollapseExpand', 'PhyloSupport_Scaler', 'BranchLength_NumericConverter', 'Phylo_Rooter',
    'Tree_Comparator', 'OrthoFilter_LB', 'OrthoFilter_Mono', 'GD_Detector',
    'GD_Loss_Tracker',
)
for _command_name in COMMANDS_ISOLATING_TREE_ERRORS:
    subparsers.choices[_command_name].add_argument(
        SKIP_ERRORS_OPTION,
        action='store_true',
        help='Accept gene trees that fail with an unexpected error: they are skipped and listed in skipped_trees.tsv\n'
             '(category unexpected_error) and the exit code is 0. Default: the other trees are processed and\n'
             'written, but the exit code is 1, because such an error is most likely a bug or an unhandled input case.',
    )

parser.add_argument('-h', '--help', action='store_true', help=argparse.SUPPRESS)
# Analyze command line parameters

_parser = parser
CURRENT_COMMAND = None


# GD_Visualizer and GD_Loss_Visualizer took one output file (--output) before
# 1.1.0. They now take --output_dir like every other command and write these
# fixed file names; --output is kept as a deprecated alias so that old scripts
# still run (with a warning).
FIGURE_FILE_NAMES = {
    "GD_Visualizer": "gd_visualizer.pdf",
    "GD_Loss_Visualizer": "gd_loss_visualizer.pdf",
}


def _figure_path(cli_args, command: str) -> str:
    """The deprecated --output path, else the fixed file name in the output directory (the working directory)."""
    return getattr(cli_args, "output", None) or os.path.join(os.getcwd(), FIGURE_FILE_NAMES[command])


def format_time(seconds):
    days = seconds // (24 * 3600)
    hours = (seconds % (24 * 3600)) // 3600
    minutes = (seconds % 3600) // 60
    seconds = seconds % 60
    return f"{int(days)} d, {int(hours)} h, {int(minutes)} m, {seconds:.2f} s"


def report_execution_time(start_time: float) -> None:
    """Log formatted runtime based on a given start timestamp."""
    runtime_logger_name = (
        f"phylotracer.{CURRENT_COMMAND}" if CURRENT_COMMAND else __name__
    )
    runtime_logger = logging.getLogger(runtime_logger_name)
    runtime_logger.info(
        "Program execution time: %s",
        format_time(time.time() - start_time),
    )


def handle_phylo_tree_collapse_expand(cli_args):
    if cli_args.input_GF_list and cli_args.support_value is not None:
        start_time = time.time()
        tre_dic = read_and_return_dict(cli_args.input_GF_list)
        output_dir = getattr(cli_args, 'output_dir', None)
        collapse_expand_main(tre_dic, cli_args.support_value, revert=cli_args.revert, output_dir=output_dir,
                             threads=getattr(cli_args, 'threads', 1))
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for PhyloTree_CollapseExpand command are missing.")


def handle_phylo_support_scaler(cli_args):
    if cli_args.input_GF_list and cli_args.scale_to:
        start_time = time.time()
        tre_dic = read_and_return_dict(cli_args.input_GF_list)
        support_scaler_main(tre_dic, cli_args.scale_to, threads=getattr(cli_args, 'threads', 1))
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for PhyloSupport_Scaler command are missing.")


def handle_branch_length_numeric_converter(cli_args):
    if cli_args.input_GF_list:
        start_time = time.time()
        tre_dic = read_and_return_dict(cli_args.input_GF_list)
        branch_length_numeric_converter_main(tre_dic, cli_args.decimal_place, threads=getattr(cli_args, 'threads', 1))
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for BranchLength_NumericConverter command are missing.")


def handle_phylo_rooter(cli_args):
    if cli_args.input_GF_list and cli_args.input_imap and cli_args.input_sps_tree:
        start_time = time.time()
        if cli_args.root_mode == "outgroup_first" and cli_args.weights is None:
            logger.warning(
                "--root_mode is ignored (removed in 1.1.0; --root_mode outgroup_first is still accepted so that "
                "old scripts run, and changes nothing). Phylo_Rooter roots a tree on its outgroup branch at the "
                "species-tree root, every other tree by the EBc score learned from the trees of the run (see README).")
        elif cli_args.root_mode is not None or cli_args.weights is not None:
            raise InputError(
                "Phylo_Rooter: the composite score (--root_mode composite / score, --weights) was removed in 1.1.0; "
                "on simulated gene trees it was less accurate than rooting on the outgroup, even with re-fitted "
                "weights. Phylo_Rooter roots a tree on its outgroup branch at the species-tree root, every other tree "
                "by the EBc score learned from the trees of the run (see README). Remove these options."
            )
        gene2new_named_gene_dic, new_named_gene2gene_dic, _, taxa2voucher_dic = gene_id_transfer(cli_args.input_imap)
        sptree = read_phylo_tree(cli_args.input_sps_tree)
        renamed_sptree = rename_input_tre(sptree, taxa2voucher_dic)
        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))
        manual_outgroup = None
        if cli_args.outgroup:
            names = read_name_list(cli_args.outgroup, "--outgroup", "species")
            # species in --input_imap are renamed in the species tree; others keep their name
            ids = {n: taxa2voucher_dic.get(n, n) for n in names}
            missing = sorted(n for n, i in ids.items() if not renamed_sptree.search_nodes(name=i))
            if missing:
                raise InputError("--outgroup: species not in the species tree: " + ", ".join(missing[:10]))
            manual_outgroup = set(ids.values())
            # watchdog 81, m2: an outgroup that is not whole clades at the species-tree root (e.g. an ingroup
            # species) roots the trees against the species tree without any message
            leaves = set(renamed_sptree.get_leaf_names())
            at_root = set()
            for child in renamed_sptree.children:
                side = set(child.get_leaf_names())
                if side <= manual_outgroup:
                    at_root |= side
            if at_root != manual_outgroup or manual_outgroup >= leaves:
                logger.warning(
                    "--outgroup %s: the species %s are not one side of the species-tree root; trees that contain "
                    "them are rooted on them anyway, so these roots disagree with the species tree (and "
                    "outgroup_conflict does not flag it). Give the species of one side of the species-tree root.",
                    cli_args.outgroup, ", ".join(sorted(names)[:10]),
                )
        root_main(
            tre_dic,
            gene2new_named_gene_dic,
            new_named_gene2gene_dic,
            renamed_sptree,
            threads=cli_args.threads,
            manual_outgroup=manual_outgroup,
            species_names={v: k for k, v in taxa2voucher_dic.items()},
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for Phylo_Rooter command are missing.")


def handle_tree_comparator(cli_args):
    if cli_args.input_GF_list and cli_args.input_imap and cli_args.mode:
        start_time = time.time()
        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))

        if cli_args.mode == '2' and not cli_args.input_sps_tree:
            raise InputError("--mode 2 requires --input_sps_tree.")

        tree_comparator_main(
            tre_dic=tre_dic,
            species_tree_path=cli_args.input_sps_tree,
            gene2sp_map_path=cli_args.input_imap,
            mode=cli_args.mode,
            metric=cli_args.metric,
            rooted=cli_args.rooted,
            threads=cli_args.threads,
            output_dir=os.getcwd(),
        )
        report_execution_time(start_time)
    else:
        raise InputError(f"Required arguments for {cli_args.command} command are missing.")


def handle_ortho_filter_lb(cli_args):
    if (
        cli_args.input_GF_list
        and cli_args.input_imap
        and cli_args.rrbr_cutoff is not None
        and cli_args.srbr_cutoff is not None
    ):
        start_time = time.time()
        rrbr_cutoff = cli_args.rrbr_cutoff
        srbr_cutoff = cli_args.srbr_cutoff
        gene2new_named_gene_dic, new_named_gene2gene_dic, voucher2taxa_dic, _ = gene_id_transfer(cli_args.input_imap)
        tre_dic = read_and_return_dict(cli_args.input_GF_list)
        prune_main_LB(
            tre_dic,
            voucher2taxa_dic,
            gene2new_named_gene_dic,
            new_named_gene2gene_dic,
            rrbr_cutoff,
            srbr_cutoff,
            cli_args.lb_mode,
            visual=cli_args.visual,
            threads=getattr(cli_args, 'threads', 1),
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for OrthoFilter_LB command are missing.")


def handle_ortho_filter_mono(cli_args):
    if (
        cli_args.input_GF_list
        and cli_args.input_imap
        and cli_args.input_taxa
        and cli_args.input_sps_tree
        and cli_args.purity_cutoff is not None
        and cli_args.max_remove_fraction is not None
    ):
        if cli_args.remove_clusters and cli_args.method != "nested":
            raise InputError("--remove_clusters applies only to --method nested.")
        if cli_args.method == "purity":
            logger.warning(
                "--method purity is the earlier rule, kept to reproduce old results. Whether it removes a "
                "misplaced gene depends on clade size: in simulation it removed a single misplaced gene only "
                "when the clade held about 9-18 genes (purity_cutoff 0.95). Use the default --method nested "
                "for new analyses."
            )
        start_time = time.time()
        gene2new_named_gene_dic, new_named_gene2gene_dic, _, taxa2voucher_dic = gene_id_transfer(cli_args.input_imap)
        tre_dic = read_and_return_dict(cli_args.input_GF_list)
        taxa_dic = read_gene_to_lineage(cli_args.input_taxa)
        sptree = read_phylo_tree(cli_args.input_sps_tree)
        renamed_sptree = rename_input_tre(sptree, taxa2voucher_dic)
        prune_main_Mono(
            tre_dic,
            taxa_dic,
            renamed_sptree,
            cli_args.purity_cutoff,
            cli_args.max_remove_fraction,
            new_named_gene2gene_dic,
            gene2new_named_gene_dic,
            visual=cli_args.visual,
            method=cli_args.method,
            support_cutoff=cli_args.support_cutoff,
            remove_clusters=cli_args.remove_clusters,
            threads=getattr(cli_args, 'threads', 1),
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for OrthoFilter_Mono command are missing.")


def handle_tree_topology_summarizer(cli_args):
    if cli_args.input_GF_list and cli_args.input_imap:
        start_time = time.time()
        gene2new_named_gene_dic, _, voucher2taxa_dic, _ = gene_id_transfer(cli_args.input_imap)
        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))
        statistical_main(tre_dic, 'topology', gene2new_named_gene_dic, voucher2taxa_dic, cli_args.visual_top)
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for TreeTopology_Summarizer command are missing.")


def handle_tree_visualizer(cli_args):
    def _load_category_map_with_optional_header(file_path):
        """Load a two-column gene-category map and optional column header.

        Supported format:
        - No header: gene_id<TAB>category
        - With header: gene_id<TAB>HeaderName  (first row)
        Lines that do not hold exactly two non-empty columns, and a gene with
        two different categories, stop the run (``read_gene_categories``).
        """
        category_map, header_label = read_gene_categories(file_path)
        if not header_label:
            header_label = os.path.splitext(os.path.basename(file_path))[0]
        return category_map, header_label

    if cli_args.input_GF_list and cli_args.input_imap:
        start_time = time.time()
        if cli_args.visual_gd and not cli_args.input_sps_tree:
            raise InputError("--input_sps_tree is required when --visual_gd is enabled.")
        species_category_list = []
        category_headers = []
        if cli_args.gene_categories is not None:
            for category_file in cli_args.gene_categories:
                category_map, header_label = _load_category_map_with_optional_header(category_file)
                species_category_list.append(category_map)
                category_headers.append(header_label)

        # the heat-map matrix is read and checked before anything is drawn
        df = None
        if cli_args.heatmap_matrix:
            file_extension = os.path.splitext(cli_args.heatmap_matrix)[1].lower()
            if file_extension in ('.xlsx', '.xls'):
                df = pd.read_excel(cli_args.heatmap_matrix, index_col=0)
            elif file_extension == '.csv':
                check_matrix_columns(cli_args.heatmap_matrix, ',')
                df = pd.read_csv(cli_args.heatmap_matrix, index_col=0)
            elif file_extension in ('.txt', '.tsv'):
                check_matrix_columns(cli_args.heatmap_matrix, '\t')
                df = pd.read_csv(cli_args.heatmap_matrix, sep='\t', index_col=0)
            else:
                raise InputError(
                    f"--heatmap_matrix: unsupported file type {file_extension!r} ({cli_args.heatmap_matrix}); "
                    "use .txt/.tsv (tab-delimited, recommended), .csv, .xls or .xlsx."
                )
            check_heatmap_matrix(df, cli_args.heatmap_matrix)

        gene2new_named_gene_dic, new_named_gene2gene_dic, voucher2taxa_dic, taxa2voucher_dic = gene_id_transfer(cli_args.input_imap)
        tre_dic = read_and_return_dict(cli_args.input_GF_list)
        gene2fam = None
        sptree1 = None

        if cli_args.input_sps_tree:
            sptree = read_tree(cli_args.input_sps_tree)
            num_sptree(sptree)
            sptree1 = rename_input_tre(sptree, taxa2voucher_dic)

        # Use the first category map as family-level input only for species-tree
        # mark-up. Do not pass it again to gene-tree tip rendering, otherwise
        # the family layer is drawn twice.
        if species_category_list:
            gene2fam = species_category_list[0]
        if gene2fam is not None and sptree1 is not None:
            gene2sps = read_gene_to_species(cli_args.input_imap, warn_repeats=False)
            mark_gene_to_sptree_main(
                tre_dic,
                species_category_list,
                sptree1,
                gene2fam,
                gene2sps,
                gene2new_named_gene_dic,
                new_named_gene2gene_dic,
                voucher2taxa_dic,
                gd_support=cli_args.gd_support,
                subclade_support=cli_args.subclade_support,
                dup_species_num=cli_args.dup_species_num,
                dup_species_proportion=cli_args.dup_species_proportion,
                deepvar=cli_args.deepvar,
            )

        view_main(
            tre_dic,
            sptree1,
            gene2new_named_gene_dic,
            voucher2taxa_dic,
            species_category_list,
            cli_args.tree_style,
            cli_args.keep_branch,
            new_named_gene2gene_dic,
            category_headers=category_headers,
            gene2fam=None,
            df=df,
            visual=cli_args.visual_gd,
            gd_support=cli_args.gd_support,
            subclade_support=cli_args.subclade_support,
            dup_species_num=cli_args.dup_species_num,
            dup_species_proportion=cli_args.dup_species_proportion,
            deepvar=cli_args.deepvar,
            threads=getattr(cli_args, 'threads', 1),
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for Tree_Visualizer command are missing.")


def handle_gd_detector(cli_args):
    if (
        cli_args.input_GF_list
        and cli_args.input_imap
        and cli_args.input_sps_tree
        and cli_args.gd_support is not None
        and cli_args.subclade_support is not None
        and cli_args.dup_species_proportion is not None
        and cli_args.dup_species_num is not None
        and cli_args.deepvar is not None
    ):
        start_time = time.time()
        gene2new_named_gene_dic, new_named_gene2gene_dic, voucher2taxa_dic, taxa2voucher_dic = gene_id_transfer(cli_args.input_imap)
        sptree = read_phylo_tree(cli_args.input_sps_tree)
        num_sptree(sptree)
        sptree.write(outfile='numed_sptree.nwk', format=1, format_root_node=True)
        index = cross_run.species_index(sptree)
        # Use the classifier's exact child ordering, with the original species names.
        import json
        lineages = {node.name: {label: sorted(child.get_leaf_names())
                               for label, child in zip("AB", order_children_by_name(node))}
                    for node in sptree.traverse() if len(node.children) == 2}
        with open("gd_lineages.json", "w", encoding="utf-8") as handle:
            json.dump(lineages, handle, indent=2, sort_keys=True)
        renamed_sptree = rename_input_tre(sptree, taxa2voucher_dic)
        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))
        output_file = f"gd_result_{cli_args.gdtype_mode}.txt"
        if cli_args.ils_check and cli_args.gdtype_mode != "relaxed":
            raise InputError("--ils_check is defined for --gdtype_mode relaxed only.")
        write_gene_duplication_results(
            output_file,
            tre_dic,
            cli_args.gd_support,
            cli_args.subclade_support,
            cli_args.dup_species_proportion,
            cli_args.dup_species_num,
            renamed_sptree,
            gene2new_named_gene_dic,
            new_named_gene2gene_dic,
            voucher2taxa_dic,
            cli_args.deepvar,
            gdtype_mode=cli_args.gdtype_mode,
            threads=cli_args.threads,
            ils_check=cli_args.ils_check,
            lineage_index=index,
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for GD_Detector command are missing.")


def handle_gd_visualizer(cli_args):
    if cli_args.input_sps_tree and cli_args.gd_result and cli_args.input_imap:
        start_time = time.time()
        sptree = read_tree(cli_args.input_sps_tree)
        taxa = read_gene_to_species(cli_args.input_imap, warn_repeats=False)
        gd_visualizer_main(sptree, cli_args.gd_result, taxa, output_file=_figure_path(cli_args, "GD_Visualizer"))
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for GD_Visualizer command are missing.")


def handle_gd_loss_tracker(cli_args):
    if cli_args.input_GF_list and cli_args.input_sps_tree and cli_args.input_imap:
        start_time = time.time()
        gene2new_named_gene_dic, new_named_gene2gene_dic, voucher2taxa_dic, taxa2voucher_dic = gene_id_transfer(cli_args.input_imap)
        sptree = read_phylo_tree(cli_args.input_sps_tree)
        num_sptree(sptree)
        sptree.write(format=1, outfile="numed_sptree.nwk", format_root_node=True)
        logger.info("Numbered species tree saved to numed_sptree.nwk")
        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))

        allowed_gd_species_sets = set()
        if cli_args.gd_node:
            for pair_str in cli_args.gd_node:
                # A --gd_node value that cannot be used is an error: ignoring it
                # would silently run without the requested restriction.
                if ',' not in pair_str:
                    raise InputError(f"--gd_node: '{pair_str}' is not of the form SpeciesA,SpeciesB.")
                sp1, sp2 = [x.strip() for x in pair_str.split(',', 1)]
                if sp1 == sp2:
                    # ete3 returns the root as the "MRCA" of one species twice
                    raise InputError(f"--gd_node: '{pair_str}' names one species twice; give two different species.")
                try:
                    mrca_clade = sptree.get_common_ancestor(sp1, sp2)
                except Exception as exc:
                    raise InputError(
                        f"--gd_node: cannot find the MRCA of '{sp1}' and '{sp2}' in {cli_args.input_sps_tree}; "
                        f"species in the tree: {', '.join(sorted(leaf.name for leaf in sptree.get_leaves()))}"
                    ) from exc
                species_under_mrca = frozenset(mrca_clade.get_leaf_names())
                allowed_gd_species_sets.add(species_under_mrca)
                logger.info("GD event restricted to EXACT MRCA of %s and %s", sp1, sp2)
                logger.info("   -> Covers species: %s", sorted(species_under_mrca))

        _, _, filtered_records = get_path_str_num_dic(
            tre_dic,
            sptree,
            gene2new_named_gene_dic,
            new_named_gene2gene_dic,
            voucher2taxa_dic,
            taxa2voucher_dic,
            target_species_list=cli_args.target_species,
            allowed_gd_species_sets=allowed_gd_species_sets,
            include_unobserved_species=cli_args.include_unobserved_species,
            node_count_mode=cli_args.node_count_mode,
            parsimony_min_support_species=cli_args.parsimony_min_support_species,
            gd_support=cli_args.gd_support,
            subclade_support=cli_args.subclade_support,
            dup_species_proportion=cli_args.dup_species_proportion,
            dup_species_num=cli_args.dup_species_num,
            deepvar=cli_args.deepvar,
            threads=getattr(cli_args, 'threads', 1),
        )
        cross_run.species_index(sptree)
        with open("duplication_ids.jsonl", "w", encoding="utf-8") as stream:
            seen = set()
            for record in filtered_records:
                gid = record["gd_id"]
                if gid not in seen:
                    seen.add(gid)
                    cross_run.write_event(stream, record["tre_id"], gid, record["gd_node_name"],
                                          record["identity"], gene_node=record["gd_gene_tree_node"])
        write_gd_loss_csv(filtered_records, 'gd_loss.csv', 'numed_sptree.nwk', node_count_mode=cli_args.node_count_mode)
        write_gd_loss_node_summary_tsv(
            filtered_records,
            'gd_loss_node_summary.tsv',
            node_count_mode=cli_args.node_count_mode,
        )
        write_gd_loss_events_tsv(
            filtered_records,
            'gd_loss_events.tsv',
            node_count_mode=cli_args.node_count_mode,
        )
        if os.path.exists('gd_loss.xlsx'):
            os.remove('gd_loss.xlsx')
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for GD_Loss_Tracker command are missing.")


def handle_gd_loss_visualizer(cli_args):
    if cli_args.input_sps_tree and cli_args.gd_loss_result:
        start_time = time.time()
        sptree = load_visualizer_species_tree(cli_args.gd_loss_result, cli_args.input_sps_tree)
        visualizer_sptree(
            cli_args.gd_loss_result,
            sptree,
            output_file=_figure_path(cli_args, "GD_Loss_Visualizer"),
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for GD_Loss_Visualizer command are missing.")


def handle_ortho_retriever(cli_args):
    if cli_args.input_GF_list and cli_args.input_imap and cli_args.input_gene_length:
        start_time = time.time()
        gene2new_named_gene_dic, new_named_gene2gene_dic, _, _ = gene_id_transfer(cli_args.input_imap)
        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))
        len_dic = read_gene_lengths(cli_args.input_gene_length)
        renamed_len_dic = rename_len_dic(len_dic, gene2new_named_gene_dic)
        split_main(
            tre_dic,
            gene2new_named_gene_dic,
            new_named_gene2gene_dic,
            renamed_len_dic,
            synteny_blocks_path=cli_args.input_synteny_blocks,
            synteny_threshold=cli_args.synteny_threshold if cli_args.synteny_threshold is not None else 0.2,
            add_outgroup=cli_args.add_outgroup,
            gene_to_species=read_gene_to_species(cli_args.input_imap, warn_repeats=False),
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for Ortho_Retriever command are missing.")


def handle_hybrid_tracer(cli_args):
    if cli_args.input_GF_list and cli_args.input_Seq_GF_list and cli_args.input_sps_tree and cli_args.input_imap:
        start_time = time.time()
        if cli_args.integrated:
            if len(cli_args.mrca_node or []) != 1:
                raise InputError("--integrated requires exactly one --mrca_node SpeciesA,SpeciesB")
            for key, value in (("dup_species_num", 1), ("deepvar", math.inf), ("split_groups", 5)):
                if not getattr(cli_args, key + "_specified", False):
                    setattr(cli_args, key, value)
        elif cli_args.visualize or any(getattr(cli_args, key) is not None for key in
                                     ("lineage_map", "gene_blocks", "threads", "seed", "n_boot")):
            raise InputError("Integrated analysis options require --integrated")
        sptree = read_phylo_tree(cli_args.input_sps_tree)
        num_sptree(sptree)
        target_node_name = None
        requested_outgroup_species = cli_args.outgroup_species.strip() if cli_args.outgroup_species else None
        if requested_outgroup_species and not cli_args.mrca_node:
            # one outgroup species cannot lie outside every GD node, so the option only
            # applies to the node chosen with --mrca_node; without it it would be ignored
            raise InputError(
                "--outgroup_species needs --mrca_node: the outgroup is used only for the "
                "GD node selected with --mrca_node SpeciesA,SpeciesB"
            )
        if cli_args.mrca_node:
            for pair_str in cli_args.mrca_node:
                if ',' not in pair_str:
                    logger.warning("Invalid mrca_node format '%s'. Skipping.", pair_str)
                    continue
                sp1, sp2 = [x.strip() for x in pair_str.split(',', 1)]
                if sp1 == sp2:
                    # ete3 returns the root as the "MRCA" of one species twice
                    logger.warning("mrca_node '%s' names one species twice. Skipping.", pair_str)
                    continue
                try:
                    mrca_clade = sptree.get_common_ancestor(sp1, sp2)
                    target_node_name = mrca_clade.name
                    logger.info("Hybrid_Tracer target MRCA selected: %s,%s -> %s", sp1, sp2, target_node_name)
                    break
                except Exception as exc:
                    logger.warning("Cannot find MRCA for %s,%s: %s", sp1, sp2, exc)
                    logger.warning("Available species: %s", sorted([leaf.name for leaf in sptree.get_leaves()]))
            if target_node_name is None:
                # none of the given pairs could be used: running on all GDs instead
                # would silently ignore the requested restriction
                raise InputError(
                    "--mrca_node: no usable SpeciesA,SpeciesB pair among "
                    f"{cli_args.mrca_node}; species in the tree: "
                    f"{', '.join(sorted(leaf.name for leaf in sptree.get_leaves()))}"
                )

        if target_node_name:
            logger.info("Target node determined: %s", target_node_name)
            if requested_outgroup_species:
                logger.info(
                    "Explicit outgroup species requested for Hybrid_Tracer: %s",
                    requested_outgroup_species,
                )
        else:
            logger.info("No --mrca_node provided, processing all GD nodes.")

        tre_dic = dict(sorted(read_and_return_dict(cli_args.input_GF_list).items()))
        seq_path_dic = {
            key: value for _, key, value in read_two_columns(
                cli_args.input_Seq_GF_list, "--input_Seq_GF_list", "GF_ID<TAB>alignment_path", path_column=True)
        }
        gene2new_named_gene_dic, _, voucher2taxa_dic, taxa2voucher_dic = gene_id_transfer(cli_args.input_imap)
        rename_sptree = rename_input_tre(sptree, taxa2voucher_dic)

        cross_run.species_index(sptree)
        if cli_args.integrated:
            from phylotracer.hybrid_workflow import run_integrated
            run_integrated(cli_args, sptree, rename_sptree, target_node_name, requested_outgroup_species,
                           tre_dic, seq_path_dic, gene2new_named_gene_dic, taxa2voucher_dic)
            sptree.write(outfile='numed_sptree.nwk', format=1, format_root_node=True)
            report_execution_time(start_time)
            return

        sptree.write(outfile='numed_sptree.nwk', format=1, format_root_node=True)
        hyde_main(
            tre_dic,
            seq_path_dic,
            rename_sptree,
            gene2new_named_gene_dic,
            voucher2taxa_dic,
            target_node=target_node_name,
            gd_group=cli_args.split_groups,
            requested_outgroup_species=requested_outgroup_species,
            gd_support=cli_args.gd_support,
            subclade_support=cli_args.subclade_support,
            dup_species_num=cli_args.dup_species_num,
            dup_species_proportion=cli_args.dup_species_proportion,
            deepvar=cli_args.deepvar,
        )
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for Hybrid_Tracer command are missing.")


def handle_hybrid_event(cli_args):
    start_time = time.time()
    hybrid_event_main(
        gf_list=cli_args.input_GF_list,
        imap=cli_args.input_imap,
        hybrid=cli_args.hybrid,
        parent1=cli_args.parents[0],
        parent2=cli_args.parents[1],
        outgroup=cli_args.outgroup_species,
        output_dir=cli_args.output_dir,
        root_species=cli_args.root_species,
        subgenome_labels=cli_args.subgenome_labels,
        gene_blocks=cli_args.gene_blocks,
        max_copies=cli_args.max_copies,
        n_boot=cli_args.n_boot,
        seed=cli_args.seed,
        threads=cli_args.threads,
    )
    report_execution_time(start_time)


def handle_hybrid_visualizer(cli_args):
    if cli_args.hyde_out and cli_args.input_sps_tree:
        start_time = time.time()
        sptree = read_tree(cli_args.input_sps_tree)
        output_dir = cli_args.output_dir
        if cli_args.node:
            hyde_visual_node_main(cli_args.hyde_out, sptree, output_dir=output_dir)
        else:
            hyde_visual_leaf_main(cli_args.hyde_out, sptree, output_dir=output_dir)
        report_execution_time(start_time)
    else:
        raise InputError("Required arguments for Hybrid_Visualizer command are missing.")


def handle_haplofinder(cli_args):
    if getattr(cli_args, 'reference_panel', None):
        from phylotracer.haplofinder_panel import run_panel
        links = read_synteny(cli_args.synteny) if cli_args.synteny else ()
        if cli_args.synteny and not links:
            raise InputError("--synteny supplied but no links were found")
        return run_panel(cli_args, read_and_return_dict(cli_args.input_GF_list).items(), links)
    start_time = time.time()
    # the position files are checked before the gene-tree step, which can take long
    gff_a = read_gff(cli_args.species_a_gff, "--species_a_gff")[0]
    gff_b = read_gff(cli_args.species_b_gff, "--species_b_gff")[0]
    check_orders_within_lens(gff_a, read_lens(cli_args.species_a_lens, option="--species_a_lens"),
                             "--species_a_gff", "--species_a_lens")
    check_orders_within_lens(gff_b, read_lens(cli_args.species_b_lens, option="--species_b_lens"),
                             "--species_b_gff", "--species_b_lens")
    read_lens(cli_args.species_a_lens, cli_args.visual_chr_a, "--species_a_lens", "--visual_chr_a")
    read_lens(cli_args.species_b_lens, cli_args.visual_chr_b, "--species_b_lens", "--visual_chr_b")
    parental_sps = cli_args.parental_sps.split() if cli_args.parental_sps else None
    hyb_sps = cli_args.hyb_sps if cli_args.hyb_sps else None

    micro_parents = None
    if cli_args.micro_region:
        # fail on the region options before the gene trees are read
        micro_parents = [dict(name=cli_args.species_a, gff=cli_args.species_a_gff,
                              region=cli_args.micro_parent_region)]
        if cli_args.micro_parent2:
            if cli_args.micro_parent2 not in species_in_imap(cli_args.input_imap):
                raise InputError(f"--micro_parent2 {cli_args.micro_parent2}: no gene of this species in --input_imap")
            read_gff(cli_args.micro_parent2_gff, "--micro_parent2_gff")  # errors name the option (D10)
            micro_parents.append(dict(name=cli_args.micro_parent2, gff=cli_args.micro_parent2_gff,
                                      region=cli_args.micro_parent2_region))
        micro_region_genes = microsynteny_precheck(
            cli_args.micro_region, cli_args.species_b, cli_args.species_b_gff, micro_parents)[-1]
        micro_synteny = read_synteny(cli_args.micro_synteny) if cli_args.micro_synteny else None

    # Step 1: raw gene-tree pair labels + optional subgenome assignment
    unscanned_pairs = set()   # pairs of trees without a parental species: drawn, not scanned
    eligible_tree_ids = set() if micro_parents else None
    haplofinder_pairs, pair_source_dict, arh_subgenome_dict = process_gd_result(
        cli_args.input_GF_list, cli_args.input_imap, cli_args.input_sps_tree,
        cli_args.species_a, cli_args.species_b,
        cli_args.gd_support, cli_args.pair_support,
        parental_sps=parental_sps, hyb_sps=hyb_sps, unscanned_pairs=unscanned_pairs,
        eligible_tree_ids=eligible_tree_ids,
    )

    size = cli_args.size if cli_args.size is not None else 0.001

    # Step 2: dotplot + conversion detection + unified output
    out_dir = cli_args.output_dir if cli_args.output_dir else "."
    os.makedirs(out_dir, exist_ok=True)
    generate_dotplot(
        cli_args.species_a_gff, cli_args.species_b_gff,
        cli_args.species_a_lens, cli_args.species_b_lens,
        haplofinder_pairs, cli_args.species_a, cli_args.species_b,
        os.path.join(out_dir, 'haplofinder_pairs'),
        cli_args.visual_chr_a, cli_args.visual_chr_b, size,
        min_pairs=cli_args.min_conv_pairs,
        min_shared_pairs=cli_args.min_shared_pairs,
        min_conv_run=cli_args.min_conv_run,
        pair_source_dict=pair_source_dict,
        arh_subgenome_dict=arh_subgenome_dict,
        output_dir=out_dir,
        unscanned_pairs=unscanned_pairs,
        # the parent of the non-species_a subgenome, if --parental_sps names it (direction column)
        other_parent=(next(iter(set(parental_sps) - {cli_args.species_a}))
                      if parental_sps and cli_args.species_a in parental_sps and len(set(parental_sps)) == 2
                      else None),
    )

    # Step 2b: optional microsynteny plot of one hybrid region
    if micro_parents:
        # GD nodes must map at or below the species-tree LCA of the hybrid and these parents
        target_parents = list(dict.fromkeys([p["name"] for p in micro_parents] + (parental_sps or [])))
        for parent in micro_parents:
            parent["gd_pairs"], parent["gd_conflicts"] = gd_link_pairs(
                cli_args.input_GF_list, cli_args.input_imap, cli_args.input_sps_tree,
                parent["name"], cli_args.species_b, cli_args.gd_support, cli_args.pair_support,
                hybrid_genes=micro_region_genes, target_parents=target_parents,
                eligible_tree_ids=eligible_tree_ids,
            )
        microsynteny_main(cli_args.micro_region, cli_args.species_b, cli_args.species_b_gff,
                          micro_parents, output_dir=out_dir, synteny=micro_synteny, scale=cli_args.micro_scale)

    # Step 3: optional FASTA split
    if cli_args.input_fasta:
        haplofinder_tsv = os.path.join(out_dir, "haplofinder_output.tsv")
        if os.path.exists(haplofinder_tsv):
            split_sequences(
                cli_args.input_fasta, haplofinder_tsv,
                cli_args.species_b_gff, out_dir,
                subgenome_assignments=arh_subgenome_dict,
            )
        else:
            raise RunError("haplofinder_output.tsv was not written, so --input_fasta cannot be split.")

    report_execution_time(start_time)


def print_cli_usage():
    print("Usage: PhyloTracer [-h] [--version] {BranchLength_NumericConverter, GD_Detector, GD_Loss_Tracker, GD_Loss_Visualizer, GD_Visualizer, HaploFinder, Hybrid_Event, Hybrid_Tracer, Hybrid_Visualizer, OrthoFilter_LB, OrthoFilter_Mono, Ortho_Retriever, PhyloSupport_Scaler, PhyloTree_CollapseExpand, Phylo_Rooter, TreeTopology_Summarizer, Tree_Comparator, Tree_Visualizer}")
    print()
    print("Optional arguments:")
    print('  -h, --help            show this help message and exit')
    print('  --version             show the PhyloTracer version and exit')
    print()
    print('Available programs:')
    print('  {BranchLength_NumericConverter, GD_Detector, GD_Loss_Tracker, GD_Loss_Visualizer, GD_Visualizer, HaploFinder, Hybrid_Event, Hybrid_Tracer, Hybrid_Visualizer, OrthoFilter_LB, OrthoFilter_Mono, Ortho_Retriever, PhyloSupport_Scaler, PhyloTree_CollapseExpand, Phylo_Rooter, TreeTopology_Summarizer, Tree_Comparator, Tree_Visualizer}')


COMMAND_HANDLERS = {
    'PhyloTree_CollapseExpand': handle_phylo_tree_collapse_expand,
    'PhyloSupport_Scaler': handle_phylo_support_scaler,
    'BranchLength_NumericConverter': handle_branch_length_numeric_converter,
    'Phylo_Rooter': handle_phylo_rooter,
    'Tree_Comparator': handle_tree_comparator,
    'OrthoFilter_LB': handle_ortho_filter_lb,
    'OrthoFilter_Mono': handle_ortho_filter_mono,
    'TreeTopology_Summarizer': handle_tree_topology_summarizer,
    'Tree_Visualizer': handle_tree_visualizer,
    'GD_Detector': handle_gd_detector,
    'GD_Visualizer': handle_gd_visualizer,
    'GD_Loss_Tracker': handle_gd_loss_tracker,
    'GD_Loss_Visualizer': handle_gd_loss_visualizer,
    'Ortho_Retriever': handle_ortho_retriever,
    'Hybrid_Event': handle_hybrid_event,
    'Hybrid_Tracer': handle_hybrid_tracer,
    'Hybrid_Visualizer': handle_hybrid_visualizer,
    'HaploFinder': handle_haplofinder,
}

DEFAULT_OUTPUT_DIRS = {
    "PhyloTree_CollapseExpand": "collapse_expand_tree",
    "PhyloSupport_Scaler": "support_scaler_tree",
    "BranchLength_NumericConverter": "converter_tree",
    "Phylo_Rooter": "rooted_trees",
    "Tree_Comparator": "tree_comparator",
    "OrthoFilter_LB": "orthofilter_lb",
    "OrthoFilter_Mono": "orthofilter_mono",
    "TreeTopology_Summarizer": "tree_topology_summarizer",
    "Tree_Visualizer": "tree_visualizer",
    "GD_Detector": "gd_detector",
    "GD_Visualizer": "gd_visualizer",
    "GD_Loss_Tracker": "gd_loss_tracker",
    "GD_Loss_Visualizer": "gd_loss_visualizer",
    "Ortho_Retriever": "ortho_retriever",
    "Hybrid_Event": "hybrid_event",
    "Hybrid_Tracer": "hybrid_tracer",
    "Hybrid_Visualizer": "hybrid_visualizer",
    "HaploFinder": "haplofinder",
}


def _abspath_if_exists_str(path_value):
    """Return absolute path for non-empty string values."""
    if isinstance(path_value, str) and path_value:
        return os.path.abspath(path_value)
    return path_value


def _rewrite_mapping_file_with_abs_paths(mapping_file: str) -> str:
    """
    Rewrite a two-column mapping file so the 2nd column path is absolute.

    This is used for GF/Seq-GF mapping files whose second column stores
    file-system paths. Relative paths are resolved against the mapping file
    directory.
    """
    mapping_file = os.path.abspath(mapping_file)
    map_dir = os.path.dirname(mapping_file)
    fd, tmp_path = tempfile.mkstemp(prefix="phylotracer_absmap_", suffix=".imap")
    os.close(fd)
    with open(mapping_file, "r", encoding="utf-8-sig") as fin, open(
        tmp_path, "w", encoding="utf-8"
    ) as fout:
        for raw in fin:
            line = raw.rstrip("\n")
            if not line.strip():
                fout.write(raw)
                continue
            if line.lstrip().startswith("#"):
                fout.write(raw)
                continue

            if "\t" in line:
                parts = line.split("\t", 1)
            else:
                parts = line.split(None, 1)

            if len(parts) < 2:
                fout.write(raw)
                continue

            key, value = parts[0].strip(), parts[1].strip()
            if not key or not value:
                fout.write(raw)
                continue
            if not os.path.isabs(value):
                value = os.path.abspath(os.path.join(map_dir, value))
            fout.write(f"{key}\t{value}\n")
    return tmp_path


def _normalize_input_paths(args):
    """Normalize CLI input paths before switching to output_dir."""
    # Paths passed directly as CLI values
    path_args = [
        "input_imap",
        "input_gene_length",
        "input_synteny_blocks",
        "lineage_map",
        "gene_blocks",
        "input_taxa",
        "input_sps_tree",
        "gd_result",
        "gd_loss_result",
        "hyde_out",
        "heatmap_matrix",
        "input_fasta",
        "output",
        "reference_panel", "panel_alignments",
        "species_a_gff",
        "species_b_gff",
        "species_a_lens",
        "species_b_lens",
        "visual_chr_a",
        "visual_chr_b",
        "micro_parent2_gff",
        "outgroup",
    ]
    for attr in path_args:
        if hasattr(args, attr):
            setattr(args, attr, _abspath_if_exists_str(getattr(args, attr)))

    # List-like path args
    if hasattr(args, "gene_categories") and args.gene_categories:
        args.gene_categories = [os.path.abspath(p) for p in args.gene_categories]
    if getattr(args, "synteny", None):
        args.synteny = [os.path.abspath(p) for p in args.synteny]
    if getattr(args, "micro_synteny", None):
        args.micro_synteny = [os.path.abspath(p) for p in args.micro_synteny]

    # Mapping files with path-bearing 2nd column
    temp_files_to_cleanup = []
    # The user's own list paths are kept (``*_user``) for messages; line numbers
    # are the same in the temporary copies.
    if hasattr(args, "input_GF_list") and args.input_GF_list:
        args.input_GF_list_user = os.path.abspath(args.input_GF_list)
        args.input_GF_list = _rewrite_mapping_file_with_abs_paths(args.input_GF_list)
        temp_files_to_cleanup.append(args.input_GF_list)
    if hasattr(args, "input_Seq_GF_list") and args.input_Seq_GF_list:
        args.input_Seq_GF_list_user = os.path.abspath(args.input_Seq_GF_list)
        args.input_Seq_GF_list = _rewrite_mapping_file_with_abs_paths(args.input_Seq_GF_list)
        temp_files_to_cleanup.append(args.input_Seq_GF_list)

    # Output directory: if not provided, use command-specific default (not with
    # the deprecated --output FILE of GD_Visualizer / GD_Loss_Visualizer).
    if hasattr(args, "output_dir"):
        if not args.output_dir and not getattr(args, "output", None):
            args.output_dir = DEFAULT_OUTPUT_DIRS.get(args.command, None)
        if args.output_dir:
            args.output_dir = os.path.abspath(args.output_dir)

    return temp_files_to_cleanup


# Commands that draw trees with ete3's TreeStyle; ete3 needs PyQt5 for that.
TREE_RENDERING_COMMANDS = ("Tree_Visualizer", "GD_Visualizer", "GD_Loss_Visualizer", "Hybrid_Visualizer")
TREE_RENDERING_ADVICE = (
    'it draws trees with ete3, which needs PyQt5. Install it with  pip install "PhyloTracer[viz]"  '
    "or  conda install -c conda-forge pyqt=5  (on a server without a display also set QT_QPA_PLATFORM=offscreen)"
)


def _needs_tree_rendering(args) -> bool:
    if args.command in TREE_RENDERING_COMMANDS:
        return True
    return args.command in ("OrthoFilter_LB", "OrthoFilter_Mono") and bool(getattr(args, "visual", False))


def _tree_rendering_available() -> bool:
    try:
        from ete3 import TreeStyle  # noqa: F401  (ete3 defines it only when PyQt5 can be imported)
    except ImportError:
        return False
    return True


def main():
    global CURRENT_COMMAND
    if sys.version_info.major == 2:
        print('You are using Python 2. Please upgrade to Python 3. PhyloTracer quit now...')
        sys.exit(1)  # exit with error code on Python 2
    if len(sys.argv) == 2 and sys.argv[1] in ("--version", "-V"):
        # only the version line, so that scripts can read it
        print(f"PhyloTracer {__version__}")
        return
    print(BANNER)
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    args = _parser.parse_args()
    if args.command == "Ortho_Retriever" and not args.input_synteny_blocks and args.synteny_threshold is not None:
        _parser.error("Ortho_Retriever --synteny_threshold requires --input_synteny_blocks")
    if args.command in FIGURE_FILE_NAMES and args.output:
        if args.output_dir:
            _parser.error(
                f"{args.command}: --output is the deprecated form of --output_dir; give one of them, not both"
            )
        logging.getLogger(f"phylotracer.{args.command}").warning(
            "--output is deprecated and will be removed in a future version; use --output_dir DIR "
            "(the figure is then DIR/%s). This run writes %s.", FIGURE_FILE_NAMES[args.command], args.output,
        )
    if _needs_tree_rendering(args) and not _tree_rendering_available():
        what = f"{args.command} --visual" if args.command.startswith("OrthoFilter_") else args.command
        _parser.error(f"{what}: {TREE_RENDERING_ADVICE}")
    if args.command == "HaploFinder":
        a_inputs = (args.species_a, args.species_a_gff, args.species_a_lens)
        if args.reference_panel:
            if any(a_inputs + (args.hyb_sps, args.parental_sps, args.input_fasta, args.micro_region,
                               args.visual_chr_a, args.visual_chr_b)):
                _parser.error("--reference_panel uses only target inputs and panel references")
        elif not all(a_inputs):
            _parser.error("Provide --species_a, --species_a_gff and --species_a_lens or --reference_panel")
        elif args.panel_alignments or args.synteny or args.evidence_support != 'unknown':
            _parser.error("Additional panel options require --reference_panel")
        has_hybrid = bool(args.hyb_sps)
        has_parents = bool(args.parental_sps)
        if has_hybrid != has_parents:
            _parser.error("HaploFinder requires --hyb_sps and --parental_sps together")
        if args.input_fasta and not (has_hybrid and has_parents):
            _parser.error(
                "HaploFinder --input_fasta requires both --hyb_sps and --parental_sps"
            )
        micro_options = {"--micro_parent_region": args.micro_parent_region, "--micro_parent2": args.micro_parent2,
                         "--micro_parent2_gff": args.micro_parent2_gff,
                         "--micro_parent2_region": args.micro_parent2_region,
                         "--micro_synteny": args.micro_synteny,
                         "--micro_scale": args.micro_scale != "bp"}
        given = [option for option, value in micro_options.items() if value]
        if given and not args.micro_region:
            _parser.error(f"HaploFinder {', '.join(given)} requires --micro_region")
        if bool(args.micro_parent2) != bool(args.micro_parent2_gff):
            _parser.error("HaploFinder --micro_parent2 and --micro_parent2_gff go together")
        if args.micro_parent2_region and not args.micro_parent2:
            _parser.error("HaploFinder --micro_parent2_region requires --micro_parent2")
        if args.micro_parent2 and args.micro_parent2 in (args.species_a, args.species_b):
            _parser.error("HaploFinder --micro_parent2 must differ from --species_a and --species_b")
        for option in ("--micro_region", "--micro_parent_region", "--micro_parent2_region"):
            value = getattr(args, option[2:])
            if value:
                try:
                    parse_region(value)
                except ValueError as exc:
                    _parser.error(f"HaploFinder {option} {exc}")
    handler = COMMAND_HANDLERS.get(args.command)
    if handler is None:
        print_cli_usage()
        return
    CURRENT_COMMAND = args.command
    exit_code = run_command(args, handler)
    if exit_code:
        sys.exit(exit_code)


def _side_file_path(args, name: str) -> str:
    """Where a per-run side file (``skipped_trees.tsv``) goes.

    Commands with ``--output_dir`` run inside that directory. A run given the
    deprecated ``--output FILE`` (GD_Visualizer, GD_Loss_Visualizer) gets
    ``<output>.<name>`` next to that file, as before 1.1.0, so two runs in one
    directory do not overwrite each other's side files.
    """
    output_file = getattr(args, "output", None)
    if not getattr(args, "output_dir", None) and output_file:
        return f"{output_file}.{name}"
    return os.path.join(os.getcwd(), name)


def run_command(args, handler) -> int:
    """Restore caller state even on a failed embedded invocation."""
    cwd = os.getcwd()
    explicit = os.environ.get("PHYLTR_OUTPUT_DIR_EXPLICIT")
    try:
        return _execute_command(args, handler)
    finally:
        os.chdir(cwd)
        if explicit is None:
            os.environ.pop("PHYLTR_OUTPUT_DIR_EXPLICIT", None)
        else:
            os.environ["PHYLTR_OUTPUT_DIR_EXPLICIT"] = explicit


def _execute_command(args, handler) -> int:
    """Validate the inputs, run one command and return the process exit code.

    0: finished. 1: the command failed, none of the listed gene trees could be
    processed, or a tree failed with an unexpected error (category
    ``unexpected_error``) and ``--skip_trees_with_errors`` was not given.
    2: an input was refused before the analysis started.
    """
    command_logger = logging.getLogger(f"phylotracer.{args.command}")
    output_dir_user_provided = bool(getattr(args, "output_dir", None))
    os.environ["PHYLTR_OUTPUT_DIR_EXPLICIT"] = "1" if output_dir_user_provided else "0"
    reset_skipped_trees()
    run_info = RunInfo(args.command, sys.argv, os.getcwd())
    temp_files_to_cleanup = []
    exit_code = 0
    error_text = None
    report = None
    started = False
    created_output_dir = False
    try:
        check_input_files(args)
        temp_files_to_cleanup = _normalize_input_paths(args)
        report = preflight(args)
        if hasattr(args, 'output_dir') and args.output_dir:
            directory = args.output_dir
            if os.path.islink(directory) or (os.path.exists(directory) and not os.path.isdir(directory)):
                raise InputError(f"Choose a new output directory, not a file or link: {directory}")
            try:
                os.makedirs(directory)
                created_output_dir = True
            except FileExistsError:
                pass
            # Exclusive reservation prevents simultaneous launches from both passing an empty check.
            if os.listdir(directory):
                raise InputError(f"Output directory is not empty: {directory}. Choose a new --output_dir.")
            os.chdir(directory)
            try:
                with open(RUN_INFO_FILE, "x", encoding="utf-8"):
                    pass
            except FileExistsError as exc:
                raise InputError(f"Output directory already in use: {directory}") from exc
        elif getattr(args, "output", None):
            if os.path.lexists(args.output):
                raise InputError(f"Output file already exists: {args.output}")
            sidecar = _side_file_path(args, RUN_INFO_FILE)
            try:
                with open(sidecar, "x", encoding="utf-8"):
                    pass
            except FileExistsError as exc:
                raise InputError(f"Output file already exists: {sidecar}") from exc
        started = True
        run_info.start(_side_file_path(args, RUN_INFO_FILE), args)
        if report.n_trees_listed and report.n_trees_skipped >= report.n_trees_listed:
            # nothing left to analyse: do not start the command on an empty list
            exit_code = EXIT_RUN_ERROR
        else:
            handler(args)
    except PhyloTracerError as exc:
        kind = "Input error" if isinstance(exc, InputError) else "Error"
        command_logger.error("%s: %s", kind, exc)
        exit_code = exc.exit_code
        error_text = f"{kind}: {exc}"
    except BaseException as exc:
        # an unexpected failure keeps its traceback; run_info.json still records it
        exit_code = exc.code if isinstance(exc, SystemExit) and isinstance(exc.code, int) else EXIT_RUN_ERROR
        error_text = f"{type(exc).__name__}: {exc}"
        _finish_run_info(run_info, exit_code, error_text, report)
        raise
    finally:
        for tmp_file in temp_files_to_cleanup:
            try:
                if tmp_file and os.path.exists(tmp_file):
                    os.remove(tmp_file)
            except OSError as exc:
                logger.warning("Failed to clean temporary mapping file %s: %s", tmp_file, exc)
        if exit_code == EXIT_INPUT_ERROR:
            # refused input: leave nothing behind, not even an empty directory
            if run_info.path and os.path.exists(run_info.path):
                os.remove(run_info.path)
            run_info.path = None
            if created_output_dir:
                try:
                    os.chdir(os.path.dirname(args.output_dir))
                    os.rmdir(args.output_dir)
                except OSError:
                    pass
        elif started and report is not None and report.gf_list:
            try:
                skipped_file = _side_file_path(args, SKIPPED_TREES_FILE)
                write_skipped_trees(skipped_file)
                n_skipped = len({row[0] for row in skipped_trees()})
                # one summary line for every run with a gene-tree list
                if n_skipped:
                    per_category = ", ".join(f"{name}: {n}" for name, n in skipped_counts_by_category().items())
                    command_logger.warning(
                        "Skipped trees: %d of %d listed gene trees were skipped (%s); reasons are in %s",
                        n_skipped, report.n_trees_listed, per_category, skipped_file,
                    )
                else:
                    command_logger.info("Skipped trees: 0 of %d listed gene trees.", report.n_trees_listed)
                if report.n_trees_unmapped:
                    command_logger.warning(
                        "%d gene trees were SKIPPED because they contain %d gene(s) that are not in "
                        "--input_imap (--skip_trees_with_unmapped_genes). The results do not include "
                        "these trees; they are listed in %s.",
                        report.n_trees_unmapped, report.n_genes_unmapped, skipped_file,
                    )
            except OSError as exc:
                logger.warning("Could not write %s: %s", SKIPPED_TREES_FILE, exc)

    all_skipped = bool(
        report is not None
        and report.n_trees_listed
        and len({row[0] for row in skipped_trees()}) >= report.n_trees_listed
    )
    if all_skipped and exit_code in (0, EXIT_RUN_ERROR):
        command_logger.error(
            "None of the %d gene trees listed in %s could be processed.",
            report.n_trees_listed, report.gf_list,
        )
        exit_code = EXIT_RUN_ERROR
        error_text = error_text or "no listed gene tree could be processed"
    errors = unexpected_errors()
    if errors and exit_code == 0 and not getattr(args, "skip_trees_with_errors", False):
        # A programming error inside one tree must not pass as a normal skip.
        n_failed = len({row[0] for row in errors})
        examples = "; ".join(f"{row[0]} ({row[2]}): {row[4]}" for row in errors[:3])
        command_logger.error(
            "%d gene tree(s) failed with an unexpected error and were skipped (category %s in %s): %s%s. "
            "The other trees were processed and their outputs written. Such an error is most likely a bug in "
            "PhyloTracer or an input case it does not handle. Exit code 1; run again with %s to accept "
            "these skips (exit code 0).",
            n_failed, UNEXPECTED_ERROR, _side_file_path(args, SKIPPED_TREES_FILE), examples,
            "; ..." if len(errors) > 3 else "", SKIP_ERRORS_OPTION,
        )
        exit_code = EXIT_RUN_ERROR
        error_text = f"{n_failed} gene tree(s) failed with an unexpected error"
    _finish_run_info(run_info, exit_code, error_text, report)
    return exit_code


def _finish_run_info(run_info, exit_code, error_text, report) -> None:
    try:
        run_info.finish(
            exit_code,
            error=error_text,
            n_trees_listed=report.n_trees_listed if report is not None and report.gf_list else None,
            n_trees_skipped=len({row[0] for row in skipped_trees()}) if report is not None and report.gf_list else None,
            n_trees_skipped_by_category=skipped_counts_by_category() if report is not None and report.gf_list else None,
        )
    except OSError as exc:
        logger.warning("Could not write %s: %s", RUN_INFO_FILE, exc)


if __name__ == "__main__":
    main()
