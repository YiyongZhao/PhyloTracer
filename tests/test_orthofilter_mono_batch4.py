"""OrthoFilter_Mono must rank non-target ("alien") candidates deterministically:
taxon distance x nesting depth x small tip fraction, with factors scaled to
(0, 1] so no candidate scores 0, and ties broken by leaf name.

Background (review 2026-12-05):
- B-M4: the score was phylo_norm * depth_norm * coverage_term with min-max
  normalised factors, so every candidate at the minimum of either factor scored
  0 and the removed tip depended on child order;
- B-M5: the pass-1 rule "keep at least one tip of each non-target clade" was
  checked per candidate, not cumulatively, so a whole clade could be removed.
"""

import glob
import os
import subprocess
import sys

from ete3 import Tree

from phylotracer.OrthoFilter_Mono import select_alien_tips_for_removal

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def caterpillar(names, bl=0.1):
    nwk = f"{names[0]}:{bl}"
    for n in names[1:]:
        nwk = f"({nwk},{n}:{bl}):{bl}"
    return nwk


def _run(tmp_path, tag, gene_nwk, genes, sptree):
    d = tmp_path / tag
    d.mkdir()
    (d / "GF1.nwk").write_text(gene_nwk + "\n")
    (d / "gf.list").write_text(f"GF1\t{d / 'GF1.nwk'}\n")
    (d / "imap").write_text("".join(f"{g}\t{g.split('_')[0]}\n" for g in genes))
    (d / "taxa").write_text("".join(f"{g}\t{g[0]}c\n" for g in genes))
    (d / "sptree.nwk").write_text(sptree + "\n")
    p = subprocess.run(
        [sys.executable, "-m", "phylotracer.Phylo_Tracer", "OrthoFilter_Mono",
         "--input_GF_list", "gf.list", "--input_imap", "imap", "--input_taxa", "taxa",
         "--input_sps_tree", "sptree.nwk", "--output_dir", "out", "--method", "purity"],
        cwd=d, env=dict(os.environ, PYTHONPATH=REPO, PYTHONHASHSEED="0"), capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    pf = glob.glob(str(d / "out" / "pruned_tree" / "GF1*"))
    return set(genes) - set(Tree(open(pf[0]).read().strip()).get_leaf_names())


def test_distant_alien_is_removed_first_regardless_of_child_order(tmp_path):
    X = [f"X{i:02d}" for i in range(36)]
    sp = Tree("((Y0,Y1),(Z0,(Z1," + caterpillar(X) + ")));").write(format=9)
    genes = [f"{s}_g1" for s in X + ["Y0", "Y1", "Z0", "Z1"]] + ["Y0_g2", "Z0_g2", "Y0_g3"]
    xl = [f"{s}_g1" for s in X]
    half_y = f"(Y1_g1:0.1,{caterpillar(xl[:18])}):0.1"   # distant alien, nesting depth 2
    half_z = f"(Z1_g1:0.1,{caterpillar(xl[18:36])}):0.1"  # close alien, same depth
    out = "((Y0_g1:0.1,Z0_g1:0.1):0.1,(Y0_g2:0.1,(Z0_g2:0.1,Y0_g3:0.1):0.1):0.1)"
    ra = _run(tmp_path, "a", f"({out}:0.1,({half_y},{half_z}):0.1);", genes, sp)
    rb = _run(tmp_path, "b", f"({out}:0.1,({half_z},{half_y}):0.1);", genes, sp)
    assert ra == rb == {"Y1_g1"}


def test_pass1_keeps_one_tip_of_each_nontarget_clade_cumulatively():
    dom = Tree("(" + ",".join([f"Xc_t{i}" for i in range(36)] + ["Yc_a", "Yc_b", "Wc_a", "Wc_b"]) + ");")
    l2c = {lf.name: lf.name.split("_")[0] for lf in dom}
    scores = [{"leaf_names": ["Yc_a"], "combined_score": 3.0},
              {"leaf_names": ["Yc_b"], "combined_score": 2.0},
              {"leaf_names": ["Wc_a"], "combined_score": 1.0},
              {"leaf_names": ["Wc_b"], "combined_score": 0.5}]
    assert select_alien_tips_for_removal(scores, dom, l2c, "Xc", 0.94, 0.5) == {"Yc_a", "Wc_a"}
