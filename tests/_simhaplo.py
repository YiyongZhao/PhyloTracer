"""Synthetic allotetraploid for HaploFinder tests (from the 2026-12-05 review).
Diploids ARD (A-parent) and ARI (B-parent), 2 chromosomes x N genes each; tetraploid ARH carries
A subgenome on chr01/chr02 and B subgenome on chr03/chr04; MED outgroup. One gene family per ancestral locus.
Locus classes (truth for each ARH gene = parental origin by phylogeny):
  normal   : (((ARD,ARHa),(ARI,ARHb)),MED)
  lossB    : (((ARD,ARHa),ARI),MED)               -> ARHa = A
  lossA    : ((ARD,(ARI,ARHb)),MED)               -> ARHb = B
  he       : (((ARD,(ARHa,ARHb')),ARI),MED)       -> homoeologous exchange: B-located copy is A-derived
  swap     : (((ARD,ARHb),(ARI,ARHa)),MED)        -> 'noise'/reciprocal: A-located copy is B-derived and vice versa
  auto     : (((ARD,ARI),(ARHa,ARHb)),MED)        -> unresolvable, truth = unassigned
  noparB   : ((ARD,ARHa),MED)                      -> ARI absent: tree not eligible
"""
import os

def build(outdir, n_per_chr=20, classes=None, low_dup_support=()):
    os.makedirs(os.path.join(outdir, "trees"), exist_ok=True)
    classes = classes or {}
    gff = {"ARD": [], "ARI": [], "ARH": []}
    imap, gf, truth = [], [], {}
    fam = 0
    for c in (1, 2):
        for i in range(1, n_per_chr + 1):
            cls = classes.get((c, i), "normal")
            d = f"ARD_c{c}g{i:02d}"; p = f"ARI_c{c}g{i:02d}"
            ha = f"ARH_c{c}g{i:02d}"; hb = f"ARH_c{c+2}g{i:02d}"; o = f"MED_c{c}g{i:02d}"
            nw = {
                "normal": f"((({d}:0.1,{ha}:0.1)100:0.1,({p}:0.1,{hb}:0.1)100:0.1)100:0.1,{o}:0.5);",
                "lossB": f"((({d}:0.1,{ha}:0.1)100:0.1,{p}:0.2)100:0.1,{o}:0.5);",
                "lossA": f"(({d}:0.2,({p}:0.1,{hb}:0.1)100:0.1)100:0.1,{o}:0.5);",
                "he": f"((({d}:0.1,({ha}:0.05,{hb}:0.05)100:0.05)100:0.1,{p}:0.2)100:0.1,{o}:0.5);",
                "swap": f"((({d}:0.1,{hb}:0.1)100:0.1,({p}:0.1,{ha}:0.1)100:0.1)100:0.1,{o}:0.5);",
                "auto": f"((({d}:0.1,{p}:0.1)100:0.1,({ha}:0.1,{hb}:0.1)100:0.1)100:0.1,{o}:0.5);",
                "noparB": f"(({d}:0.1,{ha}:0.1)100:0.1,{o}:0.5);",
            }[cls]
            if (c, i) in low_dup_support:
                nw = nw.replace(")100:0.1,(", ")100:0.1,(", 1)
                # lower the support of the duplication (root-child) node: the clade joining ARHa and ARHb lineages
                head, tail = nw.rsplit(")100:0.1,", 1)
                nw = head + ")30:0.1," + tail
            present = [x for x in (d, p, ha, hb, o) if x in nw]
            exp = {"normal": {ha: "A", hb: "B"}, "lossB": {ha: "A"}, "lossA": {hb: "B"},
                   "he": {ha: "A", hb: "A"}, "swap": {ha: "B", hb: "A"}, "auto": {ha: "unassigned", hb: "unassigned"},
                   "noparB": {ha: "not_eligible"}}[cls]
            for g, lab in exp.items(): truth[g] = (lab, cls)
            tp = os.path.join(outdir, "trees", f"F{fam:03d}.nwk")
            open(tp, "w").write(nw + "\n"); gf.append(f"F{fam:03d}\t{tp}"); fam += 1
            for g in present: imap.append(f"{g}\t{g.split('_')[0]}")
    # gff (WGDI-like: chr, id, start, end, strand, order) for every gene of every locus (even if absent from trees)
    for sp, chrs in (("ARD", (1, 2)), ("ARI", (1, 2)), ("ARH", (1, 2, 3, 4))):
        for c in chrs:
            for i in range(1, n_per_chr + 1):
                gff[sp].append(f"chr{c:02d}\t{sp}_c{c}g{i:02d}\t{i*1000}\t{i*1000+500}\t+\t{i}")
    for sp in gff:
        open(os.path.join(outdir, f"{sp}.gff"), "w").write("\n".join(gff[sp]) + "\n")
        nch = 4 if sp == "ARH" else 2
        open(os.path.join(outdir, f"{sp}.lens"), "w").write("".join(f"chr{c:02d}\t{n_per_chr}\n" for c in range(1, nch + 1)))
    open(os.path.join(outdir, "gf.txt"), "w").write("\n".join(gf) + "\n")
    open(os.path.join(outdir, "gene2sps.imap"), "w").write("\n".join(sorted(set(imap))) + "\n")
    open(os.path.join(outdir, "sptree.nwk"), "w").write("(((ARH,ARI),ARD),MED);\n")
    return truth
