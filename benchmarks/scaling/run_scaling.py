#!/usr/bin/env python
"""Time every PhyloTracer analysis command on a grid of tree counts x tree sizes.

For every grid cell (number of gene trees x tips per tree) the script simulates one data
set (see ``simulate_cell``), then runs each command through ``/usr/bin/time -v`` pinned to
fixed CPUs with ``taskset``, and records the wall-clock time and the peak resident set size.
Phylo_Rooter and GD_Detector are also run with ``--threads 8`` on 8 CPUs.

Usage (all paths are created; the work directory must not hold an earlier run):

    python benchmarks/scaling/run_scaling.py --workdir RUN_DIR --cpus 0-39 --cpus8 48-111 \
        [--trees 10 50 100 200] [--tips 10 50 200 1000 2000] [--timeout 10800]

Every finished command appends one row to RUN_DIR/results.tsv. ``plot_scaling.py`` draws
the figure from that table.

Simulated data
--------------
Species tree: ``ete3.Tree.populate`` with S species named Sp000, Sp001, ... (S = 5, 10, 20, 50, 50 for 10, 50, 200,
1000, 2000 tips), random branch lengths. Each gene tree has exactly the requested number of
tips and is grown down the species tree: a lineage carrying more genes than its species
subtree has leaves duplicates (with probability 1/2 at every node until it fits); a lineage
with fewer genes loses whole sub-lineages. Branch lengths are uniform in [0.01, 0.3],
supports uniform integers in [50, 100]. Clades for OrthoFilter_Mono are the species groups
under the grandchildren of the species-tree root. Ortho_Retriever gets random gene lengths,
HaploFinder a GFF/lens pair for two sister species (genes in tree order on five
chromosomes), Hybrid_Tracer random 300-bp alignments (HyDe runs on them; its time is
included). Hybrid_Visualizer draws the unfiltered hyde_out.txt, since HyDe finds no
significant test in random sequences.
"""

import argparse
import fcntl
import os
import random
import re
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

SPECIES_FOR_TIPS = {10: 5, 50: 10, 200: 20, 1000: 50, 2000: 50}
COLUMNS = ["command", "variant", "n_trees", "tips", "n_species", "threads", "wall_s", "max_rss_mb", "exit_code",
           "status", "cpus", "load1_before", "load1_after"]


# ---------------------------------------------------------------- simulation

def species_tree(n_species, rng):
    from ete3 import Tree
    random.seed(rng.random())
    t = Tree()
    t.populate(n_species, names_library=[f"Sp{i:03d}" for i in range(n_species)], random_branches=True)
    return t


def _split(k, share, rng):
    k1 = int(round(k * share + rng.uniform(-0.5, 0.5)))
    return max(0, min(k, k1))


def grow(sp_node, k, rng, names, leaf_counts):
    """Newick string of a gene subtree with exactly k >= 1 tips for a lineage entering ``sp_node``."""
    if k >= 2 and (sp_node.is_leaf() or (k > leaf_counts[sp_node] and rng.random() < 0.5)):
        k1 = max(1, min(k - 1, int(round(k * rng.uniform(0.3, 0.7)))))
        a, b = grow(sp_node, k1, rng, names, leaf_counts), grow(sp_node, k - k1, rng, names, leaf_counts)
        return f"({a},{b}){rng.randint(50, 100)}:{rng.uniform(0.01, 0.3):.4f}"
    if sp_node.is_leaf():
        names.append(f"{sp_node.name}_{len(names)}")
        return f"{names[-1]}:{rng.uniform(0.01, 0.3):.4f}"
    c1, c2 = sp_node.children
    k1 = _split(k, leaf_counts[c1] / leaf_counts[sp_node], rng)
    if k1 == 0:
        return grow(c2, k, rng, names, leaf_counts)
    if k1 == k:
        return grow(c1, k, rng, names, leaf_counts)
    a, b = grow(c1, k1, rng, names, leaf_counts), grow(c2, k - k1, rng, names, leaf_counts)
    return f"({a},{b}){rng.randint(50, 100)}:{rng.uniform(0.01, 0.3):.4f}"


def simulate_cell(data_dir, n_trees, tips, seed):
    rng = random.Random(seed)
    n_species = SPECIES_FOR_TIPS[tips]
    os.makedirs(os.path.join(data_dir, "trees"))
    os.makedirs(os.path.join(data_dir, "aln"))
    sp = species_tree(n_species, rng)
    leaf_counts = {n: len(n) for n in sp.traverse()}
    with open(os.path.join(data_dir, "sptree.nwk"), "w") as fh:
        fh.write(sp.write(format=1) + "\n")
    clade = {}
    groups = [g for c in sp.children for g in (c.children or [c])]
    for i, g in enumerate(groups):
        for leaf in g.get_leaf_names():
            clade[leaf] = f"C{i}"
    sisters = next(n for n in sp.traverse("postorder") if not n.is_leaf() and all(c.is_leaf() for c in n.children))
    sp_a, sp_b = (c.name for c in sisters.children)

    gf, aln_list, imap, taxa, lengths = [], [], [], [], []
    gff = {sp_a: [], sp_b: []}
    for t in range(n_trees):
        names = []
        nwk = grow(sp, tips, rng, names, leaf_counts)
        names = [f"{n.split('_')[0]}_t{t}g{n.split('_')[1]}" for n in names]
        it = iter(names)
        nwk = re.sub(r"Sp\d{3}_\d+", lambda _m: next(it), nwk)  # noqa: B023 (called at once, in this iteration)
        tree_id = f"OG{t:04d}"
        path = os.path.join(data_dir, "trees", f"{tree_id}.nwk")
        with open(path, "w") as fh:
            fh.write(nwk + ";\n")
        gf.append(f"{tree_id}\t{path}")
        aln = os.path.join(data_dir, "aln", f"{tree_id}.fa")
        with open(aln, "w") as fh:
            for g in names:
                fh.write(f">{g}\n{''.join(rng.choice('ACGT') for _ in range(300))}\n")
        aln_list.append(f"{tree_id}\t{aln}")
        for g in names:
            species = g.split("_")[0]
            imap.append(f"{g}\t{species}")
            taxa.append(f"{g}\t{clade[species]}")
            lengths.append(f"{g}\t{rng.randint(100, 3000)}")
            if species in gff:
                gff[species].append(g)
    write = lambda name, rows: open(os.path.join(data_dir, name), "w").write("\n".join(rows) + "\n")  # noqa: E731
    write("gf.txt", gf)
    write("aln.txt", aln_list)
    write("imap.txt", imap)
    write("taxa.txt", taxa)
    write("lengths.txt", lengths)
    for species, genes in gff.items():
        per_chr = max(1, -(-len(genes) // 5))
        rows, lens = [], {}
        for i, g in enumerate(genes):
            chrom, order = f"chr{i // per_chr + 1:02d}", i % per_chr + 1
            rows.append(f"{chrom}\t{g}\t{order * 1000}\t{order * 1000 + 500}\t+\t{order}")
            lens[chrom] = order
        write(f"{species}.gff", rows)
        write(f"{species}.lens", [f"{c}\t{n}" for c, n in lens.items()])
    with open(os.path.join(data_dir, "meta.txt"), "w") as fh:
        fh.write(f"species_a\t{sp_a}\nspecies_b\t{sp_b}\nn_species\t{n_species}\n")
    return n_species, sp_a, sp_b


# ---------------------------------------------------------------- commands

def command_groups(d, o, sp_a, sp_b):
    """Independent groups of commands; the commands of a group run in this order (later ones read earlier outputs)."""
    gf, imap, sp = f"{d}/gf.txt", f"{d}/imap.txt", f"{d}/sptree.nwk"
    return {
        "tree_tools": [
            ("PhyloTree_CollapseExpand", "", ["--input_GF_list", gf, "--support_value", "70",
                                              "--output_dir", f"{o}/collapse"]),
            ("PhyloSupport_Scaler", "", ["--input_GF_list", gf, "--scale_to", "1", "--output_dir", f"{o}/scaler"]),
            ("BranchLength_NumericConverter", "", ["--input_GF_list", gf, "--output_dir", f"{o}/converter"]),
            ("Tree_Comparator", "mode1", ["--mode", "1", "--input_GF_list", gf, "--input_imap", imap,
                                          "--output_dir", f"{o}/cluster1"]),
            ("Tree_Comparator", "mode2", ["--mode", "2", "--input_GF_list", gf, "--input_imap", imap,
                                          "--input_sps_tree", sp, "--output_dir", f"{o}/cluster2"]),
            ("OrthoFilter_LB", "", ["--input_GF_list", gf, "--input_imap", imap, "--output_dir", f"{o}/lb"]),
            ("OrthoFilter_Mono", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_taxa", f"{d}/taxa.txt",
                                      "--input_sps_tree", sp, "--output_dir", f"{o}/mono"]),
            ("TreeTopology_Summarizer", "", ["--input_GF_list", gf, "--input_imap", imap,
                                             "--output_dir", f"{o}/topology"]),
            ("Ortho_Retriever", "", ["--input_GF_list", gf, "--input_imap", imap,
                                     "--input_gene_length", f"{d}/lengths.txt", "--output_dir", f"{o}/ortho"]),
        ],
        "rooter": [
            ("Phylo_Rooter", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                  "--threads", "1", "--output_dir", f"{o}/rooter"]),
        ],
        "tree_visualizer": [
            ("Tree_Visualizer", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                     "--visual_gd", "--output_dir", f"{o}/tree_vis"]),
        ],
        "gd": [
            ("GD_Detector", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                 "--threads", "1", "--output_dir", f"{o}/gd"]),
            ("GD_Visualizer", "", ["--input_sps_tree", f"{o}/gd/numed_sptree.nwk", "--gd_result",
                                   f"{o}/gd/gd_result_relaxed.txt", "--input_imap", imap,
                                   "--output_dir", f"{o}/gd_vis"]),
            ("GD_Loss_Tracker", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                     "--output_dir", f"{o}/loss"]),
            ("GD_Loss_Visualizer", "", ["--gd_loss_result", f"{o}/loss/gd_loss.csv", "--input_sps_tree",
                                        f"{o}/loss/numed_sptree.nwk", "--output_dir", f"{o}/loss_vis"]),
        ],
        "hybrid": [
            ("Hybrid_Tracer", "", ["--input_GF_list", gf, "--input_Seq_GF_list", f"{d}/aln.txt",
                                   "--input_sps_tree", sp, "--input_imap", imap, "--output_dir", f"{o}/hyb"]),
            ("Hybrid_Visualizer", "", ["--hyde_out", f"{o}/hyb/hyde_out.txt", "--input_sps_tree", sp,
                                       "--output_dir", f"{o}/hyb_vis"]),
        ],
        "haplofinder": [
            ("HaploFinder", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                 "--species_a", sp_a, "--species_b", sp_b,
                                 "--species_a_gff", f"{d}/{sp_a}.gff", "--species_b_gff", f"{d}/{sp_b}.gff",
                                 "--species_a_lens", f"{d}/{sp_a}.lens", "--species_b_lens", f"{d}/{sp_b}.lens",
                                 "--output_dir", f"{o}/haplo"]),
        ],
    }


def threaded_groups(d, o):
    gf, imap, sp = f"{d}/gf.txt", f"{d}/imap.txt", f"{d}/sptree.nwk"
    return {
        "rooter8": [("Phylo_Rooter", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                          "--threads", "8", "--output_dir", f"{o}/rooter8"])],
        "gd8": [("GD_Detector", "", ["--input_GF_list", gf, "--input_imap", imap, "--input_sps_tree", sp,
                                     "--threads", "8", "--output_dir", f"{o}/gd8"])],
    }


# ---------------------------------------------------------------- running

def parse_time_v(text):
    wall = rss = None
    m = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", text)
    if m:
        parts = [float(p) for p in m.group(1).split(":")]
        wall = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
    m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    if m:
        rss = int(m.group(1)) / 1024
    return wall, rss


def append_row(path, row):
    with open(path, "a") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
        fcntl.flock(fh, fcntl.LOCK_UN)


def run_group(args, cell, group, commands, cpus, threads):
    n_trees, tips, n_species = cell
    log_dir = os.path.join(args.workdir, "logs", f"t{n_trees}_n{tips}")
    os.makedirs(log_dir, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               QT_QPA_PLATFORM="offscreen", MPLBACKEND="Agg", PYTHONHASHSEED="0",
               PYTHONPATH=args.repo, MPLCONFIGDIR=os.path.join(args.workdir, "mplcache", f"{n_trees}_{tips}_{group}"))
    for command, variant, cli in commands:
        tag = f"{group}_{command}{'_' + variant if variant else ''}"
        time_file = os.path.join(log_dir, f"{tag}.time")
        load_before = os.getloadavg()[0]
        with open(os.path.join(log_dir, f"{tag}.out"), "w") as out:
            # own session, so that a run over the time limit is stopped with all its worker processes
            proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", time_file, "taskset", "-c", cpus, args.python,
                                     "-m", "phylotracer.Phylo_Tracer", command, *cli],
                                    cwd=os.path.join(args.workdir, "run", f"t{n_trees}_n{tips}"), env=env,
                                    stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                code = proc.wait(timeout=args.timeout)
                status = "ok" if code == 0 else "failed"
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
                code, status = "NA", "timeout"
        wall, rss = parse_time_v(open(time_file).read()) if os.path.exists(time_file) else (None, None)
        if status == "timeout":
            wall = args.timeout
        append_row(args.results, dict(
            command=command, variant=variant or "-", n_trees=n_trees, tips=tips, n_species=n_species, threads=threads,
            wall_s=f"{wall:.2f}" if wall is not None else "NA", max_rss_mb=f"{rss:.1f}" if rss is not None else "NA",
            exit_code=code, status=status, cpus=cpus, load1_before=f"{load_before:.1f}",
            load1_after=f"{os.getloadavg()[0]:.1f}"))
        if status != "ok":
            break  # later commands of the group read this one's output


def expand_cpus(spec):
    cpus = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        cpus += list(range(int(a), int(b or a) + 1))
    return cpus


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--workdir", required=True)
    p.add_argument("--repo", default=os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
    p.add_argument("--python", default=sys.executable)
    p.add_argument("--trees", type=int, nargs="+", default=[10, 50, 100, 200])
    p.add_argument("--tips", type=int, nargs="+", default=[10, 50, 200, 1000, 2000])
    p.add_argument("--cpus", default="0-39", help="CPUs for single-thread runs, one per concurrent job")
    p.add_argument("--cpus8", default="48-111", help="CPUs for the 8-thread runs, 8 per concurrent job")
    p.add_argument("--timeout", type=int, default=10800, help="seconds per command (default 3 h)")
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    if max(args.trees) > 200:
        p.error("at most 200 trees per data set")
    if os.path.exists(os.path.join(args.workdir, "results.tsv")):
        p.error(f"{args.workdir} holds an earlier run")
    args.workdir = os.path.abspath(args.workdir)
    args.results = os.path.join(args.workdir, "results.tsv")
    os.makedirs(args.workdir, exist_ok=True)
    with open(args.results, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")

    cells = [(k, n) for k in args.trees for n in args.tips]
    data = {}

    def make(cell):
        k, n = cell
        d = os.path.join(args.workdir, "data", f"t{k}_n{n}")
        shutil.rmtree(d, ignore_errors=True)
        n_species, sp_a, sp_b = simulate_cell(d, k, n, args.seed * 100003 + k * 10007 + n)
        os.makedirs(os.path.join(args.workdir, "run", f"t{k}_n{n}"), exist_ok=True)
        data[cell] = (d, n_species, sp_a, sp_b)

    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(make, cells))
    print(f"simulated {len(cells)} data sets", flush=True)

    jobs1, jobs8 = [], []
    for cell in cells:
        d, n_species, sp_a, sp_b = data[cell]
        o = os.path.join(args.workdir, "run", f"t{cell[0]}_n{cell[1]}")
        for group, commands in command_groups(d, o, sp_a, sp_b).items():
            jobs1.append(((cell[0], cell[1], n_species), group, commands))
        for group, commands in threaded_groups(d, o).items():
            jobs8.append(((cell[0], cell[1], n_species), group, commands))
    # largest data sets first so that the longest jobs start early
    jobs1.sort(key=lambda j: -j[0][0] * j[0][1])
    jobs8.sort(key=lambda j: -j[0][0] * j[0][1])

    def pool_run(jobs, slots, threads):
        free = list(slots)

        def work(job):
            cpus = free.pop()
            try:
                run_group(args, *job, cpus, threads)
            finally:
                free.append(cpus)

        with ThreadPoolExecutor(max_workers=len(slots)) as pool:
            list(pool.map(work, jobs))

    single = [str(c) for c in expand_cpus(args.cpus)]
    eight = expand_cpus(args.cpus8)
    blocks = [",".join(str(c) for c in eight[i:i + 8]) for i in range(0, len(eight) - 7, 8)]
    with ThreadPoolExecutor(max_workers=2) as both:
        f1 = both.submit(pool_run, jobs1, single, 1)
        f8 = both.submit(pool_run, jobs8, blocks, 8)
        f1.result()
        f8.result()
    print("done", flush=True)


if __name__ == "__main__":
    main()
