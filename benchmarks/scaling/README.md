# Runtime and peak memory

Use `run_scaling.py` to measure a local checkout of PhyloTracer on synthetic
gene trees. The runner uses Linux `taskset` and GNU `time`. Install the
visualization dependencies and choose two disjoint CPU sets inside your
allocation. The second set needs at least eight logical CPUs.

For example, on a host allocated CPUs 0–15, use a new work directory.

```bash
git rev-parse HEAD
python benchmarks/scaling/run_scaling.py --workdir scaling-run \
  --trees 10 --tips 50 200 --cpus 0-7 --cpus8 8-15 --seed 1
python benchmarks/scaling/plot_scaling.py scaling-run/results.tsv scaling-run/scaling
```

Each row of `results.tsv` describes one command, input size, thread count
and completion status. Check failures and timeouts before interpreting the plots.
The example writes `scaling_time.png` and `scaling_time.svg` for wall time,
plus `scaling_memory.png` and `scaling_memory.svg` for peak resident memory.
Both measures describe the current machine and workload. Retain the command,
commit, environment, processor model and concurrent system load with the results.
