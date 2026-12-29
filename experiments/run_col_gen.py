#!/usr/bin/env python3
"""Compare the WLS-BD (MD-VRBSP) algorithms:

  exact  column generation with exact Gurobi pricing (mdvrbsp_col_gen)
  brkga  column generation with BRKGA pricing (mdvrbsp_col_gen_brkga)
  ip     compact MILP F1/F2 solved by Gurobi (mdvrbsp_ip)

Builds the selected binaries and runs them on the selected instances. Every
program appends one CSV row with a header to `result.csv` in its run
directory (flag --result_file); the script reads that row with Polars and
appends it, with the run's metadata, to <out-dir>/results.csv (read it with
pl.read_csv). Columns that don't apply to an algorithm are left empty. Each
run directory also keeps the program's stdout (Gurobi log) and stderr (absl
log).

Runs stop only through the programs' own limit, --time-limit, passed to all
of them as --time_limit: the whole run for exact and brkga (pricing loop plus
final master), Gurobi's solve for ip (the model build is not included).

Example:
    python3 experiments/run_col_gen.py --sets du --sizes 8 16 --seeds 1 2 3
    python3 experiments/run_col_gen.py --algorithms ip --time-limit 600
"""

import argparse
import subprocess
import time
from pathlib import Path

import polars as pl

REPO = Path(__file__).resolve().parent.parent
BUILD = REPO / "build" / "release"
BINARIES = {
    "exact": "mdvrbsp_col_gen",
    "brkga": "mdvrbsp_col_gen_brkga",
    "ip": "mdvrbsp_ip",
}
RESULT_FILE = "result.csv"  # passed to every program as --result_file
FIELDS = ["algorithm", "instance", "set", "n_links", "seed", "status",
          "colgen_status", "master_status", "objective", "lp_bound",
          "iterations", "columns_added", "links_dropped", "loop_time_s",
          "final_time_s", "ch_slots", "mip_bound", "mip_gap", "num_vars",
          "num_constrs", "num_nz", "nodes", "build_time_s", "solve_time_s",
          "sinr_violations", "wall_time_s"]
# columns copied from each program's result row (program name -> FIELDS name)
COPIED = {
    "exact": {c: c for c in ["colgen_status", "master_status", "objective",
                             "lp_bound", "iterations", "columns_added",
                             "links_dropped", "loop_time_s", "final_time_s"]},
    "ip": {"status": "master_status", "objective": "objective",
           "bound": "mip_bound", "gap": "mip_gap", "ch_slots": "ch_slots",
           "num_vars": "num_vars", "num_constrs": "num_constrs",
           "num_nz": "num_nz", "nodes": "nodes", "build_time_s": "build_time_s",
           "solve_time_s": "solve_time_s", "sinr_violations": "sinr_violations"},
}
COPIED["brkga"] = COPIED["exact"]
# mdvrbsp_ip writes -1 for "no value" in these columns
IP_MISSING_IF_NEGATIVE = ["objective", "mip_bound", "mip_gap", "sinr_violations"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--algorithms", nargs="+", choices=list(BINARIES),
                   default=["exact", "brkga"])
    p.add_argument("--sets", nargs="+", default=["du", "dr"])
    p.add_argument("--sizes", nargs="+", type=int, default=[8, 16, 32])
    p.add_argument("--ids", nargs="+", type=int,
                   help="instance indices, e.g. --ids 1 2 3 (default: all)")
    p.add_argument("--seeds", nargs="+", type=int, default=[1],
                   help="BRKGA runs once per seed; exact and ip use the first one")
    p.add_argument("--brkga-args", action="append", default=[], metavar="FLAG",
                   help="extra BRKGA flag, e.g. --brkga-args=--pricing_threads=4")
    p.add_argument("--time-limit", type=float,
                   help="--time_limit of every program, in seconds (without it, "
                        "exact and brkga have no limit and ip uses 3600)")
    p.add_argument("--ip-args", action="append", default=[], metavar="FLAG",
                   help="extra ip flag, e.g. --ip-args=--pairwise=false")
    p.add_argument("--out-dir", type=Path, default=REPO / "results" / "col_gen")
    return p.parse_args()


def build(algorithms):
    subprocess.run(["cmake", "--preset", "release"], cwd=REPO, check=True)
    binaries = [BINARIES[a] for a in algorithms]
    subprocess.run(["cmake", "--build", BUILD, "--target", *binaries],
                   cwd=REPO, check=True)


def run(algorithm, instance, seed, extra, run_dir):
    """Runs one program and returns its row for results.csv (minus metadata)."""
    run_dir.mkdir(parents=True, exist_ok=True)
    result_path = run_dir / RESULT_FILE
    result_path.unlink(missing_ok=True)  # the programs append to it

    start = time.perf_counter()
    proc = subprocess.run([BUILD / BINARIES[algorithm], f"--seed={seed}",
                           f"--result_file={RESULT_FILE}", *extra, instance],
                          cwd=run_dir, capture_output=True, text=True)
    wall = round(time.perf_counter() - start, 3)
    (run_dir / "stdout.txt").write_text(proc.stdout)
    (run_dir / "stderr.txt").write_text(proc.stderr)

    row = {"status": "ok", "wall_time_s": wall}
    if proc.returncode != 0 or not result_path.exists():
        row["status"] = "error"
        return row

    result = pl.read_csv(result_path).row(-1, named=True)
    for source, target in COPIED[algorithm].items():
        row[target] = result[source]
    if algorithm == "ip":
        for column in IP_MISSING_IF_NEGATIVE:
            if row[column] is not None and row[column] < 0:
                row[column] = None
    return row


def append_row(csv_path, row):
    """Appends one row to results.csv, writing the header if the file is new."""
    frame = pl.DataFrame({field: [row.get(field)] for field in FIELDS})
    new_file = not csv_path.exists()
    with csv_path.open("a") as f:
        frame.write_csv(f, include_header=new_file)


def main():
    args = parse_args()
    build(args.algorithms)

    limits = [] if args.time_limit is None else [f"--time_limit={args.time_limit}"]

    # exact pricing and the ip are deterministic for a given seed: one run
    # with the first seed
    plan = {
        "exact": (args.seeds[:1], limits),
        "brkga": (args.seeds, limits + args.brkga_args),
        "ip": (args.seeds[:1], limits + args.ip_args),
    }

    instances = sorted(
        path
        for s in args.sets
        for n in args.sizes
        for path in (REPO / "instances" / s / f"U_{n}").glob(f"MD-VRBSP_U_{n}_*.json")
        if args.ids is None or int(path.stem.rsplit("_", 1)[1]) in args.ids
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.out_dir / "results.csv"
    for instance in instances:
        set_name = instance.parent.parent.name
        n_links = int(instance.parent.name.removeprefix("U_"))
        for algorithm in args.algorithms:
            seeds, extra = plan[algorithm]
            for seed in seeds:
                run_dir = (args.out_dir / "runs" / algorithm /
                           f"{set_name}_{instance.stem}_seed{seed}")
                row = {"algorithm": algorithm, "instance": instance.name,
                       "set": set_name, "n_links": n_links, "seed": seed}
                row |= run(algorithm, instance, seed, extra, run_dir)
                print(row, flush=True)
                append_row(csv_path, row)  # keeps finished runs if interrupted


if __name__ == "__main__":
    main()
