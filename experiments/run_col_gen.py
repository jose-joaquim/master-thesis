#!/usr/bin/env python3
"""Compare exact (mdvrbsp_col_gen) and BRKGA (mdvrbsp_col_gen_brkga) pricing.

Builds both binaries, runs them on the selected instances and appends one row
per run to results/col_gen/results.csv (read it with pl.read_csv). Each run
executes in its own directory, where its stdout and stderr are kept.

Example:
    python3 experiments/run_col_gen.py --sets du --sizes 8 16 --seeds 1 2 3
"""

import argparse
import csv
import re
import subprocess
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
BUILD = REPO / "build" / "release"
PROGRAMS = {  # algorithm -> (binary, objective file it writes)
    "exact": ("mdvrbsp_col_gen", "obj"),
    "brkga": ("mdvrbsp_col_gen_brkga", "brkga_obj"),
}
FIELDS = ["algorithm", "instance", "set", "n_links", "seed", "status",
          "colgen_status", "master_status", "objective", "lp_bound",
          "iterations", "columns_added", "wall_time_s"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sets", nargs="+", default=["du", "dr"])
    p.add_argument("--sizes", nargs="+", type=int, default=[8, 16, 32])
    p.add_argument("--ids", nargs="+", type=int,
                   help="instance indices, e.g. --ids 1 2 3 (default: all)")
    p.add_argument("--seeds", nargs="+", type=int, default=[1])
    p.add_argument("--brkga-args", action="append", default=[], metavar="FLAG",
                   help="extra BRKGA flag, e.g. --brkga-args=--pricing_threads=4")
    p.add_argument("--time-limit", type=float,
                   help="--time_limit of both programs: seconds for the pricing loop")
    p.add_argument("--final-time-limit", type=float,
                   help="--final_time_limit of both programs: seconds for the final master")
    p.add_argument("--timeout", type=float, default=3600,
                   help="seconds per run before the process is killed; keep it above "
                        "--time-limit + --final-time-limit")
    p.add_argument("--out-dir", type=Path, default=REPO / "results" / "col_gen")
    return p.parse_args()


def build():
    subprocess.run(["cmake", "--preset", "release"], cwd=REPO, check=True)
    binaries = [binary for binary, _ in PROGRAMS.values()]
    subprocess.run(["cmake", "--build", BUILD, "--target", *binaries],
                   cwd=REPO, check=True)


def run(algorithm, instance, seed, extra, run_dir, timeout):
    binary, obj_file = PROGRAMS[algorithm]
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / obj_file).unlink(missing_ok=True)  # the programs append to it

    start = time.perf_counter()
    try:
        proc = subprocess.run([BUILD / binary, f"--seed={seed}", *extra, instance],
                              cwd=run_dir, capture_output=True, text=True,
                              timeout=timeout)
        out, err, status = proc.stdout, proc.stderr, "ok"
        # Gurobi errors are caught and printed; the exit code stays 0.
        if proc.returncode != 0 or "Error code =" in out or "Exception" in out:
            status = "error"
    except subprocess.TimeoutExpired:
        out, err, status = "", "", "timeout"
    wall = time.perf_counter() - start

    (run_dir / "stdout.txt").write_text(out)
    (run_dir / "stderr.txt").write_text(err)
    for lp in run_dir.glob("*.lp"):
        lp.unlink()

    objective = None
    if (run_dir / obj_file).exists():
        objective = float((run_dir / obj_file).read_text().split()[-1])
    elif status == "ok":
        status = "error"

    colgen = re.findall(r"column generation status: (\S+)", out)
    master = re.findall(r"final master status: (\S+)", out)
    relax = re.findall(r"relaxed master solved! objective: (\S+)", out)
    added = re.findall(r"added (\d+) column\(s\)", out)
    return {
        "status": status,
        # exact pricing could not repair a slot that only passed Gurobi's
        # tolerances, so "converged" is not proven
        "colgen_status": ("unproven" if "column check: unrepairable" in out
                          else colgen[-1] if colgen else None),
        "master_status": master[-1] if master else None,
        "objective": objective,
        "lp_bound": float(relax[-1]) if relax else None,
        "iterations": len(relax),
        "columns_added": sum(map(int, added)),
        "wall_time_s": round(wall, 3),
    }


def main():
    args = parse_args()
    build()
    limits = []
    if args.time_limit is not None:
        limits.append(f"--time_limit={args.time_limit}")
    if args.final_time_limit is not None:
        limits.append(f"--final_time_limit={args.final_time_limit}")

    instances = sorted(
        path
        for s in args.sets
        for n in args.sizes
        for path in (REPO / "instances" / s / f"U_{n}").glob(f"MD-VRBSP_U_{n}_*.json")
        if args.ids is None or int(path.stem.rsplit("_", 1)[1]) in args.ids
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.out_dir / "results.csv"
    new_file = not csv_path.exists()
    with csv_path.open("a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        if new_file:
            writer.writeheader()

        for instance in instances:
            set_name = instance.parent.parent.name
            n_links = int(instance.parent.name.removeprefix("U_"))
            # exact pricing is deterministic: one run with the first seed
            for algorithm, seeds, extra in [("exact", args.seeds[:1], limits),
                                            ("brkga", args.seeds,
                                             limits + args.brkga_args)]:
                for seed in seeds:
                    run_dir = (args.out_dir / "runs" / algorithm /
                               f"{set_name}_{instance.stem}_seed{seed}")
                    row = {"algorithm": algorithm, "instance": instance.name,
                           "set": set_name, "n_links": n_links, "seed": seed}
                    row |= run(algorithm, instance, seed, extra, run_dir,
                               args.timeout)
                    print(row, flush=True)
                    writer.writerow(row)
                    f.flush()  # keep finished runs if interrupted


if __name__ == "__main__":
    main()
