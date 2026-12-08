#!/usr/bin/env python3
"""
Calibrate PanSim `infectionCoefficient` (-k) to emergent naive WT R0 (target median 2.5,
plausible range 2.0-3.3) under the grounded disease model, for both homogeneous (sheddingShape=0)
and grounded overdispersed (sheddingShape=0.30) transmission.

Usage:
    python3 scripts/disease_sensitivity/run_r0_calibration.py <panSim-binary> --out-dir <dir> [--reps 5]
"""

import argparse
import csv
import json
import tempfile
from pathlib import Path

from common import (
    analyze_trace_file,
    dict_to_cli,
    load_grounded_args,
    make_seed_closure,
    run_pansim_cmd,
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("--repo-root", default=".")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--k-grid", default="0.00050,0.00065,0.00080,0.00095,0.00110,0.00130,0.00155")
    args = ap.parse_args()

    repo_root = Path(args.repo_root).resolve()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    gargs = load_grounded_args(repo_root)
    k_vals = [float(x) for x in args.k_grid.split(",")]

    results = []
    with tempfile.TemporaryDirectory(prefix="r0_cal_") as td:
        td_path = Path(td)
        cpath = td_path / "seed_wt.json"
        # Seed ~250 index cases on Day 0 (0.14% of ~178,746 agents) so naive pool is >99% intact during Gen 1
        make_seed_closure(cpath, variant_idx=0, day=0, fraction=0.0014)

        for shed in (0.0, 0.30):
            base_cli = dict_to_cli(gargs["cli_args"], {"sheddingShape": str(shed)})
            for kval in k_vals:
                for rep in range(args.reps):
                    tpath = td_path / f"trace_s{shed}_k{kval}_r{rep}.tsv"
                    cli = [
                        "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
                        "-a", str(repo_root / "inputRealExample/agents1.json"),
                        "-l", str(repo_root / "inputRealExample/locations0.json"),
                        "--progression", str(repo_root / "inputConfigFiles/progressions_grounded/transition_config.json"),
                        "--parameters", str(repo_root / "inputConfigFiles/parameters_grounded.json"),
                        "--otherDisease", "0",
                        "--quarantinePolicy", "0",
                        "--immunizationStart", "9999",
                        "--startDate", "267",
                        "--diags", "0",
                        "-w", "5",
                        "--seed", str(5000 + rep * 97 + int(kval * 1e6)),
                        "-k", f"{kval:.6f}",
                        "--closures", str(cpath),
                        "--infectionTrace", str(tpath),
                    ] + base_cli
                    run_pansim_cmd(args.binary, repo_root, cli)
                    m = analyze_trace_file(tpath, early_day_cutoff=10)
                    row = {"sheddingShape": shed, "k": kval, "rep": rep, **m}
                    results.append(row)
                    print(
                        f"shed={shed:.2f} k={kval:.5f} rep={rep}: "
                        f"R0_idx={m['r0_index']:.3f} R_early={m['r_early']:.3f} "
                        f"k_ml={m['k_ml_early']:.3f} gen={m['gen_mean']:.2f}d ser={m['ser_mean']:.2f}d "
                        f"presympt={m['presympt_share']:.3f}",
                        flush=True,
                    )

    csv_path = out_dir / "r0_calibration.csv"
    if results:
        with open(csv_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
            w.writeheader()
            w.writerows(results)
    with open(out_dir / "r0_calibration.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {len(results)} rows to {csv_path}")


if __name__ == "__main__":
    main()
