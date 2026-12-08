#!/usr/bin/env python3
"""
Sharded GPU-parallel runner for:
  1. `--mode oat`: One-at-a-Time (OAT) sensitivity sweep across 14 literature-grounded disease
     parameters over the 102-week Hungarian multi-wave scenario (2020-09-23 to 2022-09).
  2. `--mode lhs`: Latin Hypercube global uncertainty propagation (N=96 joint prior draws)
     across continuous uncertain disease parameters for PRCC & predictive uncertainty envelopes.
  3. `--mode benchmark`: Multi-replicate Hungarian 2020-2022 benchmark comparing legacy `main`
     parameters, pure literature-grounded priors, and lightly calibrated grounded priors.

Supports `--shard idx/total` (0-indexed) for parallel Slurm GPU job arrays.
"""

import argparse
import csv
import json
import math
import random
import shutil
import tempfile
from pathlib import Path

from common import (
    dict_to_cli,
    extract_daily_series,
    load_grounded_args,
    parse_pansim_stdout,
    run_pansim_cmd,
    summarize_series,
)


def scale_csv_vec(vec_str: str, factor: float, lo: float = 0.0, hi: float = 1e9) -> str:
    vals = [float(x) for x in vec_str.split(",")]
    return ",".join(f"{min(hi, max(lo, v * factor)):.5f}" for v in vals)


def make_perturbed_parameters(base_params_path: Path, out_path: Path, child_susc: float):
    with open(base_params_path) as f:
        doc = json.load(f)
    for entry in doc["age"]:
        if entry["from"] == 0 and entry["to"] == 15:
            entry["susceptibility"] = child_susc
    with open(out_path, "w") as f:
        json.dump(doc, f, indent=2)


def make_perturbed_progressions(base_dir: Path, out_dir: Path, i2_inf: float = None, omicron_ward_mult: float = 1.0):
    out_dir.mkdir(parents=True, exist_ok=True)
    for p in base_dir.iterdir():
        if not p.name.endswith(".json"):
            continue
        with open(p) as f:
            doc = json.load(f)
        if p.name == "transition_config.json" and i2_inf is not None:
            for st in doc["states"]:
                if st["stateName"] == "I2":
                    st["infectious"] = i2_inf
        elif p.name.startswith("transition_illness") and abs(omicron_ward_mult - 1.0) > 1e-6:
            for st in doc["states"]:
                if st["stateName"] == "I5_h":
                    # Strains 3..6 are BA.1, BA.2, BA.5, XBB/JN.1
                    for idx in range(3, len(st["avgLength"])):
                        st["avgLength"][idx] = round(st["avgLength"][idx] * omicron_ward_mult, 3)
        with open(out_dir / p.name, "w") as f:
            json.dump(doc, f)


def build_hu_base_cmd(repo_root: Path, prog_cfg: Path, param_cfg: Path, closure_cfg: Path,
                      cli_overrides: dict, gargs: dict, k_val: float, weeks: int, seed: int,
                      quarantine_policy: int = 3) -> list:
    cli_args = dict_to_cli(gargs["cli_args"], cli_overrides)
    return [
        "-r",
        "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
        "-a", str(repo_root / "inputRealExample/agents1.json"),
        "-l", str(repo_root / "inputRealExample/locations0.json"),
        "--progression", str(prog_cfg),
        "--parameters", str(param_cfg),
        "--closures", str(closure_cfg),
        "--startDate", "267",
        "--startDay", "2",
        "--quarantinePolicy", str(quarantine_policy),
        "--diags", "0",
        "-w", str(weeks),
        "--seed", str(seed),
        "-k", f"{k_val:.6f}",
    ] + cli_args


def build_oat_tasks(base_k: float, reps: int) -> list:
    """Build all OAT arms covering the 14 uncertain parameters in COVID_PARAMETER_REVIEW.md."""
    arms = [
        ("central", "baseline", "central", {}),
        # 1. infectionCoefficient (-k spanning R0 2.0 .. 3.3)
        ("k_low", "infectionCoefficient", "low", {"k_mult": 0.82}),
        ("k_high", "infectionCoefficient", "high", {"k_mult": 1.25}),
        # 2. Overdispersion (sheddingShape)
        ("shed_010", "sheddingShape", "low_k0.10", {"cli": {"sheddingShape": "0.10"}}),
        ("shed_060", "sheddingShape", "high_k0.60", {"cli": {"sheddingShape": "0.60"}}),
        ("shed_off", "sheddingShape", "off_homog", {"cli": {"sheddingShape": "0.0"}}),
        # 3. Asymptomatic infectiousness weight I2.infectious (0.20, 0.45, 0.75)
        ("i2_020", "I2_infectious", "low_0.20", {"i2_inf": 0.20}),
        ("i2_075", "I2_infectious", "high_0.75", {"i2_inf": 0.75}),
        # 4. Child (0-14) susceptibility (0.35, 0.50, 0.75, 1.00)
        ("child_035", "childSusceptibility", "low_0.35", {"child_susc": 0.35}),
        ("child_075", "childSusceptibility", "high_0.75", {"child_susc": 0.75}),
        ("child_100", "childSusceptibility", "neutral_1.00", {"child_susc": 1.00}),
        # 5. Breakthrough infectiousness reduction VEI
        ("vei_off", "VEI", "off_0", {"cli": {"protectionTransmission": "0,0,0,0,0,0,0,0,0,0"}}),
        ("vei_low", "VEI", "low", {"cli": {"protectionTransmission": "0.20,0.05,0.20,0.05,0.25,0.05,0.30,0.20,0.30,0.20"}}),
        ("vei_high", "VEI", "high", {"cli": {"protectionTransmission": "0.75,0.35,0.75,0.35,0.75,0.35,0.75,0.55,0.75,0.55"}}),
        # 6. Variant hospitalization severity (diseaseProgressionScaling)
        ("sev_low", "variantSeverity", "low", {"cli": {"diseaseProgressionScaling": "1.0,1.35,2.0,0.70,0.65,0.75,0.75"}}),
        ("sev_high", "variantSeverity", "high", {"cli": {"diseaseProgressionScaling": "1.0,1.65,3.2,1.40,1.30,1.70,1.70"}}),
        # 7. Variant intrinsic transmissibility (infectiousnessMultiplier)
        ("varinf_low", "variantTransmissibility", "low", {"cli": {"infectiousnessMultiplier": "1.0,1.3,1.5,1.7,2.2,2.6,2.6"}}),
        ("varinf_high", "variantTransmissibility", "high", {"cli": {"infectiousnessMultiplier": "1.0,1.9,2.2,2.3,3.1,4.2,4.2"}}),
        # 8. Omicron ward length of stay (4d / 6d / 8d)
        ("olos_low", "omicronWardLOS", "low_4d", {"omicron_ward_mult": 4.0 / 6.0}),
        ("olos_high", "omicronWardLOS", "high_8d", {"omicron_ward_mult": 8.0 / 6.0}),
        # 9. Severe disease waning floor (central 0.0, test 0.25 / 0.40)
        ("floor_025", "hospProtectionFloor", "mid_0.25", {"cli": {"protectionHospitalizationFloor": "0.25"}}),
        ("floor_040", "hospProtectionFloor", "high_0.40", {"cli": {"protectionHospitalizationFloor": "0.40"}}),
        # 10. Waning rate multiplier (0.6x / 1.0x / 1.6x)
        ("wane_slow", "waningRate", "slow_0.6x", {"waning_mult": 0.6}),
        ("wane_fast", "waningRate", "fast_1.6x", {"waning_mult": 1.6}),
        # 11. VE on death given hospitalization (off vs high)
        ("deathve_00", "protectionDeathGivenHosp", "off_0.0", {"cli": {"protectionDeathGivenHosp": "0,0,0,0,0,0,0,0,0,0"}}),
        ("deathve_hi", "protectionDeathGivenHosp", "high", {"cli": {"protectionDeathGivenHosp": "0.0,0.0,0.65,0.30,0.65,0.45,0.65,0.30,0.65,0.45"}}),
        # 12. Seasonality summer floor (trunc: 0.47 / 0.58 / 0.75)
        ("seas_047", "seasonalityFloor", "strong_0.47", {"cli": {"trunc": "0.47"}}),
        ("seas_075", "seasonalityFloor", "weak_0.75", {"cli": {"trunc": "0.75"}}),
        # 13. Hungarian vaccine mix (HUN-VE 1 Table 2 shares) + 65+ VE scaling
        ("hu_vacc_mix", "vaccineProductMix", "HUN-VE_mix", {
            "cli": {
                "vaccineProductShares": "0.460,0.219,0.081,0.239",
                "vaccineProductRelVE": "1.0,1.0,0.86,0.72",
            }
        }),
        ("hu_vacc_age65", "vaccineProductMix", "HUN-VE_mix+age65_0.85", {
            "cli": {
                "vaccineProductShares": "0.460,0.219,0.081,0.239",
                "vaccineProductRelVE": "1.0,1.0,0.86,0.72",
                "veAge65Multiplier": "0.85",
            }
        }),
        # 14. Omicron symptomatic scaling sensitivity (central 1.0, sensitivity 0.85)
        ("osym_085", "omicronSymptScaling", "low_0.85", {
            "cli": {"diseaseProgressionSymptScaling": "1.0,1.0,1.0,0.85,0.85,0.85,0.85"}
        }),
        # 15. Omicron cross-protection (single-class legacy vs graded central vs high escape)
        ("xprot_single", "omicronCrossProtection", "single_class", {
            "cli": {"crossProtectionMatrix": "", "variantSimilarity": "0,0,0,1,1,1,1", "variantSimilarMultiplier": "0,0,0,0,0,0,0"}
        }),
        ("xprot_high_esc", "omicronCrossProtection", "high_escape", {
            "cli": {
                "crossProtectionMatrix":
                    "1.0,0.95,0.85,0.0,0.0,0.0,0.0,"
                    "0.95,1.0,0.88,0.0,0.0,0.0,0.0,"
                    "0.85,0.88,1.0,0.0,0.0,0.0,0.0,"
                    "0.0,0.0,0.0,1.0,0.80,0.50,0.10,"
                    "0.0,0.0,0.0,0.70,1.0,0.50,0.10,"
                    "0.0,0.0,0.0,0.50,0.50,1.0,0.15,"
                    "0.0,0.0,0.0,0.10,0.10,0.15,1.0"
            }
        }),
    ]
    tasks = []
    for arm_id, param_name, level, spec in arms:
        for rep in range(reps):
            tasks.append({
                "task_id": f"oat_{arm_id}_r{rep}",
                "arm_id": arm_id,
                "param": param_name,
                "level": level,
                "rep": rep,
                "seed": 7000 + rep * 131,
                "base_k": base_k,
                "spec": spec,
            })
    return tasks


def build_lhs_tasks(base_k: float, n_samples: int, seed: int = 202612) -> list:
    """Build Latin Hypercube samples across 10 key continuous uncertain disease parameters."""
    rng = random.Random(seed)
    # (name, lo, hi, log_scale)
    dims = [
        ("k_mult",            0.85, 1.25, True),   # spans R0 ~2.0 to 3.2
        ("shedding_shape",    0.15, 0.60, True),   # dispersion k
        ("i2_inf",            0.20, 0.70, False),  # asymptomatic relative infectiousness
        ("child_susc",        0.35, 0.75, False),  # child 0-14 susceptibility
        ("vei_scale",         0.30, 1.60, False),  # multiplier on central VEI vector
        ("sev_scale",         0.75, 1.35, True),   # multiplier on variant hosp severity
        ("var_trans_scale",   0.85, 1.20, True),   # multiplier on non-WT variant transmissibility
        ("omicron_ward_mult", 0.67, 1.33, False),  # Omicron ward LOS 4..8 d
        ("hosp_floor",        0.00, 0.40, False),  # severe-disease plateau
        ("waning_mult",       0.60, 1.60, True),   # multiplier on exponential decay rates
    ]

    # Latin Hypercube strata
    cols = {}
    for name, lo, hi, is_log in dims:
        perm = list(range(n_samples))
        rng.shuffle(perm)
        vals = []
        for idx in perm:
            u = (idx + rng.random()) / n_samples
            if is_log:
                v = math.exp(math.log(lo) + u * (math.log(hi) - math.log(lo)))
            else:
                v = lo + u * (hi - lo)
            vals.append(v)
        cols[name] = vals

    tasks = []
    for i in range(n_samples):
        p = {name: cols[name][i] for name, _, _, _ in dims}
        tasks.append({
            "task_id": f"lhs_{i:03d}",
            "sample_idx": i,
            "seed": 9000 + i * 17,
            "base_k": base_k,
            "params": p,
        })
    return tasks


def build_benchmark_tasks(base_k: float, reps: int) -> list:
    """Compare legacy baseline vs pure-literature grounded vs lightly-calibrated grounded on Hungary 2020-2022."""
    configs = [
        ("legacy_jun17", "Legacy progressions_Jun17_tune + legacy multipliers (on fixed engine)", {
            "legacy": True,
            "k": 0.00041,
        }),
        ("grounded_intrinsic", "Pure literature-grounded priors (calibrated WT k only, zero wave fitting)", {
            "legacy": False,
            "k": base_k,
            "cli": {},
        }),
        ("grounded_intrinsic_humix", "Pure literature-grounded priors + HUN-VE 1 vaccine product mix", {
            "legacy": False,
            "k": base_k,
            "cli": {
                "vaccineProductShares": "0.460,0.219,0.081,0.239",
                "vaccineProductRelVE": "1.0,1.0,0.86,0.72",
            },
        }),
        ("grounded_effective_omicron", "Grounded biology + HUN-VE mix + effective Alpha/Omicron severity/trans within literature ranges", {
            "legacy": False,
            "k": base_k,
            "cli": {
                "infectiousnessMultiplier": "1.0,1.75,1.80,2.00,2.50,3.20,3.20",
                "diseaseProgressionScaling": "1.0,1.60,2.10,0.45,0.42,0.55,0.55",
                "vaccineProductShares": "0.460,0.219,0.081,0.239",
                "vaccineProductRelVE": "1.0,1.0,0.86,0.72",
            },
        }),
    ]
    tasks = []
    for cid, desc, spec in configs:
        for rep in range(reps):
            tasks.append({
                "task_id": f"bench_{cid}_r{rep}",
                "config_id": cid,
                "description": desc,
                "rep": rep,
                "seed": 12000 + rep * 211,
                "spec": spec,
            })
    return tasks


def run_one_oat(task: dict, binary: str, repo_root: Path, gargs: dict, weeks: int, td_path: Path) -> dict:
    spec = task["spec"]
    k_val = task["base_k"] * spec.get("k_mult", 1.0)
    cli_ov = dict(spec.get("cli", {}))
    if "waning_mult" in spec:
        wm = spec["waning_mult"]
        for key in ("protectionInfectionWaning", "protectionSymptomaticWaning",
                    "protectionHospitalizationWaning", "protectionTransmissionWaning"):
            cli_ov[key] = scale_csv_vec(gargs["cli_args"][key], wm, 0.0, 0.5)
        cli_ov["sameStrainWaning"] = f"{float(gargs['cli_args']['sameStrainWaning']) * wm:.5f}"

    param_cfg = repo_root / "inputConfigFiles/parameters_grounded.json"
    if "child_susc" in spec:
        param_cfg = td_path / f"{task['task_id']}_params.json"
        make_perturbed_parameters(repo_root / "inputConfigFiles/parameters_grounded.json", param_cfg, spec["child_susc"])

    prog_cfg = repo_root / "inputConfigFiles/progressions_grounded/transition_config.json"
    if "i2_inf" in spec or "omicron_ward_mult" in spec:
        pdir = td_path / f"{task['task_id']}_prog"
        make_perturbed_progressions(
            repo_root / "inputConfigFiles/progressions_grounded",
            pdir,
            i2_inf=spec.get("i2_inf"),
            omicron_ward_mult=spec.get("omicron_ward_mult", 1.0),
        )
        prog_cfg = pdir / "transition_config.json"

    closure_cfg = repo_root / "inputConfigFiles/closureJun6_real_later3_delta_omicronBA2_earlier8.json"
    cmd_args = build_hu_base_cmd(repo_root, prog_cfg, param_cfg, closure_cfg, cli_ov, gargs, k_val, weeks, task["seed"])
    stdout = run_pansim_cmd(binary, repo_root, cmd_args)
    rows = parse_pansim_stdout(stdout)
    series = extract_daily_series(rows, scale_to_hu=True)
    summ = summarize_series(series)
    return {
        "task_id": task["task_id"],
        "arm_id": task["arm_id"],
        "param": task["param"],
        "level": task["level"],
        "rep": task["rep"],
        "k_val": k_val,
        **summ,
    }


def run_one_lhs(task: dict, binary: str, repo_root: Path, gargs: dict, weeks: int, td_path: Path) -> dict:
    p = task["params"]
    k_val = task["base_k"] * p["k_mult"]

    # Scale non-WT variant transmissibility multipliers
    base_inf = [float(x) for x in gargs["cli_args"]["infectiousnessMultiplier"].split(",")]
    inf_vec = [base_inf[0]] + [v * p["var_trans_scale"] for v in base_inf[1:]]
    # Scale non-WT variant severity multipliers
    base_sev = [float(x) for x in gargs["cli_args"]["diseaseProgressionScaling"].split(",")]
    sev_vec = [base_sev[0]] + [v * p["sev_scale"] for v in base_sev[1:]]

    cli_ov = {
        "sheddingShape": f"{p['shedding_shape']:.4f}",
        "infectiousnessMultiplier": ",".join(f"{v:.4f}" for v in inf_vec),
        "diseaseProgressionScaling": ",".join(f"{v:.4f}" for v in sev_vec),
        "protectionTransmission": scale_csv_vec(gargs["cli_args"]["protectionTransmission"], p["vei_scale"], 0.0, 0.85),
        "protectionHospitalizationFloor": f"{p['hosp_floor']:.4f}",
        "sameStrainWaning": f"{float(gargs['cli_args']['sameStrainWaning']) * p['waning_mult']:.5f}",
    }
    for key in ("protectionInfectionWaning", "protectionSymptomaticWaning",
                "protectionHospitalizationWaning", "protectionTransmissionWaning"):
        cli_ov[key] = scale_csv_vec(gargs["cli_args"][key], p["waning_mult"], 0.0, 0.5)

    param_cfg = td_path / f"{task['task_id']}_params.json"
    make_perturbed_parameters(repo_root / "inputConfigFiles/parameters_grounded.json", param_cfg, p["child_susc"])

    pdir = td_path / f"{task['task_id']}_prog"
    make_perturbed_progressions(
        repo_root / "inputConfigFiles/progressions_grounded",
        pdir,
        i2_inf=p["i2_inf"],
        omicron_ward_mult=p["omicron_ward_mult"],
    )
    prog_cfg = pdir / "transition_config.json"

    closure_cfg = repo_root / "inputConfigFiles/closureJun6_real_later3_delta_omicronBA2_earlier8.json"
    cmd_args = build_hu_base_cmd(repo_root, prog_cfg, param_cfg, closure_cfg, cli_ov, gargs, k_val, weeks, task["seed"])
    stdout = run_pansim_cmd(binary, repo_root, cmd_args)
    rows = parse_pansim_stdout(stdout)
    series = extract_daily_series(rows, scale_to_hu=True)
    summ = summarize_series(series)
    return {
        "task_id": task["task_id"],
        "sample_idx": task["sample_idx"],
        **p,
        **summ,
    }


def run_one_benchmark(task: dict, binary: str, repo_root: Path, gargs: dict, weeks: int, out_dir: Path) -> dict:
    spec = task["spec"]
    closure_cfg = repo_root / "inputConfigFiles/closureJun6_real_later3_delta_omicronBA2_earlier8.json"
    if spec.get("legacy"):
        cmd_args = [
            "-r",
            "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
            "-a", str(repo_root / "inputRealExample/agents1.json"),
            "-l", str(repo_root / "inputRealExample/locations0.json"),
            "--progression", str(repo_root / "inputConfigFiles/progressions_Jun17_tune/transition_config.json"),
            "--parameters", str(repo_root / "inputConfigFiles/parameters.json"),
            "--closures", str(closure_cfg),
            "--startDate", "267",
            "--startDay", "2",
            "--quarantinePolicy", "3",
            "--diags", "0",
            "-w", str(weeks),
            "--seed", str(task["seed"]),
            "-k", f"{spec['k']:.6f}",
            "--infectiousnessMultiplier", "0.98,1.85,2.05,2.58,4.32,6.8,6.8",
            "--diseaseProgressionScaling", "0.94,1.03,1.40,0.72,0.57,0.463,0.45",
            "--diseaseProgressionDeathScaling", "1.0,1.03,1.2,0.6,0.4,0.6,0.6",
            "--variantSimilarity", "0,0,0,1,1,1,1",
            "--variantSimilarMultiplier", "0.0,0.0,0.0,0.0,0.2,0.41,0.41",
        ]
    else:
        cmd_args = build_hu_base_cmd(
            repo_root,
            repo_root / "inputConfigFiles/progressions_grounded/transition_config.json",
            repo_root / "inputConfigFiles/parameters_grounded.json",
            closure_cfg,
            spec.get("cli", {}),
            gargs,
            spec["k"],
            weeks,
            task["seed"],
        )
    stdout = run_pansim_cmd(binary, repo_root, cmd_args)
    rows = parse_pansim_stdout(stdout)
    series = extract_daily_series(rows, scale_to_hu=True)
    summ = summarize_series(series)
    # Save daily series for curve comparison against korona_hun.xlsx
    series_dir = out_dir / "series"
    series_dir.mkdir(parents=True, exist_ok=True)
    with open(series_dir / f"{task['task_id']}.json", "w") as f:
        json.dump(series, f)
    return {
        "task_id": task["task_id"],
        "config_id": task["config_id"],
        "rep": task["rep"],
        **summ,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("--mode", choices=("oat", "lhs", "benchmark"), required=True)
    ap.add_argument("--repo-root", default=".")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--base-k", type=float, default=0.00080, help="WT calibrated infectionCoefficient (-k)")
    ap.add_argument("--weeks", type=int, default=102)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--lhs-samples", type=int, default=96)
    ap.add_argument("--shard", default="0/1", help="idx/total for parallel Slurm job arrays")
    args = ap.parse_args()

    shard_idx, shard_total = [int(x) for x in args.shard.split("/")]
    repo_root = Path(args.repo_root).resolve()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    gargs = load_grounded_args(repo_root)

    if args.mode == "oat":
        all_tasks = build_oat_tasks(args.base_k, args.reps)
    elif args.mode == "lhs":
        all_tasks = build_lhs_tasks(args.base_k, args.lhs_samples)
    else:
        all_tasks = build_benchmark_tasks(args.base_k, args.reps)

    my_tasks = [t for i, t in enumerate(all_tasks) if i % shard_total == shard_idx]
    print(f"[{args.mode}] shard {shard_idx}/{shard_total}: running {len(my_tasks)} / {len(all_tasks)} tasks (base_k={args.base_k:.6f})", flush=True)

    results = []
    with tempfile.TemporaryDirectory(prefix=f"pansim_{args.mode}_s{shard_idx}_") as td:
        td_path = Path(td)
        for idx, t in enumerate(my_tasks, start=1):
            if args.mode == "oat":
                res = run_one_oat(t, args.binary, repo_root, gargs, args.weeks, td_path)
            elif args.mode == "lhs":
                res = run_one_lhs(t, args.binary, repo_root, gargs, args.weeks, td_path)
            else:
                res = run_one_benchmark(t, args.binary, repo_root, gargs, args.weeks, out_dir)
            results.append(res)
            print(
                f"  [{idx}/{len(my_tasks)}] {t['task_id']}: peak_h={res['overall_peak_hosp']:.0f} "
                f"deaths={res['total_deaths']:.0f} bed_days={res['total_hosp_bed_days']:.0f}",
                flush=True,
            )

    out_path = out_dir / f"{args.mode}_shard_{shard_idx:02d}_of_{shard_total:02d}.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {len(results)} results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
