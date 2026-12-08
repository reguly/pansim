#!/usr/bin/env python3
"""
End-to-end emergent epidemiological verification suite for PanSim's grounded disease model.

Runs the compiled `panSim` binary with `inputConfigFiles/progressions_grounded/`,
`inputConfigFiles/parameters_grounded.json`, and `inputConfigFiles/grounded_disease_args.json`
and quantitatively checks that input literature parameters are faithfully reflected in
emergent agent trajectories and transmission trees.

Usage:
    python3 test/disease/verify_disease_model.py <path-to-panSim-binary> [--repo-root .] [--out-json report.json]
"""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

STEPS_PER_DAY = 144  # 10-minute timesteps
UNKNOWN_U32 = 4294967295


def load_grounded_args(repo_root: Path):
    with open(repo_root / "inputConfigFiles/grounded_disease_args.json") as f:
        return json.load(f)


def dict_to_cli(arg_dict: dict, overrides: dict = None) -> list:
    merged = dict(arg_dict)
    if overrides:
        merged.update(overrides)
    out = []
    for k, v in merged.items():
        out.extend([f"--{k}", str(v)])
    return out


def make_seed_closure(path: Path, variant_idx: int, day: int, fraction: float):
    doc = {
        "rules": [
            {
                "name": "ExposeToMutation",
                "conditionType": "afterDays",
                "threshold": day,
                "threshold2": variant_idx,
                "openAfter": 1,
                "parameter": fraction,
                "closeAfter": -1,
                "locationTypesToClose": [],
            }
        ]
    }
    with open(path, "w") as f:
        json.dump(doc, f)


def run_pansim(binary: str, repo_root: Path, extra_args: list, timeout: int = 300):
    cmd = [
        str(binary),
        "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
        "-a", str(repo_root / "inputRealExample/agents1.json"),
        "-l", str(repo_root / "inputRealExample/locations0.json"),
        "--progression", str(repo_root / "inputConfigFiles/progressions_grounded/transition_config.json"),
        "--parameters", str(repo_root / "inputConfigFiles/parameters_grounded.json"),
        "--otherDisease", "0",
        "--quarantinePolicy", "0",
        "--diags", "0",
    ] + extra_args
    proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(
            f"panSim failed (rc={proc.returncode}):\nCMD: {' '.join(cmd)}\nSTDERR:\n{proc.stderr[-2000:]}\nSTDOUT:\n{proc.stdout[-1000:]}"
        )
    return proc.stdout


def read_trace(path: Path):
    rows = []
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            rows.append({
                "agent": int(r["agent"]),
                "infector": int(r["infector"]),
                "locType": int(r["locType"]),
                "timestamp": int(r["timestamp"]),
                "variant": int(r["variant"]),
                "shed": float(r["shed"]),
                "worstState": int(r["worstState"]),
                "infectorTimestamp": int(r["infectorTimestamp"]),
                "symptomOnset": int(r["symptomOnset"]),
                "infectorState": int(r["infectorState"]),
                "breakthroughInfMult": float(r["breakthroughInfMult"]),
                "age": int(r["age"]),
                "sex": r["sex"],
                "preCond": int(r["preCond"]),
                "worstStateTimestamp": int(r["worstStateTimestamp"]),
                "worstStateEndTimestamp": int(r["worstStateEndTimestamp"]),
                "recoveredTimestamp": int(r["recoveredTimestamp"]),
            })
    return rows


def fit_nb_k_ml(counts):
    """Profile maximum-likelihood estimate of negative binomial dispersion k (returns (k_ml, k_mom, mean))."""
    n = len(counts)
    if n < 5:
        return float("nan"), float("nan"), 0.0
    mu = sum(counts) / n
    if mu <= 0.0:
        return float("nan"), float("nan"), 0.0
    var = sum((x - mu) ** 2 for x in counts) / (n - 1)
    k_mom = (mu * mu / (var - mu)) if var > mu else float("inf")

    def loglik(k):
        ll = 0.0
        lg_k = math.lgamma(k)
        lp1 = math.log(k / (k + mu))
        lp2 = math.log(mu / (k + mu))
        for x in counts:
            ll += math.lgamma(x + k) - lg_k - math.lgamma(x + 1.0) + k * lp1 + x * lp2
        return ll

    # Coarse grid + golden-section refinement on log(k)
    best_lk = -4.0
    best_ll = -1e300
    for i in range(121):
        lk = -4.0 + i * (8.0 / 120.0)
        ll = loglik(math.exp(lk))
        if ll > best_ll:
            best_ll = ll
            best_lk = lk
    lo, hi = best_lk - 0.15, best_lk + 0.15
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(40):
        c = hi - phi * (hi - lo)
        d = lo + phi * (hi - lo)
        if loglik(math.exp(c)) > loglik(math.exp(d)):
            hi = d
        else:
            lo = c
    return math.exp(0.5 * (lo + hi)), k_mom, mu


class Checker:
    def __init__(self):
        self.results = []
        self.failed = 0

    def check_range(self, name: str, val: float, lo: float, hi: float, note: str = ""):
        ok = (not math.isnan(val)) and (lo <= val <= hi)
        status = "PASS" if ok else "FAIL"
        if not ok:
            self.failed += 1
        print(f"[{status}] {name}: {val:.4f} (expected [{lo:.4f}, {hi:.4f}]) {note}")
        self.results.append({"name": name, "value": val, "lo": lo, "hi": hi, "pass": ok, "note": note})
        return ok


def age_band(age: int) -> str:
    for lo, hi, lbl in ((0, 4, "0-4"), (5, 14, "5-14"), (15, 29, "15-29"), (30, 59, "30-59"),
                        (60, 69, "60-69"), (70, 79, "70-79"), (80, 200, "80+")):
        if lo <= age <= hi:
            return lbl
    return "?"


def test_durations_and_severity(binary: str, repo_root: Path, gargs: dict, chk: Checker, tmpdir: Path):
    print("\n=== Section 1 & 2: Natural History Durations & Stratified Severity ===")
    base_cli = dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"})
    # Disable vaccination & transmission; seed large cohorts on Day 1 for WT, Delta, BA.1
    variant_traces = {}
    for v_name, v_idx, frac, weeks in (("WT", 0, 0.50, 12), ("Delta", 2, 0.35, 10), ("BA.1", 3, 0.40, 10)):
        cpath = tmpdir / f"seed_{v_name}.json"
        tpath = tmpdir / f"trace_{v_name}.tsv"
        make_seed_closure(cpath, v_idx, day=1, fraction=frac)
        run_pansim(binary, repo_root, base_cli + [
            "-k", "0.0",
            "-w", str(weeks),
            "--seed", str(1000 + v_idx),
            "--immunizationStart", "9999",
            "--closures", str(cpath),
            "--infectionTrace", str(tpath),
        ])
        variant_traces[v_name] = read_trace(tpath)

    # 1. Incubation period (E + I1) by variant
    # Note: ExposeToMutation runs at midnight -> first midnight in E is 1 day later, so
    # (symptomOnset - infectedTimestamp)/STEPS_PER_DAY equals exact E + I1 days.
    expected_inc = {"WT": (4.7, 5.3), "Delta": (4.2, 4.8), "BA.1": (3.3, 3.9)}
    for v_name, (lo, hi) in expected_inc.items():
        incs = [
            (r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY
            for r in variant_traces[v_name]
            if r["symptomOnset"] != UNKNOWN_U32 and r["timestamp"] != UNKNOWN_U32
        ]
        mean_inc = sum(incs) / len(incs)
        chk.check_range(f"Incubation mean ({v_name})", mean_inc, lo, hi, f"n={len(incs)}")

    # 2. Ward stay (I5_h) by age & variant (worstState == 6 and recoveredTimestamp != UNKNOWN)
    wt_ward_by_age = defaultdict(list)
    ba1_ward_by_age = defaultdict(list)
    for r in variant_traces["WT"]:
        if r["worstState"] == 6 and r["recoveredTimestamp"] != UNKNOWN_U32:
            wt_ward_by_age[age_band(r["age"])].append((r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY)
    for r in variant_traces["BA.1"]:
        if r["worstState"] == 6 and r["recoveredTimestamp"] != UNKNOWN_U32:
            ba1_ward_by_age[age_band(r["age"])].append((r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY)

    wt_ward_30_59 = sum(wt_ward_by_age["30-59"]) / len(wt_ward_by_age["30-59"])
    wt_ward_80 = sum(wt_ward_by_age["80+"]) / len(wt_ward_by_age["80+"])
    ba1_ward_30_59 = sum(ba1_ward_by_age["30-59"]) / len(ba1_ward_by_age["30-59"])
    chk.check_range("Ward stay I5_h WT 30-59 (d)", wt_ward_30_59, 8.0, 10.0, f"n={len(wt_ward_by_age['30-59'])}")
    chk.check_range("Ward stay I5_h WT 80+ (d)", wt_ward_80, 16.0, 20.0, f"n={len(wt_ward_by_age['80+'])}")
    chk.check_range("Ward stay I5_h BA.1 30-59 (d)", ba1_ward_30_59, 5.2, 6.8, f"n={len(ba1_ward_by_age['30-59'])}")

    # 3. WT Age-stratified P(sympt), IHR, IFR
    wt_rows = variant_traces["WT"]
    by_band = defaultdict(list)
    for r in wt_rows:
        by_band[age_band(r["age"])].append(r)

    sympt_targets = {"0-4": 0.40, "30-59": 0.60, "60-69": 0.70, "80+": 0.80}
    for b, tgt in sympt_targets.items():
        rs = by_band[b]
        ps = sum(1 for r in rs if r["worstState"] >= 4) / len(rs)
        chk.check_range(f"WT P(sympt) {b}", ps, tgt - 0.03, tgt + 0.03, f"n={len(rs)}")

    ihr_targets = {"30-59": (0.021, 0.029), "60-69": (0.078, 0.098), "70-79": (0.155, 0.185), "80+": (0.280, 0.330)}
    for b, (lo, hi) in ihr_targets.items():
        rs = by_band[b]
        ihr = sum(1 for r in rs if r["worstState"] >= 6) / len(rs)
        chk.check_range(f"WT IHR {b}", ihr, lo, hi, f"n={len(rs)}")

    ifr_targets = {"60-69": (0.012, 0.019), "70-79": (0.042, 0.059), "80+": (0.135, 0.175)}
    for b, (lo, hi) in ifr_targets.items():
        rs = by_band[b]
        ifr = sum(1 for r in rs if r["worstState"] == 10) / len(rs)
        chk.check_range(f"WT IFR {b}", ifr, lo, hi, f"n={len(rs)}")

    # 4. Comorbidity IHR ratio in 30-59 & 60-69 (no longer 3-8x saturation!)
    for b in ("30-59", "60-69"):
        hlth = [r for r in by_band[b] if r["preCond"] == 0]
        diab = [r for r in by_band[b] if r["preCond"] == 1]
        ihr_h = sum(1 for r in hlth if r["worstState"] >= 6) / len(hlth)
        ihr_d = sum(1 for r in diab if r["worstState"] >= 6) / len(diab)
        chk.check_range(f"WT Diabetes/Healthy IHR ratio ({b})", ihr_d / ihr_h, 1.25, 1.85)
        # Ensure zero saturation: comorbid 60-69 P(sympt) stays ~0.70 (not 1.00!)
        if b == "60-69":
            ps_d = sum(1 for r in diab if r["worstState"] >= 4) / len(diab)
            chk.check_range("WT Comorbid 60-69 P(sympt) unsaturated", ps_d, 0.65, 0.75)

    # 5. Sex ratios (Male/Female) in 30-79
    adults = [r for r in wt_rows if 30 <= r["age"] <= 79]
    males = [r for r in adults if r["sex"] == "M"]
    females = [r for r in adults if r["sex"] == "F"]
    ihr_m = sum(1 for r in males if r["worstState"] >= 6) / len(males)
    ihr_f = sum(1 for r in females if r["worstState"] >= 6) / len(females)
    ifr_m = sum(1 for r in males if r["worstState"] == 10) / len(males)
    ifr_f = sum(1 for r in females if r["worstState"] == 10) / len(females)
    chk.check_range("WT Male/Female IHR ratio (30-79)", ihr_m / ihr_f, 1.15, 1.45)
    chk.check_range("WT Male/Female IFR ratio (30-79)", ifr_m / ifr_f, 1.60, 2.30)

    # 6. Variant severity ratios: Delta IHR ~2.0-2.5x WT (single-step!), BA.1 P(ICU|hosp) ~0.30x WT
    def band_metrics(rows, b="30-59"):
        rs = [r for r in rows if age_band(r["age"]) == b]
        hosp = [r for r in rs if r["worstState"] >= 6]
        icu = [r for r in rs if r["worstState"] >= 7]
        return len(hosp) / len(rs), (len(icu) / len(hosp) if hosp else 0.0)

    wt_ihr_30, wt_icu_30 = band_metrics(variant_traces["WT"], "30-59")
    delta_ihr_30, _ = band_metrics(variant_traces["Delta"], "30-59")
    _, ba1_icu_60 = band_metrics(variant_traces["BA.1"], "60-69")
    _, wt_icu_60 = band_metrics(variant_traces["WT"], "60-69")
    chk.check_range("Delta / WT IHR ratio (30-59, single-step)", delta_ihr_30 / wt_ihr_30, 2.15, 2.85)
    chk.check_range("BA.1 / WT P(ICU|hosp) ratio (60-69)", ba1_icu_60 / wt_icu_60, 0.22, 0.38)


def test_immunity_and_waning(binary: str, repo_root: Path, gargs: dict, chk: Checker, tmpdir: Path):
    print("\n=== Section 3: Vaccine Efficacy, Waning, Death-Given-Hosp & VEI ===")
    base_cli = dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"})
    # Compare unvaccinated (immunizationStart=9999) vs 100%-vaccinated (day 0, 2 doses active by day 28)
    # Challenged with BA.1 (variant 3) at Day 35 (week 5) and Day 175 (week 25)
    for label, chall_day, exp_ve_inf, exp_ve_hosp, exp_vei in (
        ("BA.1 wk5",  35,  (0.24, 0.36), (0.68, 0.84), (0.11, 0.20)),
        ("BA.1 wk25", 175, (0.04, 0.14), (0.58, 0.78), (0.02, 0.09)),
    ):
        cpath = tmpdir / f"imm_seed_{chall_day}.json"
        make_seed_closure(cpath, variant_idx=3, day=chall_day, fraction=0.50)
        weeks = (chall_day // 7) + 8

        t_unv = tmpdir / f"imm_unv_{chall_day}.tsv"
        t_vac = tmpdir / f"imm_vac_{chall_day}.tsv"

        run_pansim(binary, repo_root, base_cli + [
            "-k", "0.0", "-w", str(weeks), "--seed", "2026",
            "--immunizationStart", "9999",
            "--closures", str(cpath),
            "--infectionTrace", str(t_unv),
        ])
        run_pansim(binary, repo_root, base_cli + [
            "-k", "0.0", "-w", str(weeks), "--seed", "2026",
            "--immunizationStart", "0",
            "--immunizationsPerWeek", "2000000",
            "--boosterStart", "9999",
            "--immunizationOrder", "1,2,3,4,5,6,7,8,9,10",
            "--vaccinationGroupLevel", "1,1,1,1,1,1,1,1,1,1",
            "--closures", str(cpath),
            "--infectionTrace", str(t_vac),
        ])
        r_unv = [r for r in read_trace(t_unv) if r["age"] >= 18]
        r_vac = [r for r in read_trace(t_vac) if r["age"] >= 18]

        ve_inf = 1.0 - len(r_vac) / len(r_unv)
        h_unv = sum(1 for r in r_unv if r["worstState"] >= 6)
        h_vac = sum(1 for r in r_vac if r["worstState"] >= 6)
        ve_hosp = 1.0 - h_vac / h_unv
        mean_vei = 1.0 - (sum(r["breakthroughInfMult"] for r in r_vac) / len(r_vac))

        chk.check_range(f"Realized VE_inf ({label})", ve_inf, exp_ve_inf[0], exp_ve_inf[1], f"n_vac={len(r_vac)}/n_unv={len(r_unv)}")
        chk.check_range(f"Realized VE_hosp ({label})", ve_hosp, exp_ve_hosp[0], exp_ve_hosp[1], f"h_vac={h_vac}/h_unv={h_unv}")
        chk.check_range(f"Realized breakthrough VEI ({label})", mean_vei, exp_vei[0], exp_vei[1])

        # Verify death-given-ICU protection (~50% RRR) on wk5 where counts are large
        if chall_day == 35:
            icu_unv = [r for r in r_unv if r["worstState"] >= 7]
            icu_vac = [r for r in r_vac if r["worstState"] >= 7]
            if len(icu_vac) >= 20 and len(icu_unv) >= 20:
                p_d_unv = sum(1 for r in icu_unv if r["worstState"] == 10) / len(icu_unv)
                p_d_vac = sum(1 for r in icu_vac if r["worstState"] == 10) / len(icu_vac)
                rrr_death = 1.0 - (p_d_vac / p_d_unv)
                chk.check_range("Realized VE death|ICU (BA.1 wk5)", rrr_death, 0.25, 0.70,
                                f"p_d_vac={p_d_vac:.3f} vs p_d_unv={p_d_unv:.3f}")


def test_emergent_transmission(binary: str, repo_root: Path, gargs: dict, chk: Checker, tmpdir: Path):
    print("\n=== Section 4: Emergent Transmission (Serial Interval, Presympt Share, Child AR, Dispersion k) ===")
    c_wt = tmpdir / "seed_tx_wt.json"
    c_ba1 = tmpdir / "seed_tx_ba1.json"
    make_seed_closure(c_wt, variant_idx=0, day=0, fraction=0.0025)   # ~450 index cases
    make_seed_closure(c_ba1, variant_idx=3, day=0, fraction=0.0015)  # ~270 index cases

    t_wt_base = tmpdir / "tx_wt_k0.tsv"
    t_wt_disp = tmpdir / "tx_wt_disp.tsv"
    t_ba1_disp = tmpdir / "tx_ba1_disp.tsv"

    common = ["-w", "5", "--seed", "31415", "--immunizationStart", "9999", "--startDate", "267"]
    run_pansim(binary, repo_root, dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"}) + common + [
        "-k", "0.00055", "--closures", str(c_wt), "--infectionTrace", str(t_wt_base)
    ])
    run_pansim(binary, repo_root, dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.30"}) + common + [
        "-k", "0.00065", "--closures", str(c_wt), "--infectionTrace", str(t_wt_disp)
    ])
    run_pansim(binary, repo_root, dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.30"}) + common + [
        "-k", "0.00050", "--closures", str(c_ba1), "--infectionTrace", str(t_ba1_disp)
    ])

    def analyze_tx(rows):
        by_agent = {r["agent"]: r for r in rows}
        # Index + early cases infected on days 0..14 (leaving >=21 days of follow-up to avoid right-censoring)
        early_ids = {r["agent"] for r in rows if r["timestamp"] <= 14 * STEPS_PER_DAY}
        offspring = Counter()
        gen_ints = []
        ser_ints = []
        infector_states = Counter()
        for r in rows:
            inf = r["infector"]
            if inf != UNKNOWN_U32 and inf in early_ids:
                offspring[inf] += 1
                if r["infectorTimestamp"] != UNKNOWN_U32 and r["timestamp"] >= r["infectorTimestamp"]:
                    gen_ints.append((r["timestamp"] - r["infectorTimestamp"]) / STEPS_PER_DAY)
                if r["infectorState"] >= 0:
                    infector_states[r["infectorState"]] += 1
                parent = by_agent.get(inf)
                if parent and parent["symptomOnset"] != UNKNOWN_U32 and r["symptomOnset"] != UNKNOWN_U32:
                    ser_ints.append((r["symptomOnset"] - parent["symptomOnset"]) / STEPS_PER_DAY)
        counts = [offspring[aid] for aid in early_ids]
        k_ml, k_mom, mean_off = fit_nb_k_ml(counts)
        tot_tx = sum(infector_states.values())
        presympt_share = infector_states[2] / tot_tx if tot_tx else 0.0
        # Age attack rate ratio (0-14 vs 15-59) normalized by Szeged population counts (21,717 vs 114,827)
        inf_child = sum(1 for r in rows if r["age"] < 15 and r["infector"] != UNKNOWN_U32)
        inf_adult = sum(1 for r in rows if 15 <= r["age"] < 60 and r["infector"] != UNKNOWN_U32)
        ar_ratio = (inf_child / 21717.0) / (inf_adult / 114827.0) if inf_adult else 0.0
        return {
            "n_total": len(rows),
            "n_early": len(early_ids),
            "mean_off": mean_off,
            "k_ml": k_ml,
            "k_mom": k_mom,
            "gen_mean": sum(gen_ints) / len(gen_ints) if gen_ints else float("nan"),
            "ser_mean": sum(ser_ints) / len(ser_ints) if ser_ints else float("nan"),
            "presympt_share": presympt_share,
            "child_adult_ar": ar_ratio,
        }

    m_base = analyze_tx(read_trace(t_wt_base))
    m_disp = analyze_tx(read_trace(t_wt_disp))
    m_ba1 = analyze_tx(read_trace(t_ba1_disp))

    chk.check_range("WT baseline (shed=0) offspring k_ml > 1.5", m_base["k_ml"], 1.5, 50.0, f"R_early={m_base['mean_off']:.2f}")
    chk.check_range("WT grounded (shed=0.30) offspring k_ml", m_disp["k_ml"], 0.15, 0.55, f"R_early={m_disp['mean_off']:.2f}, k_mom={m_disp['k_mom']:.2f}")
    chk.check_range("WT generation interval (d)", m_disp["gen_mean"], 4.5, 6.5, f"ser={m_disp['ser_mean']:.2f}d")
    chk.check_range("BA.1 generation interval (d)", m_ba1["gen_mean"], 3.0, 5.0, f"ser={m_ba1['ser_mean']:.2f}d")
    chk.check_range("BA.1 shorter generation interval than WT (d)", m_disp["gen_mean"] - m_ba1["gen_mean"], 0.5, 3.0)
    chk.check_range("WT presymptomatic (I1) transmission share", m_disp["presympt_share"], 0.40, 0.62)
    chk.check_range("WT child(0-14)/adult(15-59) relative AR (<0.85)", m_disp["child_adult_ar"], 0.25, 0.85)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary", help="Path to panSim executable")
    ap.add_argument("--repo-root", default=".", help="Path to PanSim repo root")
    ap.add_argument("--out-json", default="", help="Optional JSON report path")
    args = ap.parse_args()

    repo_root = Path(args.repo_root).resolve()
    gargs = load_grounded_args(repo_root)
    chk = Checker()

    with tempfile.TemporaryDirectory(prefix="pansim_disease_verify_") as td:
        tmpdir = Path(td)
        test_durations_and_severity(args.binary, repo_root, gargs, chk, tmpdir)
        test_immunity_and_waning(args.binary, repo_root, gargs, chk, tmpdir)
        test_emergent_transmission(args.binary, repo_root, gargs, chk, tmpdir)

    if args.out_json:
        with open(args.out_json, "w") as f:
            json.dump({"failed": chk.failed, "checks": chk.results}, f, indent=2)

    print(f"\n=== SUMMARY: {len(chk.results) - chk.failed}/{len(chk.results)} checks passed ===")
    sys.exit(0 if chk.failed == 0 else 1)


if __name__ == "__main__":
    main()
