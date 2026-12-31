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
import re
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


def compute_age_group_counts(agents_path: Path):
    with open(agents_path) as f:
        data = json.load(f)
    people = data["people"] if "people" in data else data
    n_child = 0
    n_adult = 0
    for p in people:
        if p.get("typeID") == 9:
            continue  # matches --disableTourists 1 default
        age = p["age"]
        if age < 15:
            n_child += 1
        elif age < 60:
            n_adult += 1
    return n_child, n_adult


def resolve_timeout(weeks: int, timeout_override: int) -> int:
    if timeout_override > 0:
        return timeout_override
    return max(300, weeks * 30)


def run_pansim(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
               extra_args: list, weeks: int = 12, timeout_override: int = 0):
    timeout = resolve_timeout(weeks, timeout_override)
    cmd = [
        str(binary),
        "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
        "-a", str(agents_path),
        "-l", str(locations_path),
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


def strip_timing_lines(stdout_text: str) -> str:
    return "\n".join(line for line in stdout_text.splitlines() if not re.search(r" seconds$", line))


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
                "variantMask": int(r.get("variantMask", r["variant"])),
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

    def check_bool(self, name: str, cond: bool, note: str = ""):
        status = "PASS" if cond else "FAIL"
        if not cond:
            self.failed += 1
        print(f"[{status}] {name} {note}")
        self.results.append({"name": name, "value": 1.0 if cond else 0.0, "lo": 1.0, "hi": 1.0, "pass": cond, "note": note})
        return cond


DECADES_30_59 = ("30-39", "40-49", "50-59")


def age_band(age: int) -> str:
    for lo, hi, lbl in ((0, 4, "0-4"), (5, 14, "5-14"), (15, 29, "15-29"), (30, 39, "30-39"), (40, 49, "40-49"),
                        (50, 59, "50-59"), (60, 69, "60-69"), (70, 79, "70-79"), (80, 200, "80+")):
        if lo <= age <= hi:
            return lbl
    return "?"


def test_durations_and_severity(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
                                gargs: dict, chk: Checker, tmpdir: Path, timeout_override: int):
    print("\n=== Section 1 & 2: Natural History Durations & Stratified Severity ===")
    base_cli = dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"})
    variant_traces = {}
    for v_name, v_idx, frac, weeks in (("WT", 0, 0.50, 12), ("Alpha", 1, 0.40, 10), ("Delta", 2, 0.35, 10), ("BA.1", 3, 0.40, 10)):
        cpath = tmpdir / f"seed_{v_name}.json"
        tpath = tmpdir / f"trace_{v_name}.tsv"
        make_seed_closure(cpath, v_idx, day=1, fraction=frac)
        run_pansim(binary, repo_root, agents_path, locations_path, base_cli + [
            "-k", "0.0",
            "-w", str(weeks),
            "--seed", str(1000 + v_idx),
            "--immunizationStart", "9999",
            "--closures", str(cpath),
            "--infectionTrace", str(tpath),
        ], weeks=weeks, timeout_override=timeout_override)
        rows = read_trace(tpath)
        variant_traces[v_name] = rows
        # Check trace variant column reports exact last variant index (not bitmask!)
        bad_v = sum(1 for r in rows if r["variant"] != v_idx or r["variantMask"] != (1 << v_idx))
        chk.check_bool(f"Trace variant & variantMask exact ({v_name})", bad_v == 0, f"mismatches={bad_v}")

    # 1. Incubation period (E + I1) by variant (midnight-seeded)
    expected_inc = {"WT": (4.7, 5.3), "Delta": (4.2, 4.8), "BA.1": (3.3, 3.9)}
    for v_name, (lo, hi) in expected_inc.items():
        incs = [
            (r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY
            for r in variant_traces[v_name]
            if r["symptomOnset"] != UNKNOWN_U32 and r["timestamp"] != UNKNOWN_U32
        ]
        mean_inc = sum(incs) / len(incs)
        chk.check_range(f"Incubation mean ({v_name}, seeded)", mean_inc, lo, hi, f"n={len(incs)}")

    # 2. Ward stay (I5_h) by age & variant
    wt_ward_by_age = defaultdict(list)
    ba1_ward_by_age = defaultdict(list)
    for r in variant_traces["WT"]:
        if r["worstState"] == 6 and r["recoveredTimestamp"] != UNKNOWN_U32:
            wt_ward_by_age[age_band(r["age"])].append((r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY)
    for r in variant_traces["BA.1"]:
        if r["worstState"] == 6 and r["recoveredTimestamp"] != UNKNOWN_U32:
            ba1_ward_by_age[age_band(r["age"])].append((r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY)

    for by_age in (wt_ward_by_age, ba1_ward_by_age):
        by_age["30-59"] = [d for b in DECADES_30_59 for d in by_age[b]]
    wt_ward_30_59 = sum(wt_ward_by_age["30-59"]) / len(wt_ward_by_age["30-59"])
    wt_ward_80 = sum(wt_ward_by_age["80+"]) / len(wt_ward_by_age["80+"])
    ba1_ward_30_59 = sum(ba1_ward_by_age["30-59"]) / len(ba1_ward_by_age["30-59"])
    chk.check_range("Ward stay I5_h WT 30-59 (d)", wt_ward_30_59, 7.2, 9.2, f"n={len(wt_ward_by_age['30-59'])}")
    chk.check_range("Ward stay I5_h WT 80+ (d)", wt_ward_80, 19.0, 23.5, f"n={len(wt_ward_by_age['80+'])}")
    chk.check_range("Ward stay I5_h BA.1 30-59 (d)", ba1_ward_30_59, 3.6, 5.1, f"n={len(ba1_ward_by_age['30-59'])}")

    # 3. WT Age-stratified P(sympt), IHR, IFR (Round 2 P14: Wang 2023 asymptomatic curve)
    wt_rows = variant_traces["WT"]
    by_band = defaultdict(list)
    for r in wt_rows:
        by_band[age_band(r["age"])].append(r)
    by_band["30-59"] = [r for b in DECADES_30_59 for r in by_band[b]]

    sympt_targets = {"0-4": 0.62, "30-59": 0.70, "30-39": 0.664, "40-49": 0.701, "50-59": 0.733, "60-69": 0.78, "80+": 0.88}
    for b, tgt in sympt_targets.items():
        rs = by_band[b]
        ps = sum(1 for r in rs if r["worstState"] >= 4) / len(rs)
        chk.check_range(f"WT P(sympt) {b}", ps, tgt - 0.03, tgt + 0.03, f"n={len(rs)}")

    ihr_targets = {"30-59": (0.021, 0.029), "30-39": (0.006, 0.0135), "40-49": (0.0165, 0.0255), "50-59": (0.035, 0.049),
                   "60-69": (0.078, 0.098), "70-79": (0.155, 0.185), "80+": (0.280, 0.330)}
    for b, (lo, hi) in ihr_targets.items():
        rs = by_band[b]
        ihr = sum(1 for r in rs if r["worstState"] >= 6) / len(rs)
        chk.check_range(f"WT IHR {b}", ihr, lo, hi, f"n={len(rs)}")

    ifr_targets = {"50-59": (0.0030, 0.0063), "60-69": (0.012, 0.019), "70-79": (0.042, 0.059), "80+": (0.135, 0.175)}
    for b, (lo, hi) in ifr_targets.items():
        rs = by_band[b]
        ifr = sum(1 for r in rs if r["worstState"] == 10) / len(rs)
        chk.check_range(f"WT IFR {b}", ifr, lo, hi, f"n={len(rs)}")

    # 4. Comorbidity IHR ratio in 30-59 & 60-69 (no saturation!)
    for b in ("30-59", "60-69"):
        hlth = [r for r in by_band[b] if r["preCond"] == 0]
        diab = [r for r in by_band[b] if r["preCond"] == 1]
        # Expected admissions of the diabetics at the healthy risk of their own band: inside 30-59
        # diabetics are older, so a plain ratio would mix the effect of age into it.
        expected = 0.0
        for d in (DECADES_30_59 if b == "30-59" else (b,)):
            h_d = [r for r in hlth if age_band(r["age"]) == d]
            expected += (sum(1 for r in h_d if r["worstState"] >= 6) / len(h_d)
                         * sum(1 for r in diab if age_band(r["age"]) == d))
        chk.check_range(f"WT Diabetes/Healthy IHR ratio ({b})",
                        sum(1 for r in diab if r["worstState"] >= 6) / expected, 1.18, 1.72)
        if b == "60-69":
            ps_d = sum(1 for r in diab if r["worstState"] >= 4) / len(diab)
            chk.check_range("WT Comorbid 60-69 P(sympt) unsaturated", ps_d, 0.73, 0.83)

    # 5. Sex ratios (Male/Female) in 30-79 (Round 2 P3: Williamson 1.59 [1.53-1.65], Henkens ~1.54)
    adults = [r for r in wt_rows if 30 <= r["age"] <= 79]
    males = [r for r in adults if r["sex"] == "M"]
    females = [r for r in adults if r["sex"] == "F"]
    ihr_m = sum(1 for r in males if r["worstState"] >= 6) / len(males)
    ihr_f = sum(1 for r in females if r["worstState"] >= 6) / len(females)
    ifr_m = sum(1 for r in males if r["worstState"] == 10) / len(males)
    ifr_f = sum(1 for r in females if r["worstState"] == 10) / len(females)
    chk.check_range("WT Male/Female IHR ratio (30-79)", ihr_m / ihr_f, 1.10, 1.40)
    chk.check_range("WT Male/Female IFR ratio (30-79)", ifr_m / ifr_f, 1.42, 1.92)

    # 6. Variant severity ratios with 95% log-ratio CIs (odds-scale Delta unsaturated at 80+;
    #    Alpha/WT ~1.46 [Bager/Nyberg/Fisman]; BA.1/WT intrinsic IFR ~0.52 [0.42-0.72]; BA.1/Delta IFR ~0.30 [Nyberg 0.31])
    def band_counts(rows, bands):
        rs = [r for r in rows if bands is None or age_band(r["age"]) in bands]
        h = sum(1 for r in rs if r["worstState"] >= 6)
        icu = sum(1 for r in rs if r["worstState"] >= 7)
        d = sum(1 for r in rs if r["worstState"] == 10)
        return len(rs), h, icu, d

    def ratio_ci(k1, n1, k2, n2):
        p1, p2 = k1 / n1, k2 / n2
        r = p1 / p2
        se = math.sqrt(max(0.0, (1.0 - p1) / max(k1, 1) + (1.0 - p2) / max(k2, 1)))
        return r, r * math.exp(-1.96 * se), r * math.exp(1.96 * se)

    n_wt30, h_wt30, _, _ = band_counts(variant_traces["WT"], DECADES_30_59)
    n_al30, h_al30, _, _ = band_counts(variant_traces["Alpha"], DECADES_30_59)
    n_de30, h_de30, _, _ = band_counts(variant_traces["Delta"], DECADES_30_59)
    n_de80, h_de80, _, _ = band_counts(variant_traces["Delta"], {"80+"})
    n_wt67, h_wt67, i_wt67, d_wt67 = band_counts(variant_traces["WT"], {"60-69", "70-79"})
    n_ba67, h_ba67, i_ba67, d_ba67 = band_counts(variant_traces["BA.1"], {"60-69", "70-79"})
    n_de_all, _, _, d_de_all = band_counts(variant_traces["Delta"], None)
    n_ba_all, _, _, d_ba_all = band_counts(variant_traces["BA.1"], None)

    al_wt_r, al_wt_lo, al_wt_hi = ratio_ci(h_al30, n_al30, h_wt30, n_wt30)
    de_wt_r, de_wt_lo, de_wt_hi = ratio_ci(h_de30, n_de30, h_wt30, n_wt30)
    ba_icu_r, ba_icu_lo, ba_icu_hi = ratio_ci(i_ba67, h_ba67, i_wt67, h_wt67)
    ba_wt_ifr_r, ba_wt_ifr_lo, ba_wt_ifr_hi = ratio_ci(d_ba67, n_ba67, d_wt67, n_wt67)
    ba_de_ifr_r, ba_de_ifr_lo, ba_de_ifr_hi = ratio_ci(d_ba_all, n_ba_all, d_de_all, n_de_all)

    chk.check_range("Alpha / WT IHR ratio (30-59, odds-scale)", al_wt_r, 1.25, 1.65, f"95%CI=[{al_wt_lo:.2f},{al_wt_hi:.2f}]")
    chk.check_range("Delta / WT IHR ratio (30-59, odds-scale)", de_wt_r, 2.05, 2.70, f"95%CI=[{de_wt_lo:.2f},{de_wt_hi:.2f}]")
    chk.check_range("Delta 80+ IHR (odds-scale unsaturated)", h_de80 / n_de80, 0.42, 0.56, f"n={n_de80}")
    chk.check_range("BA.1 / WT P(ICU|hosp) ratio (60-79)", ba_icu_r, 0.65, 0.90, f"95%CI=[{ba_icu_lo:.2f},{ba_icu_hi:.2f}]")
    chk.check_range("BA.1 / WT intrinsic IFR ratio (60-79)", ba_wt_ifr_r, 0.42, 0.72, f"95%CI=[{ba_wt_ifr_lo:.2f},{ba_wt_ifr_hi:.2f}]")
    chk.check_range("BA.1 / Delta intrinsic IFR ratio (all ages)", ba_de_ifr_r, 0.24, 0.37, f"95%CI=[{ba_de_ifr_lo:.2f},{ba_de_ifr_hi:.2f}]")


def test_immunity_and_waning(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
                             gargs: dict, chk: Checker, tmpdir: Path, timeout_override: int):
    print("\n=== Section 3: Vaccine Efficacy, Waning, Death VE (HUN-VE 2) & VEI ===")
    base_cli = dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"})
    for label, chall_day, exp_ve_inf, exp_ve_hosp, exp_ve_death, exp_vei in (
        ("BA.1 wk5",  35,  (0.24, 0.36), (0.58, 0.78), (0.60, 0.84), (0.16, 0.26)),
        ("BA.1 wk25", 175, (0.04, 0.14), (0.34, 0.58), (0.35, 0.65), (0.06, 0.15)),
    ):
        cpath = tmpdir / f"imm_seed_{chall_day}.json"
        make_seed_closure(cpath, variant_idx=3, day=chall_day, fraction=0.50)
        weeks = (chall_day // 7) + 8

        t_unv = tmpdir / f"imm_unv_{chall_day}.tsv"
        t_vac = tmpdir / f"imm_vac_{chall_day}.tsv"

        run_pansim(binary, repo_root, agents_path, locations_path, base_cli + [
            "-k", "0.0", "-w", str(weeks), "--seed", "2026",
            "--immunizationStart", "9999",
            "--closures", str(cpath),
            "--infectionTrace", str(t_unv),
        ], weeks=weeks, timeout_override=timeout_override)
        run_pansim(binary, repo_root, agents_path, locations_path, base_cli + [
            "-k", "0.0", "-w", str(weeks), "--seed", "2026",
            "--immunizationStart", "0",
            "--immunizationsPerWeek", "2000000",
            "--boosterStart", "9999",
            "--immunizationOrder", "1,2,3,4,5,6,7,8,9,10",
            "--vaccinationGroupLevel", "1,1,1,1,1,1,1,1,1,1",
            "--closures", str(cpath),
            "--infectionTrace", str(t_vac),
        ], weeks=weeks, timeout_override=timeout_override)
        r_unv = [r for r in read_trace(t_unv) if r["age"] >= 18]
        r_vac = [r for r in read_trace(t_vac) if r["age"] >= 18]

        ve_inf = 1.0 - len(r_vac) / len(r_unv)
        h_unv = sum(1 for r in r_unv if r["worstState"] >= 6)
        h_vac = sum(1 for r in r_vac if r["worstState"] >= 6)
        d_unv = sum(1 for r in r_unv if r["worstState"] == 10)
        d_vac = sum(1 for r in r_vac if r["worstState"] == 10)
        ve_hosp = 1.0 - h_vac / h_unv
        ve_death = 1.0 - d_vac / d_unv
        mean_vei = 1.0 - (sum(r["breakthroughInfMult"] for r in r_vac) / len(r_vac))

        chk.check_range(f"Realized VE_inf ({label})", ve_inf, exp_ve_inf[0], exp_ve_inf[1], f"n_vac={len(r_vac)}/n_unv={len(r_unv)}")
        chk.check_range(f"Realized VE_hosp ({label})", ve_hosp, exp_ve_hosp[0], exp_ve_hosp[1], f"h_vac={h_vac}/h_unv={h_unv}")
        chk.check_range(f"Realized VE_death ({label})", ve_death, exp_ve_death[0], exp_ve_death[1], f"d_vac={d_vac}/d_unv={d_unv}")
        chk.check_range(f"Realized breakthrough VEI ({label})", mean_vei, exp_vei[0], exp_vei[1])


def test_emergent_transmission(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
                               gargs: dict, chk: Checker, tmpdir: Path, timeout_override: int):
    print("\n=== Section 4: Emergent Transmission, Natural-Tx Incubation & Trace Invariance ===")
    n_child, n_adult = compute_age_group_counts(agents_path)
    c_wt = tmpdir / "seed_tx_wt.json"
    c_ba1 = tmpdir / "seed_tx_ba1.json"
    make_seed_closure(c_wt, variant_idx=0, day=0, fraction=0.0025)
    make_seed_closure(c_ba1, variant_idx=3, day=0, fraction=0.0015)

    t_wt_base = tmpdir / "tx_wt_k0.tsv"
    t_wt_disp = tmpdir / "tx_wt_disp.tsv"
    t_ba1_disp = tmpdir / "tx_ba1_disp.tsv"

    weeks = 5
    common = ["-w", str(weeks), "--seed", "31415", "--immunizationStart", "9999", "--startDate", "267"]
    run_pansim(binary, repo_root, agents_path, locations_path,
               dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"}) + common + [
                   "-k", "0.00055", "--closures", str(c_wt), "--infectionTrace", str(t_wt_base)
               ], weeks=weeks, timeout_override=timeout_override)
    stdout_traced = run_pansim(binary, repo_root, agents_path, locations_path,
                               dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.30"}) + common + [
                                   "-k", "0.00065", "--closures", str(c_wt), "--infectionTrace", str(t_wt_disp)
                               ], weeks=weeks, timeout_override=timeout_override)
    # Comment 1 regression test: identical run WITHOUT --infectionTrace must be byte-identical!
    stdout_untraced = run_pansim(binary, repo_root, agents_path, locations_path,
                                 dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.30"}) + common + [
                                     "-k", "0.00065", "--closures", str(c_wt)
                                 ], weeks=weeks, timeout_override=timeout_override)
    chk.check_bool(
        "Trace invariance (--infectionTrace ON vs OFF byte-identical stdout)",
        strip_timing_lines(stdout_traced) == strip_timing_lines(stdout_untraced),
    )

    run_pansim(binary, repo_root, agents_path, locations_path,
               dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.30"}) + common + [
                   "-k", "0.00050", "--closures", str(c_ba1), "--infectionTrace", str(t_ba1_disp)
               ], weeks=weeks, timeout_override=timeout_override)

    def analyze_tx(rows):
        by_agent = {r["agent"]: r for r in rows}
        early_ids = {r["agent"] for r in rows if r["timestamp"] <= 14 * STEPS_PER_DAY}
        inc_cutoff = (weeks * 7 - 18) * STEPS_PER_DAY  # >=18 d follow-up to avoid right-censoring
        offspring = Counter()
        gen_ints = []
        ser_ints = []
        tx_incs = []
        infector_states = Counter()
        for r in rows:
            inf = r["infector"]
            if inf != UNKNOWN_U32:
                if r["timestamp"] <= inc_cutoff and r["symptomOnset"] != UNKNOWN_U32:
                    tx_incs.append((r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY)
                if inf in early_ids:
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
        inf_child = sum(1 for r in rows if r["age"] < 15 and r["infector"] != UNKNOWN_U32)
        inf_adult = sum(1 for r in rows if 15 <= r["age"] < 60 and r["infector"] != UNKNOWN_U32)
        ar_ratio = (inf_child / float(n_child)) / (inf_adult / float(n_adult)) if (inf_adult and n_child and n_adult) else 0.0
        return {
            "n_total": len(rows),
            "n_early": len(early_ids),
            "mean_off": mean_off,
            "k_ml": k_ml,
            "k_mom": k_mom,
            "gen_mean": sum(gen_ints) / len(gen_ints) if gen_ints else float("nan"),
            "ser_mean": sum(ser_ints) / len(ser_ints) if ser_ints else float("nan"),
            "tx_inc_mean": sum(tx_incs) / len(tx_incs) if tx_incs else float("nan"),
            "n_tx_inc": len(tx_incs),
            "presympt_share": presympt_share,
            "child_adult_ar": ar_ratio,
        }

    m_base = analyze_tx(read_trace(t_wt_base))
    m_disp = analyze_tx(read_trace(t_wt_disp))
    m_ba1 = analyze_tx(read_trace(t_ba1_disp))

    # Comment 3 & 27: unbiased daytime E timing for naturally transmitted infections!
    chk.check_range("WT natural-transmission incubation E+I1 (d)", m_disp["tx_inc_mean"], 4.7, 5.3, f"n={m_disp['n_tx_inc']}")
    chk.check_range("BA.1 natural-transmission incubation E+I1 (d)", m_ba1["tx_inc_mean"], 3.3, 3.9, f"n={m_ba1['n_tx_inc']}")
    chk.check_range("WT baseline (shed=0) offspring k_ml > 1.5", m_base["k_ml"], 1.5, 50.0, f"R_early={m_base['mean_off']:.2f}")
    chk.check_range("WT grounded (shed=0.30) offspring k_ml", m_disp["k_ml"], 0.15, 0.55, f"R_early={m_disp['mean_off']:.2f}, k_mom={m_disp['k_mom']:.2f}")
    chk.check_range("WT generation interval (d)", m_disp["gen_mean"], 4.5, 6.5, f"ser={m_disp['ser_mean']:.2f}d")
    chk.check_range("BA.1 generation interval (d)", m_ba1["gen_mean"], 3.0, 5.0, f"ser={m_ba1['ser_mean']:.2f}d")
    chk.check_range("BA.1 shorter generation interval than WT (d)", m_disp["gen_mean"] - m_ba1["gen_mean"], 0.5, 3.0)
    chk.check_range("WT presymptomatic (I1) transmission share", m_disp["presympt_share"], 0.40, 0.62)
    chk.check_range("WT child(0-14)/adult(15-59) relative AR (<0.85)", m_disp["child_adult_ar"], 0.25, 0.85, f"pop={n_child}/{n_adult}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary", help="Path to panSim executable")
    ap.add_argument("--repo-root", default=".", help="Path to PanSim repo root")
    ap.add_argument("--agents", default="", help="Path to agents JSON (default: <repo-root>/inputRealExample/agents1.json)")
    ap.add_argument("--locations", default="", help="Path to locations JSON (default: <repo-root>/inputRealExample/locations0.json)")
    ap.add_argument("--timeout", type=int, default=0,
                    help="Per-run timeout in seconds (0 = auto-scale max(300, weeks*30))")
    ap.add_argument("--out-json", default="", help="Optional JSON report path")
    args = ap.parse_args()

    repo_root = Path(args.repo_root).resolve()
    agents_path = Path(args.agents).resolve() if args.agents else (repo_root / "inputRealExample/agents1.json")
    locations_path = Path(args.locations).resolve() if args.locations else (repo_root / "inputRealExample/locations0.json")

    if not agents_path.exists() or not locations_path.exists():
        print(
            f"SKIP: emergent disease verification requires synthetic population inputs that are not tracked in git:\n"
            f"  agents:    {agents_path} ({'found' if agents_path.exists() else 'MISSING'})\n"
            f"  locations: {locations_path} ({'found' if locations_path.exists() else 'MISSING'})\n"
            f"Pass --agents / --locations or place the Szeged population files in inputRealExample/.",
            file=sys.stderr,
        )
        sys.exit(77)

    gargs = load_grounded_args(repo_root)
    chk = Checker()

    with tempfile.TemporaryDirectory(prefix="pansim_disease_verify_") as td:
        tmpdir = Path(td)
        test_durations_and_severity(args.binary, repo_root, agents_path, locations_path, gargs, chk, tmpdir, args.timeout)
        test_immunity_and_waning(args.binary, repo_root, agents_path, locations_path, gargs, chk, tmpdir, args.timeout)
        test_emergent_transmission(args.binary, repo_root, agents_path, locations_path, gargs, chk, tmpdir, args.timeout)

    if args.out_json:
        with open(args.out_json, "w") as f:
            json.dump({"failed": chk.failed, "checks": chk.results}, f, indent=2)

    print(f"\n=== SUMMARY: {len(chk.results) - chk.failed}/{len(chk.results)} checks passed ===")
    sys.exit(0 if chk.failed == 0 else 1)


if __name__ == "__main__":
    main()
