#!/usr/bin/env python3
"""
Round 2 Disease-Mechanism Verification Suite (Experiments E1-E8).

Implements the exact 8 verification experiments specified in
`disease_parameter_review/round2/NEXT_STEPS.md` Section 4:
  E1: Analytic implied IHR, IFR, M/F IFR, total death HR & in-hosp cOR by age
      vs Williamson (2020) and Henkens (2022).
  E2: Early-growth intrinsic generation interval & later realised serial interval
      by variant (WT, Alpha, Delta, BA.1, BA.2, BA.5) vs Xu (2023) & Madewell (2023).
  E3: Incubation period (E + I1) by variant (seeded & natural-transmission) vs Xu (2023).
  E4: Household secondary attack rate (SAR) & realized VEI (2-dose & 3-dose booster)
      for Alpha, Delta, BA.1 vs Madewell (2022) & Puhach (2022).
  E5: BA.1 vs Delta hospital admission ratio by age (<10, 10-29, 30-59, 60-69, 70-79, 80+),
      Delta/Alpha ratio, and conditional ICU/death given admission vs Nyberg (2022),
      Varea-Jimenez (2023), Twohig (2021), Hyams (2022).
  E6: Ward (I5_h), ICU (I6_h survivor & fatal), and post-ICU (R_h) stay ratios
      BA.1/Delta by age (0-39, 40-69, 70+) & Delta ward age gradient vs Tobin (2023).
  E7: Asymptomatic share by age vs Wang (2023) age curve.
  E8: Analytic + emergent VE & waning curves at 1, 3, 6, 9, 12, 15 months vs
      Menegale (2023) half-lives, Wright (2022), Shrotri (2022), Bavaria (2023), Bobrovitz (2023).

Does NOT tune to Hungarian epidemic curves (deferred to Phase 2).
"""

import argparse
import csv
import json
import math
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

STEPS_PER_DAY = 144.0
UNKNOWN_U32 = 4294967295

VARIANT_NAMES = {0: "WT", 1: "Alpha", 2: "Delta", 3: "BA.1", 4: "BA.2", 5: "BA.5", 6: "XBB"}


def load_grounded_args(repo_root: Path) -> dict:
    return json.load(open(repo_root / "inputConfigFiles/grounded_disease_args.json"))


def dict_to_cli(d: dict, overrides: dict = None) -> list:
    merged = dict(d)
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


def run_pansim(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
               extra_args: list, weeks: int = 10, timeout: int = 600):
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
        "--totalHospitalizations", "/dev/null",
    ] + extra_args
    proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(
            f"panSim failed (rc={proc.returncode}):\nCMD: {' '.join(cmd)}\nSTDERR:\n{proc.stderr[-1500:]}"
        )
    return proc.stdout


def read_trace(path: Path) -> list:
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({
                "agent": int(r["agent"]),
                "infector": int(r["infector"]),
                "locType": int(r["locType"]),
                "timestamp": int(r["timestamp"]),
                "variant": int(r["variant"]),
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


def mean_or_nan(vals) -> float:
    return sum(vals) / len(vals) if vals else float("nan")


# ---------------------------------------------------------------------------
# E1: Analytic comorbidity & sex HRs
# ---------------------------------------------------------------------------
def run_e1(repo_root: Path, agents_path: Path) -> dict:
    print("\n=== E1: Analytic Implied IHR, IFR, M/F IFR & Comorbidity HRs ===")
    params = json.load(open(repo_root / "inputConfigFiles/parameters_grounded.json"))
    prog_dir = repo_root / "inputConfigFiles/progressions_grounded"
    sex_map = {s["name"]: s for s in params["sex"]}
    sex_hosp = {k: float(sex_map[k].get("hospitalization", 1.0)) for k in ("F", "M")}
    sex_icu = {k: float(sex_map[k].get("icu", 1.0)) for k in ("F", "M")}
    sex_death = {k: float(sex_map[k].get("death", 1.0)) for k in ("F", "M")}

    age_bands = [("0-4", 0, 4), ("5-14", 5, 14), ("15-29", 15, 29), ("30-59", 30, 59),
                 ("60-69", 60, 69), ("70-79", 70, 79), ("80+", 80, 200)]
    classes = [str(c["ID"]) for c in params["preCondition"]]
    non_healthy = [c for c in classes if c != "0"]
    cond_names = {"1": "diabetes", "2": "cvd", "3": "ckd", "4": "copd", "5": "multimorbid"}

    people = [p for p in json.load(open(agents_path))["people"] if p.get("typeID") != 9]
    band_pop, band_joint, band_male = {}, {}, {}
    for bname, lo, hi in age_bands:
        sub = [p for p in people if lo <= p["age"] <= hi]
        tot = len(sub)
        band_pop[bname] = tot
        band_male[bname] = sum(1 for p in sub if p["sex"] == "M") / tot if tot else 0.5
        cc = Counter((str(p["preCond"]), p["sex"]) for p in sub)
        band_joint[bname] = {k: v / tot for k, v in cc.items()} if tot else {}

    def or_ratio(p1, p0):
        if p0 <= 0 or p0 >= 1 or p1 <= 0 or p1 >= 1:
            return float("nan")
        return (p1 / (1.0 - p1)) / (p0 / (1.0 - p0))

    dw_hr = {c: 0.0 for c in non_healthy}
    dw_cor = {c: 0.0 for c in non_healthy}
    dw_mf = dw_den = hosp_den = 0.0
    band_rows = []
    for b_idx, (bname, _, _) in enumerate(age_bands, start=1):
        ihr, ifr, p_d_h = {}, {}, {}
        m = band_male[bname]
        pop_ihr = pop_ifr = 0.0
        for ck in classes:
            doc = json.load(open(prog_dir / f"transition_illness{ck}_{b_idx}.json"))
            st = {s["stateName"]: s for s in doc["states"]}
            p_sympt = sum(p["chance"] for p in st["I1"]["progressions"] if p["name"] in ("I3", "I4"))
            p_i5 = next(p["chance"] for p in st["I3"]["progressions"] if p["name"] == "I5_h")
            p_i6 = next(p["chance"] for p in st["I3"]["progressions"] if p["name"] == "I6_h")
            h_c = p_i5 + p_i6
            xi_c = p_i6 / h_c if h_c > 0 else 0.0
            mu_c = next(p["chance"] for p in st["I6_h"]["progressions"] if p["name"] == "D1")
            for sx in ("F", "M"):
                h_eff = min(1.0, h_c * sex_hosp[sx])
                xi_eff = min(1.0, xi_c * sex_icu[sx])
                mu_eff = min(1.0, mu_c * sex_death[sx])
                ihr[(ck, sx)] = p_sympt * h_eff
                ifr[(ck, sx)] = p_sympt * h_eff * xi_eff * mu_eff
                p_d_h[(ck, sx)] = xi_eff * mu_eff
                wj = band_joint[bname].get((ck, sx), 0.0)
                pop_ihr += wj * ihr[(ck, sx)]
                pop_ifr += wj * ifr[(ck, sx)]
            ihr[(ck, "T")] = (1.0 - m) * ihr[(ck, "F")] + m * ihr[(ck, "M")]
            ifr[(ck, "T")] = (1.0 - m) * ifr[(ck, "F")] + m * ifr[(ck, "M")]
            p_d_h[(ck, "T")] = ifr[(ck, "T")] / ihr[(ck, "T")]

        mf_std = ifr[("0", "M")] / ifr[("0", "F")]
        hrs = {c: ifr[(c, "T")] / ifr[("0", "T")] for c in non_healthy}
        cors = {c: or_ratio(p_d_h[(c, "T")], p_d_h[("0", "T")]) for c in non_healthy}
        exp_d = band_pop[bname] * pop_ifr
        exp_h = band_pop[bname] * pop_ihr
        for c in non_healthy:
            dw_hr[c] += exp_d * hrs[c]
            dw_cor[c] += exp_h * cors[c]
        dw_mf += exp_d * mf_std
        dw_den += exp_d
        hosp_den += exp_h
        band_rows.append({
            "band": bname, "pop_ihr": pop_ihr, "pop_ifr": pop_ifr, "mf_ifr": mf_std,
            "total_hr": {cond_names.get(c, c): hrs[c] for c in non_healthy},
            "inhosp_cor": {cond_names.get(c, c): cors[c] for c in non_healthy},
        })

    res = {
        "death_weighted_mf_ifr": dw_mf / dw_den,
        "death_weighted_total_hr": {cond_names.get(c, c): dw_hr[c] / dw_den for c in non_healthy},
        "hosp_weighted_inhosp_cor": {cond_names.get(c, c): dw_cor[c] / hosp_den for c in non_healthy},
        "bands": band_rows,
    }
    print(f"  Death-weighted M/F IFR:  {res['death_weighted_mf_ifr']:.3f}  [per-infection > Williamson pop 1.59]")
    for c in non_healthy:
        k = cond_names.get(c, c)
        print(f"  {k:<11}: total HR = {res['death_weighted_total_hr'][k]:.3f}, "
              f"in-hosp cOR = {res['hosp_weighted_inhosp_cor'][k]:.3f}")
    return res


# ---------------------------------------------------------------------------
# E2 & E3 (natural-tx): Early-growth GT, later realised SI, and natural-tx incubation
# ---------------------------------------------------------------------------
def run_e2_e3_tx(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
                 gargs: dict, tmpdir: Path) -> dict:
    print("\n=== E2 & E3 (Natural Transmission): Intrinsic GT, Realised SI & Incubation by Variant ===")
    # Choose k per variant so R_early ~ 1.6-2.2 and wave builds cleanly over 8 weeks
    # Base infectiousnessMultiplier = [1.0, 1.5, 1.9, 2.0, 2.5, 3.0]
    inf_mults = [float(x) for x in gargs["cli_args"]["infectiousnessMultiplier"].split(",")]
    # Target effective k * inf_mult ~ 0.00105 (R_early ~ 1.8-2.2 so wave peaks around wk 4-6)
    variants = [0, 1, 2, 3, 4, 5]
    weeks = 8
    out = {}
    for v in variants:
        vname = VARIANT_NAMES[v]
        k_val = 0.00105 / inf_mults[v]
        cpath = tmpdir / f"e2_seed_{vname}.json"
        tpath = tmpdir / f"e2_trace_{vname}.tsv"
        make_seed_closure(cpath, v, day=0, fraction=0.002)
        run_pansim(binary, repo_root, agents_path, locations_path,
                   dict_to_cli(gargs["cli_args"]) + [
                       "-k", f"{k_val:.6f}",
                       "-w", str(weeks),
                       "--seed", str(4200 + v),
                       "--immunizationStart", "9999",
                       "--startDate", "267",
                       "--closures", str(cpath),
                       "--infectionTrace", str(tpath),
                   ], weeks=weeks)
        rows = read_trace(tpath)
        by_agent = {r["agent"]: r for r in rows}
        early_cut = 10 * STEPS_PER_DAY
        late_lo = 18 * STEPS_PER_DAY
        late_hi = 42 * STEPS_PER_DAY
        inc_cut = (weeks * 7 - 16) * STEPS_PER_DAY

        gt_early, si_early, gt_late, si_late, tx_inc = [], [], [], [], []
        inf_states = Counter()
        early_infectors = {r["agent"] for r in rows if r["timestamp"] <= early_cut}
        early_off = Counter()
        for r in rows:
            inf = r["infector"]
            if inf == UNKNOWN_U32:
                continue
            if r["timestamp"] <= inc_cut and r["symptomOnset"] != UNKNOWN_U32:
                tx_inc.append((r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY)
            parent = by_agent.get(inf)
            if not parent:
                continue
            dt = (r["timestamp"] - parent["timestamp"]) / STEPS_PER_DAY
            has_si = (parent["symptomOnset"] != UNKNOWN_U32 and r["symptomOnset"] != UNKNOWN_U32)
            si = (r["symptomOnset"] - parent["symptomOnset"]) / STEPS_PER_DAY if has_si else None
            if parent["timestamp"] <= early_cut:
                early_off[inf] += 1
                if dt >= 0:
                    gt_early.append(dt)
                if has_si:
                    si_early.append(si)
                if r["infectorState"] >= 0:
                    inf_states[r["infectorState"]] += 1
            elif late_lo <= parent["timestamp"] <= late_hi:
                if dt >= 0:
                    gt_late.append(dt)
                if has_si:
                    si_late.append(si)

        r_early = sum(early_off[a] for a in early_infectors) / len(early_infectors) if early_infectors else 0.0
        tot_st = sum(inf_states.values())
        presympt = inf_states[2] / tot_st if tot_st else 0.0
        out[vname] = {
            "n_infections": len(rows),
            "r_early": r_early,
            "gt_early_intrinsic": mean_or_nan(gt_early),
            "si_early": mean_or_nan(si_early),
            "gt_late_realised": mean_or_nan(gt_late),
            "si_late_realised": mean_or_nan(si_late),
            "tx_incubation": mean_or_nan(tx_inc),
            "presympt_share": presympt,
            "n_gt_early": len(gt_early),
            "n_si_late": len(si_late),
        }
        print(f"  {vname:<6}: N={len(rows):6d} R_e={r_early:4.2f} | "
              f"GT_early={out[vname]['gt_early_intrinsic']:4.2f}d, SI_early={out[vname]['si_early']:4.2f}d, "
              f"GT_late={out[vname]['gt_late_realised']:4.2f}d, SI_late={out[vname]['si_late_realised']:4.2f}d | "
              f"Inc_tx={out[vname]['tx_incubation']:4.2f}d, preS={100*presympt:4.1f}%")

    # P15 sensitivity: post-onset infectiousness decay (0.35 / day ~ 2 d half-life, Puhach 2022) on WT, Delta, BA.1, BA.5
    # and P13 sensitivity: WT incubation = 6.5 d (E=4.0, I1=2.5, Xu 2023)
    print("  [P15 Sensitivity: postOnsetInfectiousDecay=0.35/d & P13 Sensitivity: WT inc=6.5d]")
    p15_out = {}
    for v in (0, 2, 3, 5):
        vname = VARIANT_NAMES[v]
        k_val = 0.00125 / inf_mults[v]
        cpath = tmpdir / f"e2_p15_{vname}.json"
        tpath = tmpdir / f"e2_p15_{vname}.tsv"
        make_seed_closure(cpath, v, day=0, fraction=0.002)
        run_pansim(binary, repo_root, agents_path, locations_path,
                   dict_to_cli(gargs["cli_args"], {"postOnsetInfectiousDecay": "0.35"}) + [
                       "-k", f"{k_val:.6f}", "-w", str(weeks), "--seed", str(4300 + v),
                       "--immunizationStart", "9999", "--startDate", "267",
                       "--closures", str(cpath), "--infectionTrace", str(tpath),
                   ], weeks=weeks)
        rows = read_trace(tpath)
        by_agent = {r["agent"]: r for r in rows}
        gt_e, si_l = [], []
        inf_st = Counter()
        for r in rows:
            parent = by_agent.get(r["infector"])
            if not parent:
                continue
            dt = (r["timestamp"] - parent["timestamp"]) / STEPS_PER_DAY
            has_si = (parent["symptomOnset"] != UNKNOWN_U32 and r["symptomOnset"] != UNKNOWN_U32)
            if parent["timestamp"] <= 10 * STEPS_PER_DAY:
                if dt >= 0: gt_e.append(dt)
                if r["infectorState"] >= 0: inf_st[r["infectorState"]] += 1
            elif 18 * STEPS_PER_DAY <= parent["timestamp"] <= 42 * STEPS_PER_DAY and has_si:
                si_l.append((r["symptomOnset"] - parent["symptomOnset"]) / STEPS_PER_DAY)
        tot_st = sum(inf_st.values())
        pre = inf_st[2] / tot_st if tot_st else 0.0
        p15_out[vname] = {"gt_early": mean_or_nan(gt_e), "si_late": mean_or_nan(si_l), "presympt_share": pre, "n": len(rows)}
        print(f"    P15 decay=0.35 {vname:<6}: GT_early={p15_out[vname]['gt_early']:4.2f}d, "
              f"SI_late={p15_out[vname]['si_late']:4.2f}d, preS={100*pre:4.1f}% (N={len(rows)})")
    out["p15_decay_035"] = p15_out

    # P13 WT 6.5 d sensitivity (generate temporary progression dir with E=4.0, I1=2.5)
    wt65_dir = tmpdir / "prog_wt65"
    subprocess.run([
        "python3", str(repo_root / "scripts/generate_grounded_transitions.py"),
        "--agents", str(agents_path), "--out", str(wt65_dir),
        "--wt-e-avg", "4.0", "--wt-i1-avg", "2.5",
    ], cwd=str(repo_root), check=True, capture_output=True)
    c65 = tmpdir / "e3_wt65.json"
    t65 = tmpdir / "e3_wt65.tsv"
    make_seed_closure(c65, 0, day=0, fraction=0.002)
    cmd65 = [
        str(binary), "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
        "-a", str(agents_path), "-l", str(locations_path),
        "--progression", str(wt65_dir / "transition_config.json"),
        "--parameters", str(repo_root / "inputConfigFiles/parameters_grounded.json"),
        "--otherDisease", "0", "--quarantinePolicy", "0", "--diags", "0",
        "--totalHospitalizations", "/dev/null",
    ] + dict_to_cli(gargs["cli_args"]) + [
        "-k", "0.001050", "-w", str(weeks), "--seed", "4400",
        "--immunizationStart", "9999", "--startDate", "267",
        "--closures", str(c65), "--infectionTrace", str(t65),
    ]
    subprocess.run(cmd65, cwd=str(repo_root), check=True, capture_output=True)
    rows65 = read_trace(t65)
    by65 = {r["agent"]: r for r in rows65}
    inc65, gt65, si65 = [], [], []
    inc_cut65 = (weeks * 7 - 16) * STEPS_PER_DAY
    for r in rows65:
        if r["infector"] != UNKNOWN_U32 and r["timestamp"] <= inc_cut65 and r["symptomOnset"] != UNKNOWN_U32:
            inc65.append((r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY)
        parent = by65.get(r["infector"])
        if parent:
            if parent["timestamp"] <= 10 * STEPS_PER_DAY and r["timestamp"] >= parent["timestamp"]:
                gt65.append((r["timestamp"] - parent["timestamp"]) / STEPS_PER_DAY)
            elif 18 * STEPS_PER_DAY <= parent["timestamp"] <= 42 * STEPS_PER_DAY:
                if parent["symptomOnset"] != UNKNOWN_U32 and r["symptomOnset"] != UNKNOWN_U32:
                    si65.append((r["symptomOnset"] - parent["symptomOnset"]) / STEPS_PER_DAY)
    out["p13_wt65"] = {
        "tx_incubation": mean_or_nan(inc65), "gt_early": mean_or_nan(gt65),
        "si_late": mean_or_nan(si65), "n": len(rows65),
    }
    print(f"    P13 WT=6.5d        : Inc_tx={out['p13_wt65']['tx_incubation']:4.2f}d, "
          f"GT_early={out['p13_wt65']['gt_early']:4.2f}d, SI_late={out['p13_wt65']['si_late']:4.2f}d (N={len(rows65)})")
    return out


# ---------------------------------------------------------------------------
# E4: Household SAR & unconfounded empirical VEI (adult index -> <18 unvac contact)
# ---------------------------------------------------------------------------
def run_e4(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
           gargs: dict, tmpdir: Path) -> dict:
    print("\n=== E4: Household SAR & Realized VEI (Alpha, Delta, BA.1) ===")
    # Map each agent -> home locID (entry typeID == 2) and household size / child contacts
    people = json.load(open(agents_path))["people"]
    agent_home = {}
    hh_members = defaultdict(list)
    agent_age = {}
    for aid, p in enumerate(people):
        agent_age[aid] = p["age"]
        if p.get("typeID") == 9:
            continue
        for e in p.get("locations", []):
            if e.get("typeID") == 2:
                agent_home[aid] = e["locID"]
                hh_members[e["locID"]].append(aid)
                break

    # Use realistic base k = 0.00083 (WT R0 ~ 2.7 calibrated value from Stage 1)
    k_base = "0.00083"
    booster_file = tmpdir / "e4_booster.txt"
    with open(booster_file, "w") as bf:
        bf.write("2000000,2000000,2000000,2000000\n")
        bf.write("0.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0\n")
    out = {}
    for v_idx, vname in ((1, "Alpha"), (2, "Delta"), (3, "BA.1")):
        out[vname] = {}
        # Arm 1: Unvaccinated (seed day 35, run 8 wk total = 3 wk after seed)
        # Arm 2: 2-dose adults 18+ only at wk5 (early post-full; should sit ABOVE Madewell time-average)
        # Arm 3: 2-dose adults 18+ only at wk12 (~2 mo post-full; comparable to Madewell time-averaged VEI)
        # Arm 4: 3-dose boosted adults 18+ only at wk2 post-booster (immStart=1, boosterStart=125 [>120d], seed day 140)
        arms = [
            ("unvac", 35, 8, ["--immunizationStart", "9999"]),
            ("2dose_wk5", 36, 8, [
                "--immunizationStart", "1", "--immunizationsPerWeek", "2000000",
                "--boosterStart", "9999",
                "--immunizationOrder", "1,2,3,4,5,6,7,8,9,10",
                "--vaccinationGroupLevel", "1,1,1,1,1,1,1,1,0,0",
            ]),
            ("2dose_wk12", 85, 15, [
                "--immunizationStart", "1", "--immunizationsPerWeek", "2000000",
                "--boosterStart", "9999",
                "--immunizationOrder", "1,2,3,4,5,6,7,8,9,10",
                "--vaccinationGroupLevel", "1,1,1,1,1,1,1,1,0,0",
            ]),
            ("3dose_wk2", 140, 23, [
                "--immunizationStart", "1", "--immunizationsPerWeek", "2000000",
                "--boosterStart", "125", "--boostersPerWeek", str(booster_file),
                "--immunizationOrder", "1,2,3,4,5,6,7,8,9,10",
                "--vaccinationGroupLevel", "1,1,1,1,1,1,1,1,0,0",
            ]),
        ]
        for arm_name, seed_day, weeks, imm_args in arms:
            cpath = tmpdir / f"e4_{vname}_{arm_name}.json"
            tpath = tmpdir / f"e4_{vname}_{arm_name}.tsv"
            make_seed_closure(cpath, v_idx, day=seed_day, fraction=0.04)
            run_pansim(binary, repo_root, agents_path, locations_path,
                       dict_to_cli(gargs["cli_args"]) + [
                           "-k", k_base, "-w", str(weeks), "--seed", str(5100 + v_idx),
                           "--startDate", "267",
                           "--closures", str(cpath), "--infectionTrace", str(tpath),
                       ] + imm_args, weeks=weeks)
            rows = read_trace(tpath)
            seeds = {r["agent"]: r for r in rows if r["infector"] == UNKNOWN_U32}
            # Count secondary infections in home (locType == 2) caused by single-seed households
            hh_seed_cnt = Counter(agent_home[a] for a in seeds if a in agent_home)
            sec_all = Counter()
            sec_child = Counter()
            for r in rows:
                inf = r["infector"]
                if inf in seeds and r["locType"] == 2:
                    sec_all[inf] += 1
                    if r["age"] < 18:
                        sec_child[inf] += 1

            # Overall household SAR from single-seed households (all contacts)
            tot_contacts_all = tot_sec_all = 0
            # Unconfounded household SAR: adult (>=18) single-seed -> unvaccinated child (<18) contacts
            tot_child_contacts = tot_sec_child = 0
            bmults_adult = []
            for aid, srow in seeds.items():
                if aid not in agent_home:
                    continue
                hid = agent_home[aid]
                if hh_seed_cnt[hid] != 1:
                    continue
                members = hh_members[hid]
                if len(members) < 2:
                    continue
                tot_contacts_all += len(members) - 1
                tot_sec_all += sec_all[aid]
                if srow["age"] >= 18:
                    bmults_adult.append(srow["breakthroughInfMult"])
                    n_ch = sum(1 for m in members if m != aid and agent_age[m] < 18)
                    if n_ch > 0:
                        tot_child_contacts += n_ch
                        tot_sec_child += sec_child[aid]

            sar_all = tot_sec_all / tot_contacts_all if tot_contacts_all else float("nan")
            sar_ch = tot_sec_child / tot_child_contacts if tot_child_contacts else float("nan")
            direct_vei = 1.0 - mean_or_nan(bmults_adult)
            out[vname][arm_name] = {
                "hh_sar_all": sar_all,
                "hh_sar_adult_to_child": sar_ch,
                "n_contacts_all": tot_contacts_all,
                "n_child_contacts": tot_child_contacts,
                "direct_vei_adult": direct_vei,
            }

        u_ch = out[vname]["unvac"]["hh_sar_adult_to_child"]
        v2_ch = out[vname]["2dose_wk5"]["hh_sar_adult_to_child"]
        v2_12_ch = out[vname]["2dose_wk12"]["hh_sar_adult_to_child"]
        v3_ch = out[vname]["3dose_wk2"]["hh_sar_adult_to_child"]
        out[vname]["emp_hh_vei_2dose_wk5"] = 1.0 - v2_ch / u_ch if u_ch > 0 else float("nan")
        out[vname]["emp_hh_vei_2dose_wk12"] = 1.0 - v2_12_ch / u_ch if u_ch > 0 else float("nan")
        out[vname]["emp_hh_vei_3dose"] = 1.0 - v3_ch / u_ch if u_ch > 0 else float("nan")
        print(f"  {vname:<6}: unvac HH SAR={100*out[vname]['unvac']['hh_sar_all']:5.1f}% | "
              f"2d VEI wk5={100*out[vname]['2dose_wk5']['direct_vei_adult']:4.1f}%, "
              f"wk12={100*out[vname]['2dose_wk12']['direct_vei_adult']:4.1f}% | "
              f"3d VEI wk2={100*out[vname]['3dose_wk2']['direct_vei_adult']:4.1f}%")
    return out


# ---------------------------------------------------------------------------
# E3 (seeded), E5, E6, E7: Large k=0 cohorts for WT, Alpha, Delta, BA.1, BA.2, BA.5
# ---------------------------------------------------------------------------
def run_e3_e5_e6_e7(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
                    gargs: dict, tmpdir: Path) -> dict:
    print("\n=== E3 (Seeded), E5 (Variant Severity by Age), E6 (LOS Ratios) & E7 (Asymptomatic Curve) ===")
    base_cli = dict_to_cli(gargs["cli_args"], {"sheddingShape": "0.0"})
    traces = {}
    # Unvaccinated k=0 cohorts
    for v_idx, vname, frac, weeks in (
        (0, "WT",    0.50, 12),
        (1, "Alpha", 0.50, 12),
        (2, "Delta", 0.60, 12),
        (3, "BA.1",  0.60, 12),
        (4, "BA.2",  0.30, 10),
        (5, "BA.5",  0.30, 10),
    ):
        cpath = tmpdir / f"e5_seed_{vname}.json"
        tpath = tmpdir / f"e5_trace_{vname}.tsv"
        make_seed_closure(cpath, v_idx, day=1, fraction=frac)
        run_pansim(binary, repo_root, agents_path, locations_path, base_cli + [
            "-k", "0.0", "-w", str(weeks), "--seed", str(6100 + v_idx),
            "--immunizationStart", "9999",
            "--closures", str(cpath), "--infectionTrace", str(tpath),
        ], weeks=weeks)
        traces[vname] = read_trace(tpath)

    # Also matched 2-dose vaccinated wk12 Delta vs BA.1 cohorts for E5
    vac_traces = {}
    for v_idx, vname in ((2, "Delta"), (3, "BA.1")):
        cpath = tmpdir / f"e5_vac_seed_{vname}.json"
        tpath = tmpdir / f"e5_vac_trace_{vname}.tsv"
        make_seed_closure(cpath, v_idx, day=84, fraction=0.60)
        run_pansim(binary, repo_root, agents_path, locations_path, base_cli + [
            "-k", "0.0", "-w", "22", "--seed", str(6200 + v_idx),
            "--immunizationStart", "0", "--immunizationsPerWeek", "2000000",
            "--boosterStart", "9999",
            "--immunizationOrder", "1,2,3,4,5,6,7,8,9,10",
            "--vaccinationGroupLevel", "1,1,1,1,1,1,1,1,0,0",
            "--closures", str(cpath), "--infectionTrace", str(tpath),
        ], weeks=22)
        vac_traces[vname] = [r for r in read_trace(tpath) if r["age"] >= 18]

    # --- E3 seeded incubation ---
    e3 = {}
    print("  [E3 Seeded Incubation (E+I1) vs Xu 2023]")
    xu_targets = {"WT": "6.50 [5.88-7.12] / cur 5.0", "Alpha": "4.92 [4.53-5.30]",
                  "Delta": "4.63 [4.11-5.15]", "BA.1": "3.49 [3.13-4.86]",
                  "BA.2": "4.06 [3.18-4.93]", "BA.5": "3.81 [2.01-5.61]"}
    for vname in ("WT", "Alpha", "Delta", "BA.1", "BA.2", "BA.5"):
        incs = [(r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY
                for r in traces[vname] if r["symptomOnset"] != UNKNOWN_U32]
        e3[vname] = {"seeded_mean": mean_or_nan(incs), "n": len(incs)}
        print(f"    {vname:<6}: {e3[vname]['seeded_mean']:.3f} d (n={len(incs)})  [Xu2023: {xu_targets[vname]}]")

    # --- E5 variant severity by age ---
    print("  [E5 Admission Ratios & Conditional Severity]")
    nyberg_bands = [("<10", 0, 9), ("10-29", 10, 29), ("30-59", 30, 59),
                    ("60-69", 60, 69), ("70-79", 70, 79), ("80+", 80, 200), ("all", 0, 200)]

    def ihr_of(rows, lo, hi):
        sub = [r for r in rows if lo <= r["age"] <= hi]
        h = sum(1 for r in sub if r["worstState"] >= 6)
        return (h / len(sub) if sub else float("nan")), h, len(sub)

    e5 = {"ba1_vs_delta_unvac_by_age": {}, "delta_vs_alpha_unvac": {}, "ba1_vs_delta_cond_hosp": {}, "ba1_vs_delta_vac_18p": {}}
    for lbl, lo, hi in nyberg_bands:
        d_ihr, d_h, d_n = ihr_of(traces["Delta"], lo, hi)
        b_ihr, b_h, b_n = ihr_of(traces["BA.1"], lo, hi)
        a_ihr, a_h, a_n = ihr_of(traces["Alpha"], lo, hi)
        ratio_bd = b_ihr / d_ihr if d_ihr > 0 else float("nan")
        ratio_da = d_ihr / a_ihr if a_ihr > 0 else float("nan")
        e5["ba1_vs_delta_unvac_by_age"][lbl] = {
            "ba1_ihr": b_ihr, "delta_ihr": d_ihr, "ratio": ratio_bd, "n_ba1_hosp": b_h, "n_delta_hosp": d_h
        }
        e5["delta_vs_alpha_unvac"][lbl] = {"delta_ihr": d_ihr, "alpha_ihr": a_ihr, "ratio": ratio_da}
        print(f"    {lbl:<6}: BA.1/Delta={ratio_bd:5.3f} (h={b_h}/{d_h}) | Delta/Alpha={ratio_da:5.3f}")

    # Matched 2-dose vaccinated wk12 (adults 18+)
    vd_ihr, vd_h, vd_n = ihr_of(vac_traces["Delta"], 18, 200)
    vb_ihr, vb_h, vb_n = ihr_of(vac_traces["BA.1"], 18, 200)
    e5["ba1_vs_delta_vac_18p"] = {"ba1_ihr": vb_ihr, "delta_ihr": vd_ihr,
                                  "ratio": vb_ihr / vd_ihr if vd_ihr > 0 else float("nan")}
    print(f"    18+ 2-dose wk12 matched: BA.1/Delta IHR = {e5['ba1_vs_delta_vac_18p']['ratio']:.3f}")

    # Conditional severity given admission (adults 18+, Hyams 2022)
    for vname in ("Delta", "BA.1"):
        hosp = [r for r in traces[vname] if r["age"] >= 18 and r["worstState"] >= 6]
        p_icu = sum(1 for r in hosp if r["worstState"] >= 7) / len(hosp) if hosp else float("nan")
        p_death = sum(1 for r in hosp if r["worstState"] == 10) / len(hosp) if hosp else float("nan")
        e5["ba1_vs_delta_cond_hosp"][vname] = {"p_icu_given_hosp": p_icu, "p_death_given_hosp": p_death, "n_hosp": len(hosp)}
    e5["ba1_vs_delta_cond_hosp"]["rr_icu"] = (
        e5["ba1_vs_delta_cond_hosp"]["BA.1"]["p_icu_given_hosp"] / e5["ba1_vs_delta_cond_hosp"]["Delta"]["p_icu_given_hosp"]
    )
    e5["ba1_vs_delta_cond_hosp"]["rr_death"] = (
        e5["ba1_vs_delta_cond_hosp"]["BA.1"]["p_death_given_hosp"] / e5["ba1_vs_delta_cond_hosp"]["Delta"]["p_death_given_hosp"]
    )
    print(f"    Hospitalised 18+ BA.1/Delta: ICU RR={e5['ba1_vs_delta_cond_hosp']['rr_icu']:.3f}, "
          f"Death RR={e5['ba1_vs_delta_cond_hosp']['rr_death']:.3f} [Hyams: FiO2 0.42, vent/death 0.33]")

    # --- E6: Ward, ICU & post-ICU stay ratios Omicron/Delta by Tobin 2023 age bands ---
    print("  [E6 Hospital LOS Ratios (Tobin 2023 bands 0-39, 40-69, 70+)]")
    tobin_bands = [("0-39", 0, 39), ("40-69", 40, 69), ("70+", 70, 200)]

    # Post-ICU R_h duration from grounded transition matrices (recoveredTimestamp is recorded on R_h entry)
    rh_doc = json.load(open(repo_root / "inputConfigFiles/progressions_grounded/transition_illness0_4.json"))
    rh_st = next(s for s in rh_doc["states"] if s["stateName"] == "R_h")
    rh_delta = float(rh_st["avgLength"][2])
    rh_ba1 = float(rh_st["avgLength"][3])

    def los_stats(rows, lo, hi):
        ward, icu_surv = [], []
        for r in rows:
            if not (lo <= r["age"] <= hi):
                continue
            ws = r["worstState"]
            if ws == 6 and r["recoveredTimestamp"] != UNKNOWN_U32:
                ward.append((r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY)
            elif ws == 7 and r["worstStateEndTimestamp"] != UNKNOWN_U32 and r["worstStateEndTimestamp"] > r["worstStateTimestamp"]:
                icu_surv.append((r["worstStateEndTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY)
        return {
            "ward_mean": mean_or_nan(ward), "n_ward": len(ward),
            "icu_surv_mean": mean_or_nan(icu_surv), "n_icu_surv": len(icu_surv),
        }

    e6 = {
        "by_age": {},
        "delta_ward_age_ratios": {},
        "post_icu_rh_analytic": {"delta": rh_delta, "ba1": rh_ba1, "ratio": rh_ba1 / rh_delta},
    }
    for lbl, lo, hi in tobin_bands:
        ds = los_stats(traces["Delta"], lo, hi)
        bs = los_stats(traces["BA.1"], lo, hi)
        rw = bs["ward_mean"] / ds["ward_mean"] if ds["ward_mean"] > 0 else float("nan")
        ri = bs["icu_surv_mean"] / ds["icu_surv_mean"] if ds["icu_surv_mean"] > 0 else float("nan")
        e6["by_age"][lbl] = {
            "delta": ds, "ba1": bs,
            "ward_ratio": rw, "icu_surv_ratio": ri,
        }
        print(f"    {lbl:<6}: Ward BA.1/Delta={rw:.3f} ({bs['ward_mean']:.2f}/{ds['ward_mean']:.2f}d) | "
              f"ICU_surv={ri:.3f} ({bs['icu_surv_mean']:.2f}/{ds['icu_surv_mean']:.2f}d)")
    print(f"    Post-ICU R_h (analytic): BA.1/Delta={rh_ba1/rh_delta:.3f} ({rh_ba1:.1f}/{rh_delta:.1f}d) [Tobin 0.60-0.63]")
    d_w_0 = e6["by_age"]["0-39"]["delta"]["ward_mean"]
    d_w_40 = e6["by_age"]["40-69"]["delta"]["ward_mean"]
    d_w_70 = e6["by_age"]["70+"]["delta"]["ward_mean"]
    e6["delta_ward_age_ratios"] = {"70p_over_0_39": d_w_70 / d_w_0, "70p_over_40_69": d_w_70 / d_w_40}
    print(f"    Delta ward age gradient: 70+/0-39 = {d_w_70/d_w_0:.2f}x [Tobin 3.4x], 70+/40-69 = {d_w_70/d_w_40:.2f}x [Tobin 2.1x]")

    # --- E7: Asymptomatic share by age vs Wang 2023 ---
    print("  [E7 Asymptomatic Share by Age vs Wang 2023 (36.2% at 13.5y -> 8.1% at 90.5y)]")
    e7 = {}
    for lbl, lo, hi in (("0-4", 0, 4), ("5-14", 5, 14), ("15-29", 15, 29), ("30-59", 30, 59),
                        ("60-69", 60, 69), ("70-79", 70, 79), ("80+", 80, 200), ("all", 0, 200)):
        sub = [r for r in traces["WT"] if lo <= r["age"] <= hi]
        p_asym = sum(1 for r in sub if r["worstState"] < 4) / len(sub) if sub else float("nan")
        e7[lbl] = {"p_asym": p_asym, "n": len(sub)}
        print(f"    {lbl:<6}: {100*p_asym:5.2f}% (n={len(sub)})")

    return {"e3_seeded": e3, "e5": e5, "e6": e6, "e7": e7}


# ---------------------------------------------------------------------------
# E8: VE and waning curves at 1, 3, 6, 9, 12, 15 months vs Menegale/Wright/Shrotri/Bavaria/Bobrovitz
# ---------------------------------------------------------------------------
def run_e8(repo_root: Path, gargs: dict) -> dict:
    print("\n=== E8: Analytic VE & Waning Curves (1, 3, 6, 9, 12, 15 months) ===")
    cli = gargs["cli_args"]
    def flist(k): return [float(x) for x in cli[k].split(",")]
    p_inf = flist("protectionInfection")
    w_inf = flist("protectionInfectionWaning")
    p_sym = flist("protectionSymptomatic")
    w_sym = flist("protectionSymptomaticWaning")
    p_hsp = flist("protectionHospitalization")
    w_hsp = flist("protectionHospitalizationWaning")
    fl_inf = float(cli.get("protectionInfectionFloor", 0.0))
    fl_sym = float(cli.get("protectionSymptomaticFloor", 0.0))
    fl_hsp = float(cli.get("protectionHospitalizationFloor", 0.0))
    cpm = flist("crossProtectionMatrix")

    def eval_curve(ve0, w, fl, months, offset_wk=0.0):
        wks = offset_wk + months * (30.4375 / 7.0)
        return fl + (ve0 - fl) * math.exp(-w * wks)

    def half_life_days(w):
        return (math.log(2.0) / w) * 7.0 if w > 0 else float("inf")

    # Cross-protection match from vaccine (row 0) to Delta (col 2) and Omicron BA.1 (col 3)
    m_delta = cpm[0 * 7 + 2]
    m_omicron = cpm[0 * 7 + 3]

    def tier_ve_w(arr_ve, arr_w, tier, match):
        sim_i, dif_i = 2 * tier, 2 * tier + 1
        ve0 = arr_ve[dif_i] + (arr_ve[sim_i] - arr_ve[dif_i]) * match
        w = arr_w[dif_i] + (arr_w[sim_i] - arr_w[dif_i]) * match
        return ve0, w

    # Note on PanSim waning clock: 2-dose (tier 1) full protection starts at weeksSinceImm=4 (28d after dose 1
    # ~ 7-14d after dose 2); booster (tier 2) and prior-infection (tier 0) start at weeks=0. Menegale 2023
    # half-lives include a 14-day initial offset, so pure exponential decay HL = reported HL - 14 d.
    months_grid = [1, 3, 6, 9, 12, 15]
    curves = {}
    specs = [
        ("2dose_vs_Omicron_inf",    p_inf, w_inf, fl_inf, 1, m_omicron, 4.0, "Menegale: 44.4/20.7/13.4% (1/6/9m), pure HL 129d [94-206]"),
        ("2dose_vs_Omicron_sympt",  p_sym, w_sym, fl_sym, 1, m_omicron, 4.0, "Menegale: 52.8/14.3/8.9% (1/6/9m), pure HL 73d [53-115]"),
        ("2dose_vs_Omicron_hosp",   p_hsp, w_hsp, fl_hsp, 1, m_omicron, 4.0, "Shrotri 89->56%; Bavaria ~71% 6m -> ~32% 15m"),
        ("2dose_vs_Delta_inf",      p_inf, w_inf, fl_inf, 1, m_delta,   4.0, "Menegale: 80.5/54.6/45.9% (1/6/9m), pure HL 526d [480-582]"),
        ("2dose_vs_Delta_sympt",    p_sym, w_sym, fl_sym, 1, m_delta,   4.0, "Menegale: 79.6/58.5/49.7% (1/6/9m), pure HL 302d [226-456]"),
        ("2dose_vs_Delta_hosp",     p_hsp, w_hsp, fl_hsp, 1, m_delta,   4.0, "Wright: 94.0% (d50-100) -> 80.4% (d200-250)"),
        ("3dose_vs_Omicron_inf",    p_inf, w_inf, fl_inf, 2, m_omicron, 0.0, "Menegale: 55.4/36.0/28.9% (1/6/9m)"),
        ("3dose_vs_Omicron_sympt",  p_sym, w_sym, fl_sym, 2, m_omicron, 0.0, "Menegale: 60.4/13.3% (1/9m), pure HL 97d [74-141]"),
        ("3dose_vs_Omicron_hosp",   p_hsp, w_hsp, fl_hsp, 2, m_omicron, 0.0, "Bavaria: ~71% 6m -> ~32% 15m (no plateau)"),
        ("priorInf_vs_Omicron_inf", p_inf, w_inf, fl_inf, 0, m_omicron, 0.0, "Bobrovitz: 65.2/51.2/24.7% (3/6/12m)"),
        ("priorInf_vs_Omicron_hosp",p_hsp, w_hsp, fl_hsp, 0, m_omicron, 0.0, "Bobrovitz: 82.5/80.1/74.6% (3/6/12m)"),
        ("hybrid2_vs_Omicron_inf",  p_inf, w_inf, fl_inf, 3, m_omicron, 0.0, "Bobrovitz: 69.0/60.4/41.8% (3/6/12m)"),
        ("hybrid2_vs_Omicron_hosp", p_hsp, w_hsp, fl_hsp, 3, m_omicron, 0.0, "Bobrovitz: 96.0/96.5/97.4% (3/6/12m)"),
    ]
    for name, arr_ve, arr_w, fl, tier, match, off_wk, note in specs:
        ve0, w = tier_ve_w(arr_ve, arr_w, tier, match)
        hl = half_life_days(w)
        at_full = round(100.0 * eval_curve(ve0, w, fl, 0.0, off_wk), 1)
        vals = {f"{m}m": round(100.0 * eval_curve(ve0, w, fl, m, off_wk), 1) for m in months_grid}
        curves[name] = {"ve0": ve0, "offset_wk": off_wk, "ve_at_full_pct": at_full, "w_per_wk": w,
                        "pure_half_life_days": hl, "ve_pct_by_month_post_full": vals, "target": note}
        vstr = "/".join(f"{vals[f'{m}m']:4.1f}" for m in months_grid)
        print(f"  {name:<26}: pureHL={hl:5.0f}d (full={at_full:4.1f}%) | 1/3/6/9/12/15m={vstr}%  [{note}]")
    return curves


def main():
    ap = argparse.ArgumentParser(description="Run Round 2 verification experiments E1-E8")
    ap.add_argument("binary", help="Path to panSim binary")
    ap.add_argument("--repo-root", default=".")
    ap.add_argument("--agents", default="inputRealExample/agents1.json")
    ap.add_argument("--locations", default="inputRealExample/locations0.json")
    ap.add_argument("--experiments", default="e1,e2,e3,e4,e5,e6,e7,e8",
                    help="Comma-separated subset of e1..e8")
    ap.add_argument("--out-json", default="disease_parameter_review/round2/results/e1_e8_latest.json")
    args = ap.parse_args()

    repo_root = Path(args.repo_root).resolve()
    agents_path = (repo_root / args.agents).resolve()
    locations_path = (repo_root / args.locations).resolve()
    gargs = load_grounded_args(repo_root)
    exps = {e.strip().lower() for e in args.experiments.split(",") if e.strip()}

    results = {}
    with tempfile.TemporaryDirectory(prefix="pansim_r2_") as td:
        tmpdir = Path(td)
        if "e1" in exps:
            results["e1"] = run_e1(repo_root, agents_path)
        if "e2" in exps or "e3" in exps:
            results["e2_e3_tx"] = run_e2_e3_tx(args.binary, repo_root, agents_path, locations_path, gargs, tmpdir)
        if "e4" in exps:
            results["e4"] = run_e4(args.binary, repo_root, agents_path, locations_path, gargs, tmpdir)
        if any(e in exps for e in ("e3", "e5", "e6", "e7")):
            r3567 = run_e3_e5_e6_e7(args.binary, repo_root, agents_path, locations_path, gargs, tmpdir)
            results.update(r3567)
        if "e8" in exps:
            results["e8"] = run_e8(repo_root, gargs)

    out_path = Path(args.out_json)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved Round 2 verification results to {out_path}")


if __name__ == "__main__":
    main()
