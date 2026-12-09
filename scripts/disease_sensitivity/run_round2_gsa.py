#!/usr/bin/env python3
"""
Round 2 Global Sensitivity Analysis (GSA) on disease parameters only, using
Experiments E1-E8 disease-mechanism outputs as response variables (NOT Hungarian
wave peaks/deaths), plus a separate reference log of Hungarian 2020-2022 curves
for Phase 2 handoff (`NEXT_STEPS.md` Sec. 5 item 5).

Usage:
  # Run LHS shard on GPU cluster:
  python3 scripts/disease_sensitivity/run_round2_gsa.py <panSim> --mode lhs --samples 48 --shard 0/4 --out-dir results_r2
  # Run 8-replicate Hungarian 2020-2022 reference curves (logged only, never tuned):
  python3 scripts/disease_sensitivity/run_round2_gsa.py <panSim> --mode hu_ref --reps 8 --out-dir results_r2
  # Analyze & compute PRCC + envelopes:
  python3 scripts/disease_sensitivity/run_round2_gsa.py --mode analyze --out-dir results_r2 --report-dir disease_parameter_review/round2/results
"""

import argparse
import csv
import json
import math
import random
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

STEPS_PER_DAY = 144.0
UNKNOWN_U32 = 4294967295

# 12 Round 2 disease parameters and their literature uncertainty bounds (NEXT_STEPS.md Sec. 2 P1-P16)
LHS_PARAMS = [
    ("p1_comorb_scale",      0.75, 1.30),  # multiplier on comorbidity excess log-HR (P1)
    ("p3_mf_ifr",            1.48, 1.72),  # male/female IFR ratio (P3: 1.55-1.65, Williamson 1.53-1.65)
    ("p4_delta_alpha_hosp",  1.75, 2.30),  # Delta/Alpha hosp odds ratio (P4: Twohig/Varea-Jimenez)
    ("p5_ba1_hosp",          0.55, 0.95),  # BA.1 adult hosp odds scalar vs WT (P5: 0.6-1.0)
    ("p7_ba1_icu",           0.40, 0.70),  # BA.1 conditional ICU scaling given admission (P7: Hyams)
    ("p8_delta_vei_scale",   0.18, 0.50),  # Delta VEI variantTransScaling (P8: Madewell 0.11-0.32)
    ("p9_ba1_boost_vei",     0.20, 0.50),  # Omicron 3-dose booster VEI (P9: Puhach low-conf 0.2-0.5)
    ("p10_ba1_ward_ratio",   0.50, 0.70),  # Omicron/Delta ward LOS ratio (P10: Tobin 0.55-0.65)
    ("p13_wt_inc",           5.00, 6.50),  # WT ancestral incubation E+I1 days (P13: Xu 2023)
    ("p14_asym_scale",       0.75, 1.25),  # multiplier on age-specific asymptomatic share (P14: Wang 2023)
    ("p15_post_onset_decay", 0.00, 0.45),  # outpatient I3/I4 post-onset decay / day (P15: Puhach 2022)
    ("p16_waning_scale",     0.70, 1.35),  # multiplier on weekly exponential waning rates (P16: Menegale CI)
]

RESPONSE_NAMES = [
    "e1_mf_ifr",
    "e1_dm_total_hr",
    "e1_ckd_total_hr",
    "e2_wt_gt_early",
    "e2_delta_si_late",
    "e2_ba1_si_late",
    "e2_wt_presympt_share",
    "e3_wt_inc_tx",
    "e4_delta_vei_2dose",
    "e4_ba1_vei_3dose",
    "e5_delta_alpha_ihr_30_59",
    "e5_ba1_delta_ihr_all",
    "e5_ba1_delta_ihr_60_69",
    "e5_ba1_delta_ihr_80p",
    "e5_ba1_delta_cond_death_rr",
    "e6_ba1_delta_ward_ratio_40_69",
    "e7_asym_share_all",
    "e7_asym_share_5_14",
    "e7_asym_share_80p",
    "e8_ba1_2dose_sympt_hl_d",
    "e8_ba1_3dose_hosp_12m_pct",
]


def generate_lhs(n_samples: int, seed: int = 20260410) -> list:
    rng = random.Random(seed)
    dims = len(LHS_PARAMS)
    cols = []
    for d in range(dims):
        lo, hi = LHS_PARAMS[d][1], LHS_PARAMS[d][2]
        perm = list(range(n_samples))
        rng.shuffle(perm)
        col = [lo + (hi - lo) * ((perm[i] + rng.random()) / n_samples) for i in range(n_samples)]
        cols.append(col)
    samples = []
    for i in range(n_samples):
        s = {"sample_id": i}
        for d, (name, _, _) in enumerate(LHS_PARAMS):
            s[name] = round(cols[d][i], 5)
        samples.append(s)
    return samples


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


def read_trace(path: Path) -> list:
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({
                "agent": int(r["agent"]),
                "infector": int(r["infector"]),
                "timestamp": int(r["timestamp"]),
                "worstState": int(r["worstState"]),
                "symptomOnset": int(r["symptomOnset"]),
                "infectorState": int(r["infectorState"]),
                "age": int(r["age"]),
                "worstStateTimestamp": int(r["worstStateTimestamp"]),
                "recoveredTimestamp": int(r["recoveredTimestamp"]),
            })
    return rows


def mean_or_nan(vals) -> float:
    return sum(vals) / len(vals) if vals else float("nan")


def build_sample_configs(sample: dict, repo_root: Path, agents_path: Path, tmpdir: Path):
    """Build sample-specific parameters.json, progressions_dir, and CLI dict from LHS vector."""
    sys.path.insert(0, str(repo_root / "scripts"))
    import generate_grounded_transitions as ggt

    # 1. Sex ratios (P3): split M/F IFR = r_h * r_i * r_d proportionally in log-space around base 1.22, 1.20, 1.09
    base_mf = 1.22 * 1.20 * 1.09
    alpha_sex = math.log(sample["p3_mf_ifr"]) / math.log(base_mf)
    r_h = 1.22 ** alpha_sex
    r_i = 1.20 ** alpha_sex
    r_d = 1.09 ** alpha_sex
    def norm_pair(r):
        f = 2.0 / (1.0 + r)
        return {"F": round(f, 6), "M": round(f * r, 6)}
    sex_h, sex_i, sex_d = norm_pair(r_h), norm_pair(r_i), norm_pair(r_d)

    params_doc = json.load(open(repo_root / "inputConfigFiles/parameters_grounded.json"))
    for s in params_doc["sex"]:
        k = s["name"]
        s["hospitalization"] = sex_h[k]
        s["icu"] = sex_i[k]
        s["death"] = sex_d[k]
    params_path = tmpdir / "parameters.json"
    with open(params_path, "w") as f:
        json.dump(params_doc, f)

    # 2. Comorbidity HRs (P1), asymptomatic shares (P14), WT incubation (P13), BA.1 ward LOS (P10)
    c_sc = sample["p1_comorb_scale"]
    hr_hosp = {c: (v ** c_sc if c != "0" else 1.0) for c, v in ggt.COMORB_HR_HOSP.items()}
    hr_death = {c: (v ** c_sc if c != "0" else 1.0) for c, v in ggt.COMORB_HR_DEATH.items()}
    p_asym_map = {b: min(0.75, max(0.04, v * sample["p14_asym_scale"])) for b, v in ggt.P_ASYMPT.items()}

    # Generate sample progression matrices cleanly in tmpdir/prog
    prog_dir = tmpdir / "prog"
    prog_dir.mkdir(parents=True, exist_ok=True)
    weights = ggt.SZEGED_AGENTS1_WEIGHTS
    male_share = ggt.SZEGED_AGENTS1_MALE_SHARE

    # Temporarily override module constants cleanly inside a copy-safe helper
    orig_h, orig_d = ggt.COMORB_HR_HOSP, ggt.COMORB_HR_DEATH
    orig_sh, orig_si, orig_sd = ggt.SEX_HOSP, ggt.SEX_ICU, ggt.SEX_DEATH
    ggt.COMORB_HR_HOSP, ggt.COMORB_HR_DEATH = hr_hosp, hr_death
    ggt.SEX_HOSP, ggt.SEX_ICU, ggt.SEX_DEATH = sex_h, sex_i, sex_d

    wt_inc = sample["p13_wt_inc"]
    wt_e = round(wt_inc * 0.60, 3)
    wt_i1 = round(wt_inc - wt_e, 3)
    ba1_ward = round(8.0 * sample["p10_ba1_ward_ratio"], 3)

    trans_idx = []
    # Also compute exact analytic E1 metrics here
    people_counts = {"0-4": 6832, "5-14": 14885, "15-29": 39406, "30-59": 75421, "60-69": 20242, "70-79": 13314, "80+": 8646}
    dw_dm = dw_ckd = dw_den = 0.0
    for b_idx, (bname, lo, hi) in enumerate(ggt.AGE_BANDS, start=1):
        pa = p_asym_map[bname]
        ps = 1.0 - pa
        tgt = ggt.SEVERITY_TARGETS[bname]
        h0 = ggt.solve_healthy_baseline(tgt["IHR"] / ps, weights[bname], hr_hosp, male_share[bname], sex_h)
        mu0 = ggt.solve_healthy_mu_for_ifr(tgt["IFR"], ps, h0, tgt["P_icu_hosp"], weights[bname], male_share[bname])
        ifr_c = {}
        m = male_share[bname]
        for c in range(ggt.NUM_PRECOND_CLASSES):
            ck = str(c)
            hc = ggt.odds_scale(h0, hr_hosp[ck])
            muc = ggt.odds_scale(mu0, hr_death[ck])
            doc = ggt.build_state_list(bname, ck, pa, hc, tgt["P_icu_hosp"], muc, wt_e_avg=wt_e, wt_i1_avg=wt_i1)
            # Apply sample P10 BA.1/BA.2 ward LOS ratio
            wm = ggt.WARD_LOS_AGE_MULT[bname]
            for st in doc["states"]:
                if st["stateName"] == "I5_h":
                    st["avgLength"][3] = round(ba1_ward * wm, 3)
                    st["avgLength"][4] = round(ba1_ward * wm, 3)
            fname = f"transition_illness{c}_{b_idx}.json"
            with open(prog_dir / fname, "w") as f:
                json.dump(doc, f)
            trans_idx.append({"fileName": fname, "age": [lo, hi], "preCond": ck})
            ifr_c[ck] = sum(
                sw * ps * min(1.0, hc * sex_h[sx]) * min(1.0, tgt["P_icu_hosp"] * sex_i[sx]) * min(1.0, muc * sex_d[sx])
                for sx, sw in (("F", 1.0 - m), ("M", m))
            )
        exp_d = people_counts[bname] * tgt["IFR"]
        dw_dm += exp_d * (ifr_c["1"] / ifr_c["0"])
        dw_ckd += exp_d * (ifr_c["3"] / ifr_c["0"])
        dw_den += exp_d

    ggt.COMORB_HR_HOSP, ggt.COMORB_HR_DEATH = orig_h, orig_d
    ggt.SEX_HOSP, ggt.SEX_ICU, ggt.SEX_DEATH = orig_sh, orig_si, orig_sd

    base_cfg = json.load(open(repo_root / "inputConfigFiles/progressions_grounded/transition_config.json"))
    base_cfg["transitionMatrices"] = trans_idx
    prog_cfg_path = prog_dir / "transition_config.json"
    with open(prog_cfg_path, "w") as f:
        json.dump(base_cfg, f)

    # 3. CLI args (P4, P5, P7, P8, P9, P15, P16)
    gargs = json.load(open(repo_root / "inputConfigFiles/grounded_disease_args.json"))
    cli = dict(gargs["cli_args"])
    alpha_h = 1.40
    delta_h = round(alpha_h * sample["p4_delta_alpha_hosp"], 4)
    ba1_h = round(sample["p5_ba1_hosp"], 4)
    cli["diseaseProgressionScaling"] = f"1.0,{alpha_h},{delta_h},{ba1_h},{round(ba1_h*0.92,4)},{round(ba1_h*1.15,4)},{round(ba1_h*1.15,4)}"
    # Keep children BA.1/Delta ~1.0 as delta_h and ba1_h vary
    child_mult = round(delta_h / max(0.1, ba1_h), 3)
    om_row = f"{child_mult},{child_mult},1.3,1.0,0.9,0.95,1.0"
    one_row = "1.0,1.0,1.0,1.0,1.0,1.0,1.0"
    cli["variantHospAgeScaling"] = ",".join([one_row, one_row, one_row, om_row, om_row, om_row, om_row])
    cli["diseaseProgressionICUScaling"] = f"1.0,1.0,1.0,{sample['p7_ba1_icu']:.4f},{sample['p7_ba1_icu']*0.95:.4f},{sample['p7_ba1_icu']:.4f},{sample['p7_ba1_icu']:.4f}"
    cli["postOnsetInfectiousDecay"] = f"{sample['p15_post_onset_decay']:.4f}"

    # P8 & P9 VEI
    cli["variantTransScaling"] = f"1.0,1.0,{sample['p8_delta_vei_scale']:.4f},1.0,1.0,1.0,1.0"
    pt = [float(x) for x in cli["protectionTransmission"].split(",")]
    pt[5] = round(sample["p9_ba1_boost_vei"], 4)  # tier 2 diff (3-dose Omicron)
    cli["protectionTransmission"] = ",".join(str(x) for x in pt)

    # P16 waning scale
    ws = sample["p16_waning_scale"]
    for wk_key in ("protectionInfectionWaning", "protectionSymptomaticWaning", "protectionHospitalizationWaning"):
        vals = [round(float(x) * ws, 6) for x in cli[wk_key].split(",")]
        cli[wk_key] = ",".join(str(v) for v in vals)

    # Analytic E1, E4 (direct VEI), and E8 outputs
    # Delta 2-dose wk5 VEI (match=0.85, w_trans_delta = 0.045 + 0.85*(0.012-0.045)=0.01695)
    delta_ve0_t = (pt[3] + 0.85 * (pt[2] - pt[3])) * sample["p8_delta_vei_scale"]
    delta_vei_wk5 = delta_ve0_t * math.exp(-0.01695 * 5.0)
    ba1_vei_3d_wk2 = pt[5] * math.exp(-0.035 * 2.0)

    w_sym_ba1 = float(cli["protectionSymptomaticWaning"].split(",")[3])
    hl_sym_ba1_d = (math.log(2.0) / w_sym_ba1) * 7.0
    p_hsp_3d_ba1 = float(cli["protectionHospitalization"].split(",")[5])
    w_hsp_3d_ba1 = float(cli["protectionHospitalizationWaning"].split(",")[5])
    ve_hsp_3d_12m = 100.0 * p_hsp_3d_ba1 * math.exp(-w_hsp_3d_ba1 * 52.1786)

    analytic = {
        "e1_mf_ifr": sample["p3_mf_ifr"],
        "e1_dm_total_hr": dw_dm / dw_den,
        "e1_ckd_total_hr": dw_ckd / dw_den,
        "e4_delta_vei_2dose": delta_vei_wk5,
        "e4_ba1_vei_3dose": ba1_vei_3d_wk2,
        "e8_ba1_2dose_sympt_hl_d": hl_sym_ba1_d,
        "e8_ba1_3dose_hosp_12m_pct": ve_hsp_3d_12m,
    }
    return params_path, prog_cfg_path, cli, analytic


def run_single_lhs_sample(binary: str, repo_root: Path, agents_path: Path, locations_path: Path, sample: dict) -> dict:
    sid = sample["sample_id"]
    with tempfile.TemporaryDirectory(prefix=f"r2_gsa_{sid}_") as td:
        tmpdir = Path(td)
        params_path, prog_cfg_path, cli, out = build_sample_configs(sample, repo_root, agents_path, tmpdir)

        def call_pansim(extra: list, weeks: int):
            cmd = [
                str(binary),
                "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
                "-a", str(agents_path),
                "-l", str(locations_path),
                "--progression", str(prog_cfg_path),
                "--parameters", str(params_path),
                "--otherDisease", "0", "--quarantinePolicy", "0", "--diags", "0",
                "--totalHospitalizations", "/dev/null",
            ]
            for k, v in cli.items():
                cmd.extend([f"--{k}", str(v)])
            cmd.extend(extra)
            proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, timeout=600)
            if proc.returncode != 0:
                raise RuntimeError(f"Sample {sid} panSim failed (rc={proc.returncode}): {proc.stderr[-800:]}")

        # 1. E2 & E3 transmission cohorts (WT, Delta, BA.1 — 7 weeks each)
        inf_mults = [float(x) for x in cli["infectiousnessMultiplier"].split(",")]
        # Compensate k gently for post-onset decay so wave still peaks nicely
        k_boost = 1.0 + 0.5 * sample["p15_post_onset_decay"]
        for v_idx, vname in ((0, "WT"), (2, "Delta"), (3, "BA.1")):
            k_val = (0.00105 * k_boost) / inf_mults[v_idx]
            cp = tmpdir / f"tx_{vname}.json"
            tp = tmpdir / f"tx_{vname}.tsv"
            make_seed_closure(cp, v_idx, day=0, fraction=0.0025)
            call_pansim([
                "-k", f"{k_val:.6f}", "-w", "7", "--seed", str(7000 + sid * 10 + v_idx),
                "--immunizationStart", "9999", "--startDate", "267",
                "--closures", str(cp), "--infectionTrace", str(tp),
            ], weeks=7)
            rows = read_trace(tp)
            by_a = {r["agent"]: r for r in rows}
            gt_e, si_l, inc_tx = [], [], []
            inf_st = Counter()
            inc_cut = (7 * 7 - 16) * STEPS_PER_DAY
            for r in rows:
                if r["infector"] != UNKNOWN_U32 and r["timestamp"] <= inc_cut and r["symptomOnset"] != UNKNOWN_U32:
                    inc_tx.append((r["symptomOnset"] - r["timestamp"]) / STEPS_PER_DAY)
                p = by_a.get(r["infector"])
                if not p:
                    continue
                dt = (r["timestamp"] - p["timestamp"]) / STEPS_PER_DAY
                if p["timestamp"] <= 10 * STEPS_PER_DAY:
                    if dt >= 0: gt_e.append(dt)
                    if r["infectorState"] >= 0: inf_st[r["infectorState"]] += 1
                elif 16 * STEPS_PER_DAY <= p["timestamp"] <= 38 * STEPS_PER_DAY:
                    if p["symptomOnset"] != UNKNOWN_U32 and r["symptomOnset"] != UNKNOWN_U32:
                        si_l.append((r["symptomOnset"] - p["symptomOnset"]) / STEPS_PER_DAY)
            if vname == "WT":
                out["e2_wt_gt_early"] = mean_or_nan(gt_e)
                tot_st = sum(inf_st.values())
                out["e2_wt_presympt_share"] = inf_st[2] / tot_st if tot_st else float("nan")
                out["e3_wt_inc_tx"] = mean_or_nan(inc_tx)
            elif vname == "Delta":
                out["e2_delta_si_late"] = mean_or_nan(si_l)
            elif vname == "BA.1":
                out["e2_ba1_si_late"] = mean_or_nan(si_l)

        # 2. E5, E6, E7 k=0 severity/LOS/asymptomatic cohorts (Alpha, Delta, BA.1 — 10 weeks, frac 0.45)
        k0_traces = {}
        for v_idx, vname in ((1, "Alpha"), (2, "Delta"), (3, "BA.1")):
            cp = tmpdir / f"k0_{vname}.json"
            tp = tmpdir / f"k0_{vname}.tsv"
            make_seed_closure(cp, v_idx, day=1, fraction=0.45)
            call_pansim([
                "-k", "0.0", "-w", "10", "--seed", str(8000 + sid * 10 + v_idx),
                "--sheddingShape", "0.0", "--immunizationStart", "9999",
                "--closures", str(cp), "--infectionTrace", str(tp),
            ], weeks=10)
            k0_traces[vname] = read_trace(tp)

        def ihr(rows, lo, hi):
            sub = [r for r in rows if lo <= r["age"] <= hi]
            return sum(1 for r in sub if r["worstState"] >= 6) / len(sub) if sub else float("nan")

        out["e5_delta_alpha_ihr_30_59"] = ihr(k0_traces["Delta"], 30, 59) / ihr(k0_traces["Alpha"], 30, 59)
        out["e5_ba1_delta_ihr_all"] = ihr(k0_traces["BA.1"], 0, 200) / ihr(k0_traces["Delta"], 0, 200)
        out["e5_ba1_delta_ihr_60_69"] = ihr(k0_traces["BA.1"], 60, 69) / ihr(k0_traces["Delta"], 60, 69)
        out["e5_ba1_delta_ihr_80p"] = ihr(k0_traces["BA.1"], 80, 200) / ihr(k0_traces["Delta"], 80, 200)

        hd = [r for r in k0_traces["Delta"] if r["age"] >= 18 and r["worstState"] >= 6]
        hb = [r for r in k0_traces["BA.1"] if r["age"] >= 18 and r["worstState"] >= 6]
        pd_d = sum(1 for r in hd if r["worstState"] == 10) / len(hd) if hd else float("nan")
        pd_b = sum(1 for r in hb if r["worstState"] == 10) / len(hb) if hb else float("nan")
        out["e5_ba1_delta_cond_death_rr"] = pd_b / pd_d if pd_d > 0 else float("nan")

        wd_d = [(r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY
                for r in k0_traces["Delta"] if 40 <= r["age"] <= 69 and r["worstState"] == 6 and r["recoveredTimestamp"] != UNKNOWN_U32]
        wd_b = [(r["recoveredTimestamp"] - r["worstStateTimestamp"]) / STEPS_PER_DAY
                for r in k0_traces["BA.1"] if 40 <= r["age"] <= 69 and r["worstState"] == 6 and r["recoveredTimestamp"] != UNKNOWN_U32]
        out["e6_ba1_delta_ward_ratio_40_69"] = mean_or_nan(wd_b) / mean_or_nan(wd_d)

        # E7 from Alpha (identical asymptomatic curve to WT)
        a_rows = k0_traces["Alpha"]
        out["e7_asym_share_all"] = sum(1 for r in a_rows if r["worstState"] < 4) / len(a_rows)
        s514 = [r for r in a_rows if 5 <= r["age"] <= 14]
        s80p = [r for r in a_rows if r["age"] >= 80]
        out["e7_asym_share_5_14"] = sum(1 for r in s514 if r["worstState"] < 4) / len(s514)
        out["e7_asym_share_80p"] = sum(1 for r in s80p if r["worstState"] < 4) / len(s80p)

    rec = dict(sample)
    rec.update(out)
    return rec


def run_hungarian_reference(binary: str, repo_root: Path, agents_path: Path, locations_path: Path,
                            out_dir: Path, reps: int, base_k: float):
    """Log 2020-2022 Hungarian reference curves for the final Round 2 disease model (NOT tuned!)."""
    sys.path.insert(0, str(repo_root / "scripts/disease_sensitivity"))
    import common as ds_common

    gargs = json.load(open(repo_root / "inputConfigFiles/grounded_disease_args.json"))
    cli = dict(gargs["cli_args"])
    out_dir.mkdir(parents=True, exist_ok=True)
    # Run both mRNA-equivalent central and optional Hungarian vaccine mix
    configs = [
        ("round2_central", cli),
        ("round2_humix", {
            **cli,
            "vaccineProductShares": gargs["hungarian_vaccine_mix_optional"]["vaccineProductShares"],
            "vaccineProductRelVE": gargs["hungarian_vaccine_mix_optional"]["vaccineProductRelVE"],
        }),
    ]
    rows_out = []
    for label, cdict in configs:
        for rep in range(reps):
            seed = 12000 + rep * 211
            cmd = [
                str(binary),
                "-r",
                "-A", str(repo_root / "inputConfigFiles/agentTypes_3.json"),
                "-a", str(agents_path),
                "-l", str(locations_path),
                "--progression", str(repo_root / "inputConfigFiles/progressions_grounded/transition_config.json"),
                "--parameters", str(repo_root / "inputConfigFiles/parameters_grounded.json"),
                "--closures", str(repo_root / "inputConfigFiles/closureJun6_real_later3_delta_omicronBA2_earlier8.json"),
                "--otherDisease", "0", "--totalHospitalizations", "/dev/null",
                "--quarantinePolicy", "3", "--diags", "0",
                "--startDate", "267", "--startDay", "2",
                "-k", f"{base_k:.6f}", "-w", "102", "--seed", str(seed),
            ]
            for k, v in cdict.items():
                cmd.extend([f"--{k}", str(v)])
            proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, timeout=600)
            if proc.returncode != 0:
                raise RuntimeError(f"HU ref {label} rep {rep} failed: {proc.stderr[-800:]}")
            rows = ds_common.parse_pansim_stdout(proc.stdout)
            series = ds_common.extract_daily_series(rows, scale_to_hu=True)
            metrics = ds_common.summarize_series(series)
            metrics["config"] = label
            metrics["rep"] = rep
            metrics["seed"] = seed
            rows_out.append(metrics)
            print(f"  HU ref {label} rep {rep}: 2yr_deaths_HU={metrics.get('total_deaths', 0):.0f}, "
                  f"peak_hosp_HU={metrics.get('overall_peak_hosp', 0):.0f}", flush=True)

    with open(out_dir / "hu_reference_round2.json", "w") as f:
        json.dump(rows_out, f, indent=2)
    print(f"Saved Hungarian reference log to {out_dir / 'hu_reference_round2.json'}")


# ---------------------------------------------------------------------------
# Pure-stdlib Spearman rank & Partial Rank Correlation Coefficient (PRCC)
# ---------------------------------------------------------------------------
def rankdata(vals: list) -> list:
    n = len(vals)
    order = sorted(range(n), key=lambda i: vals[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_r
        i = j + 1
    return ranks


def solve_linear_system(A: list, b: list) -> list:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        if abs(diag) < 1e-12:
            diag = 1e-12
        for j in range(col, n + 1):
            M[col][j] /= diag
        for r in range(n):
            if r != col:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def compute_prcc(rows: list, param_names: list, resp_name: str) -> dict:
    valid = [r for r in rows if resp_name in r and not math.isnan(float(r[resp_name]))]
    n = len(valid)
    p = len(param_names)
    if n < p + 3:
        return {k: float("nan") for k in param_names}
    # Rank transform X and Y
    Xr = [rankdata([float(r[k]) for r in valid]) for k in param_names]
    Yr = rankdata([float(r[resp_name]) for r in valid])
    # Center columns
    def center(v):
        m = sum(v) / len(v)
        return [x - m for x in v]
    Xc = [center(c) for c in Xr]
    Yc = center(Yr)

    prcc = {}
    for j in range(p):
        # Regress Xc[j] and Yc on all other Xc[k != j]
        others = [k for k in range(p) if k != j]
        m = len(others)
        # Normal equations (X_o^T X_o + 1e-8 I) beta = X_o^T target
        XtX = [[sum(Xc[others[a]][i] * Xc[others[b]][i] for i in range(n)) + (1e-8 if a == b else 0.0)
                for b in range(m)] for a in range(m)]
        Xtx = [sum(Xc[others[a]][i] * Xc[j][i] for i in range(n)) for a in range(m)]
        Xty = [sum(Xc[others[a]][i] * Yc[i] for i in range(n)) for a in range(m)]
        bx = solve_linear_system(XtX, Xtx)
        by = solve_linear_system(XtX, Xty)
        rx = [Xc[j][i] - sum(bx[a] * Xc[others[a]][i] for a in range(m)) for i in range(n)]
        ry = [Yc[i] - sum(by[a] * Xc[others[a]][i] for a in range(m)) for i in range(n)]
        num = sum(rx[i] * ry[i] for i in range(n))
        den = math.sqrt(sum(x * x for x in rx) * sum(y * y for y in ry))
        prcc[param_names[j]] = num / den if den > 1e-12 else 0.0
    return prcc


def analyze_gsa(out_dir: Path, report_dir: Path):
    rows = []
    for p in sorted(out_dir.glob("lhs_shard_*.json")):
        rows.extend(json.load(open(p)))
    rows.sort(key=lambda r: r["sample_id"])
    print(f"Loaded {len(rows)} LHS samples from {out_dir}")
    param_names = [p[0] for p in LHS_PARAMS]

    envelopes = {}
    prcc_table = {}
    for resp in RESPONSE_NAMES:
        vals = sorted(float(r[resp]) for r in rows if resp in r and not math.isnan(float(r[resp])))
        if not vals:
            continue
        def q(p_val):
            idx = p_val * (len(vals) - 1)
            lo = int(math.floor(idx))
            hi = min(len(vals) - 1, lo + 1)
            frac = idx - lo
            return vals[lo] * (1.0 - frac) + vals[hi] * frac
        envelopes[resp] = {
            "n": len(vals), "mean": sum(vals) / len(vals),
            "p05": q(0.05), "p25": q(0.25), "p50": q(0.50), "p75": q(0.75), "p95": q(0.95),
        }
        prcc_table[resp] = compute_prcc(rows, param_names, resp)
        top3 = sorted(prcc_table[resp].items(), key=lambda kv: abs(kv[1]), reverse=True)[:3]
        top_str = ", ".join(f"{k}={v:+.2f}" for k, v in top3)
        e = envelopes[resp]
        print(f"  {resp:<30}: med={e['p50']:7.3f} [p05={e['p05']:7.3f}, p95={e['p95']:7.3f}] | top PRCC: {top_str}")

    report_dir.mkdir(parents=True, exist_ok=True)
    with open(report_dir / "round2_gsa_summary.json", "w") as f:
        json.dump({"n_samples": len(rows), "params": LHS_PARAMS, "envelopes": envelopes, "prcc": prcc_table}, f, indent=2)

    # Also write CSV of all LHS samples
    if rows:
        fieldnames = ["sample_id"] + param_names + RESPONSE_NAMES
        with open(report_dir / "round2_gsa_samples.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, "") for k in fieldnames})
    print(f"Wrote GSA summary & CSV to {report_dir}")


def main():
    ap = argparse.ArgumentParser(description="Round 2 Disease-Only Global Sensitivity Analysis")
    ap.add_argument("binary", nargs="?", default="")
    ap.add_argument("--mode", choices=["lhs", "hu_ref", "analyze"], required=True)
    ap.add_argument("--repo-root", default=".")
    ap.add_argument("--agents", default="inputRealExample/agents1.json")
    ap.add_argument("--locations", default="inputRealExample/locations0.json")
    ap.add_argument("--samples", type=int, default=48)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--reps", type=int, default=8)
    ap.add_argument("--base-k", type=float, default=0.00083)
    ap.add_argument("--out-dir", default="results_r2")
    ap.add_argument("--report-dir", default="disease_parameter_review/round2/results")
    args = ap.parse_args()

    repo_root = Path(args.repo_root).resolve()
    out_dir = Path(args.out_dir)

    if args.mode == "analyze":
        analyze_gsa(out_dir, Path(args.report_dir))
        return

    agents_path = (repo_root / args.agents).resolve()
    locations_path = (repo_root / args.locations).resolve()

    if args.mode == "hu_ref":
        run_hungarian_reference(args.binary, repo_root, agents_path, locations_path, out_dir, args.reps, args.base_k)
        return

    # LHS mode
    shard_idx, shard_tot = [int(x) for x in args.shard.split("/")]
    all_samples = generate_lhs(args.samples)
    my_samples = [s for s in all_samples if s["sample_id"] % shard_tot == shard_idx]
    print(f"LHS shard {shard_idx}/{shard_tot}: running {len(my_samples)} of {args.samples} samples", flush=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_file = out_dir / f"lhs_shard_{shard_idx}.json"
    done = []
    for s in my_samples:
        rec = run_single_lhs_sample(args.binary, repo_root, agents_path, locations_path, s)
        done.append(rec)
        print(f"  Done sample {s['sample_id']:02d}: WT_GT={rec['e2_wt_gt_early']:.2f}d, "
              f"BA1_SI={rec['e2_ba1_si_late']:.2f}d, BA1/Delta={rec['e5_ba1_delta_ihr_all']:.3f}, "
              f"WardR={rec['e6_ba1_delta_ward_ratio_40_69']:.3f}", flush=True)
        with open(out_file, "w") as f:
            json.dump(done, f, indent=2)
    print(f"Finished shard {shard_idx}/{shard_tot} -> {out_file}", flush=True)


if __name__ == "__main__":
    main()
