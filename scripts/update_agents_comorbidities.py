#!/usr/bin/env python3
"""
Update PanSim synthetic population (`agents1.json`) comorbidities to match Hungarian
EHIS 2019 age- and sex-stratified prevalence targets (`hu_comorbidity_targets_pansim_age_bands.csv`),
with correlated multi-condition sampling calibrated to Ulambayar et al. (2023).

Design decisions (PanSim v2.0, see `docs/V2_DISEASE_MODEL.md`):
  1. Flag definition (PanSim classes 0..4, matching `parameters.json` and `parameters_grounded.json`):
       0: healthy
       1: diabetes                          (EHIS 2019 `diabetes`)
       2: cardiovascular                    (EHIS 2019 union of `chronic_angina_CHD`,
                                             `heart_attack`, `stroke` via within-CVD copula)
       3: chronic kidney disease            (EHIS 2019 `kidney_problems`)
       4: COPD / chronic lower respiratory  (EHIS 2019 `chronic_lower_resp_excl_asthma`)
     Hypertension is intentionally excluded (age-inverting HR in Williamson et al. 2020:
     3.10 at 18-39 falling to 0.73 at 80+; never model as a flat HR).
     Ages < 15 are set to 0% (EHIS starts at age 15; flagged in summary output).
  2. Joint correlation structure:
     1-factor equicorrelated Gaussian copula across the 4 chronic conditions, calibrated
     so population-level P(CVD | diabetes) among 15+ residents matches Ulambayar et al.
     (2023) EHIS 2019 Hungary (20.4%: Table 1, 2019 column, 111 of 545; the table's 29.4% is a misprint,
     as its components - heart attack 6.9%, stroke 5.9%, coronary disease 11.3% - sum to only 24.1%).
  3. Multimorbidity mapping:
     Default `dominant`: assigns the highest-risk present condition (priority 1,4,3,2 =
     DM > COPD > CKD > CVD), preserving 100% backward compatibility with PanSim's 5-class
     `0..4` schema (`parameters.json`, `parameters_grounded.json`, `otherDisease()`).
     Optional `class5`: assigns class `"5"` to agents with >=2 conditions for exploratory
     multimorbid-class studies.
  4. Nursing-home residents (`locType == 22`):
     EHIS covers community-dwelling adults. Agents whose home location (`locations` entry
     with `typeID == 2`) is a `locType == 22` nursing home receive a labelled sensitivity
     multiplier (`--care-home-mult`, default 1.25; range 1.0-1.5), leaving staff (`typeID == 4`)
     and visitors (`typeID == 7`) at community rates.

Every non-`preCond` field of every agent is preserved verbatim.
"""

import argparse
import csv
import hashlib
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path

ADULT_BANDS = [
    ("15-29", 15, 29),
    ("30-44", 30, 44),
    ("45-59", 45, 59),
    ("60-69", 60, 69),
    ("70-79", 70, 79),
    ("80+", 80, 200),
]

ALL_REPORT_BANDS = [
    ("0-4", 0, 4),
    ("5-14", 5, 14),
    ("15-29", 15, 29),
    ("30-44", 30, 44),
    ("45-59", 45, 59),
    ("60-69", 60, 69),
    ("70-79", 70, 79),
    ("80+", 80, 200),
]

PANSIM_BANDS = [
    ("0-4", 0, 4),
    ("5-14", 5, 14),
    ("15-29", 15, 29),
    ("30-39", 30, 39),
    ("40-49", 40, 49),
    ("50-59", 50, 59),
    ("60-69", 60, 69),
    ("70-79", 70, 79),
    ("80+", 80, 200),
]

COND_INDEX = {"1": 0, "2": 1, "3": 2, "4": 3}  # DM, CVD, CKD, COPD


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm_cdf(x: float) -> float:
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def norm_ppf(p: float) -> float:
    if p <= 0.0:
        return -12.0
    if p >= 1.0:
        return 12.0
    lo, hi = -10.0, 10.0
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if norm_cdf(mid) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def biv_norm_prob(p1: float, p2: float, rho: float) -> float:
    """Compute P(Z1 < Phi^-1(p1), Z2 < Phi^-1(p2)) for standard bivariate normal with corr rho."""
    if p1 <= 0.0 or p2 <= 0.0:
        return 0.0
    if p1 >= 1.0:
        return p2
    if p2 >= 1.0:
        return p1
    t1 = norm_ppf(p1)
    t2 = norm_ppf(p2)
    s = math.sqrt(max(1e-12, 1.0 - rho * rho))
    a = -8.0
    if t1 <= a:
        return 0.0
    n = 400
    h = (t1 - a) / n
    inv_s2p = 1.0 / math.sqrt(2.0 * math.pi)
    total = 0.0
    for i in range(n + 1):
        z = a + i * h
        w = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        total += w * inv_s2p * math.exp(-0.5 * z * z) * norm_cdf((t2 - rho * z) / s)
    return total * h / 3.0


def trivar_union_prob(p1: float, p2: float, p3: float, rho: float) -> float:
    """Union probability P(E1 U E2 U E3) under a 1-factor Gaussian copula with correlation rho."""
    if rho <= 0.0:
        return 1.0 - (1.0 - p1) * (1.0 - p2) * (1.0 - p3)
    ts = [norm_ppf(p) for p in (p1, p2, p3)]
    sr = math.sqrt(rho)
    s1 = math.sqrt(max(1e-12, 1.0 - rho))
    a, b = -8.0, 8.0
    n = 400
    h = (b - a) / n
    inv_s2p = 1.0 / math.sqrt(2.0 * math.pi)
    p_none = 0.0
    for i in range(n + 1):
        u = a + i * h
        w = 1.0 if (i == 0 or i == n) else (4.0 if i % 2 == 1 else 2.0)
        prod = 1.0
        for t in ts:
            prod *= (1.0 - norm_cdf((t - sr * u) / s1))
        p_none += w * inv_s2p * math.exp(-0.5 * u * u) * prod
    return 1.0 - p_none * h / 3.0


def load_ehis_targets(csv_path: Path) -> dict:
    ehis = {}
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            ehis[(row["sex"], row["condition"], row["pansim_age_band"])] = float(row["prevalence_pct"]) / 100.0
    return ehis


def load_care_home_ids(locations_path: Path) -> set:
    with open(locations_path) as f:
        data = json.load(f)
    places = data["places"] if "places" in data else data
    return {loc["ID"] for loc in places if loc.get("type") == 22}


def get_band(age: int, bands) -> str:
    for name, lo, hi in bands:
        if lo <= age <= hi:
            return name
    return ""


def build_cell_marginals(ehis: dict, rho_cvd: float, undiagnosed_dm_mult: float) -> dict:
    """Return {(sex, band): (p_dm, p_cvd, p_ckd, p_copd)} for sex in ('M', 'F', 'T')."""
    marginals = {}
    for sx in ("M", "F", "T"):
        for b, _, _ in ADULT_BANDS:
            p_dm = min(0.95, ehis[(sx, "diabetes", b)] * undiagnosed_dm_mult)
            p_cvd = trivar_union_prob(
                ehis[(sx, "chronic_angina_CHD", b)],
                ehis[(sx, "heart_attack", b)],
                ehis[(sx, "stroke", b)],
                rho_cvd,
            )
            p_ckd = ehis[(sx, "kidney_problems", b)]
            p_copd = ehis[(sx, "chronic_lower_resp_excl_asthma", b)]
            marginals[(sx, b)] = (p_dm, p_cvd, p_ckd, p_copd)
    return marginals


def solve_rho_cross(res_counts: dict, marginals: dict, target_cvd_given_dm: float) -> float:
    """Solve for equicorrelated copula rho_cross matching population P(CVD | DM) on 15+ residents."""
    def eval_p(rho: float) -> float:
        num = 0.0
        den = 0.0
        for (sx, b, ch_mult), n in res_counts.items():
            if n == 0:
                continue
            p_dm0, p_cvd0, _, _ = marginals[(sx, b)]
            p_dm = min(0.95, p_dm0 * ch_mult)
            p_cvd = min(0.95, p_cvd0 * ch_mult)
            num += n * biv_norm_prob(p_dm, p_cvd, rho)
            den += n * p_dm
        return num / den if den > 0 else 0.0

    p0 = eval_p(0.0)
    if target_cvd_given_dm <= p0:
        return 0.0
    lo, hi = 0.0, 0.98
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if eval_p(mid) < target_cvd_given_dm:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    parser = argparse.ArgumentParser(description="Update PanSim agents1.json comorbidities to EHIS 2019 targets")
    parser.add_argument("--input", default="inputRealExample/agents1.json.bak_orig",
                        help="Input agents JSON file (default: backed-up original agents1.json.bak_orig)")
    parser.add_argument("--output", default="inputRealExample/agents1.json",
                        help="Output updated agents JSON file (default: inputRealExample/agents1.json)")
    parser.add_argument("--in-place", action="store_true",
                        help="Allow overwriting --input when --input == --output")
    parser.add_argument("--locations", default="inputRealExample/locations0.json",
                        help="Locations JSON used to identify nursing-home places (locType == 22)")
    parser.add_argument("--ehis-csv",
                        default="inputConfigFiles/ehis2019_comorbidity_targets.csv",
                        help="EHIS 2019 prevalence targets CSV")
    parser.add_argument("--rho-cvd", type=float, default=0.50,
                        help="Within-CVD latent Gaussian correlation across angina/MI/stroke (default: 0.50)")
    parser.add_argument("--target-cvd-given-dm", type=float, default=0.204,
                        help="Target population P(CVD | diabetes) among 15+ residents (Ulambayar 2023 EHIS 2019: 0.204 = 111/545; the 29.4%% printed in its Table 1 is a misprint)")
    parser.add_argument("--rho-cross", type=float, default=None,
                        help="Override between-condition Gaussian copula correlation instead of solving to target")
    parser.add_argument("--care-home-mult", type=float, default=1.25,
                        help="Prevalence multiplier for nursing-home residents (entry typeID==2 in locType==22; default: 1.25)")
    parser.add_argument("--undiagnosed-dm-mult", type=float, default=1.0,
                        help="Sensitivity multiplier on EHIS self-reported diabetes (default: 1.0; NCD-RisC range 1.0-1.7)")
    parser.add_argument("--multimorbid-mode", choices=["dominant", "class5"], default="class5",
                        help="Mapping for >=2 conditions: 'class5' assigns dedicated multimorbid class '5' (default), 'dominant' keeps 0..4")
    parser.add_argument("--priority", default="3,1,4,2",
                        help="Dominant-condition priority order when --multimorbid-mode=dominant (default: 3,1,4,2 = CKD > DM > COPD > CVD)")
    parser.add_argument("--seed", type=int, default=20260409,
                        help="Deterministic PRNG seed (default: 20260409)")
    parser.add_argument("--summary-json", default="",
                        help="Optional path to write detailed JSON audit summary")
    args = parser.parse_args()

    in_path = Path(args.input).resolve()
    out_path = Path(args.output).resolve()
    if in_path == out_path and not args.in_place:
        raise SystemExit("Refusing to overwrite --input in place without --in-place flag.")

    priority = [s.strip() for s in args.priority.split(",") if s.strip()]
    if sorted(priority) != ["1", "2", "3", "4"]:
        raise SystemExit(f"Invalid --priority '{args.priority}': must be a permutation of 1,2,3,4")
    priority_idx = [(code, COND_INDEX[code]) for code in priority]

    ehis = load_ehis_targets(Path(args.ehis_csv))
    care_home_ids = load_care_home_ids(Path(args.locations))
    marginals = build_cell_marginals(ehis, args.rho_cvd, args.undiagnosed_dm_mult)

    in_sha = sha256_file(in_path)
    with open(in_path) as f:
        data = json.load(f)
    people = data["people"]

    # First pass: classify care-home residents (home entry typeID == 2 in locType == 22)
    # and count 15+ non-tourist residents by (sex, band, ch_mult) for exact copula calibration.
    is_care_home_res = []
    res_cell_counts = Counter()
    for p in people:
        ch = any(e.get("typeID") == 2 and e.get("locID") in care_home_ids for e in p.get("locations", []))
        is_care_home_res.append(ch)
        if p.get("typeID") != 9 and p["age"] >= 15:
            sx = p["sex"] if p["sex"] in ("M", "F") else "T"
            b = get_band(p["age"], ADULT_BANDS)
            ch_mult = args.care_home_mult if ch else 1.0
            res_cell_counts[(sx, b, ch_mult)] += 1

    if args.rho_cross is None:
        rho_cross = solve_rho_cross(res_cell_counts, marginals, args.target_cvd_given_dm)
    else:
        rho_cross = args.rho_cross

    # Precompute normal quantiles per (sx, band, ch_mult)
    thresholds = {}
    for sx in ("M", "F", "T"):
        for b, _, _ in ADULT_BANDS:
            for ch_flag, ch_mult in ((False, 1.0), (True, args.care_home_mult)):
                ps = [min(0.95, p0 * ch_mult) for p0 in marginals[(sx, b)]]
                thresholds[(sx, b, ch_flag)] = [norm_ppf(p) for p in ps]

    # Second pass: deterministically assign preCond via 1-factor Gaussian copula
    rng = random.Random(args.seed)
    sr = math.sqrt(max(0.0, rho_cross))
    s1 = math.sqrt(max(0.0, 1.0 - rho_cross))

    # Audit counters (for non-tourist residents typeID != 9)
    res_band_n = Counter()
    res_band_sex_n = Counter()
    res_band_pre = defaultdict(Counter)
    res_band_sex_pre = defaultdict(Counter)
    res_band_latent = defaultdict(lambda: [0, 0, 0, 0])
    res_band_cnt = defaultdict(Counter)  # number of latent conditions 0..4
    ch_band_n = Counter()
    ch_band_any = Counter()

    dm_total_15p = 0
    dm_and_cvd_15p = 0
    dm_70p = 0
    dm_and_ckd_70p = 0
    dm_by_band = Counter()

    pansim_band_pre = defaultdict(Counter)
    pansim_band_n = Counter()
    pansim_band_male = Counter()

    for idx, p in enumerate(people):
        age = p["age"]
        ch = is_care_home_res[idx]
        if age < 15:
            new_pre = "0"
            has = (False, False, False, False)
        else:
            sx = p["sex"] if p["sex"] in ("M", "F") else "T"
            b = get_band(age, ADULT_BANDS)
            ts = thresholds[(sx, b, ch)]
            u = rng.gauss(0.0, 1.0)
            has = tuple((sr * u + s1 * rng.gauss(0.0, 1.0)) < t for t in ts)
            n_cond = sum(has)
            if n_cond == 0:
                new_pre = "0"
            elif n_cond >= 2 and args.multimorbid_mode == "class5":
                new_pre = "5"
            else:
                new_pre = "0"
                for code, k in priority_idx:
                    if has[k]:
                        new_pre = code
                        break
        p["preCond"] = new_pre

        if p.get("typeID") != 9:
            rb = get_band(age, ALL_REPORT_BANDS)
            pb = get_band(age, PANSIM_BANDS)
            sx = p["sex"]
            res_band_n[rb] += 1
            res_band_sex_n[(rb, sx)] += 1
            res_band_pre[rb][new_pre] += 1
            res_band_sex_pre[(rb, sx)][new_pre] += 1
            for k in range(4):
                if has[k]:
                    res_band_latent[rb][k] += 1
            res_band_cnt[rb][sum(has)] += 1
            if ch:
                ch_band_n[rb] += 1
                if new_pre != "0":
                    ch_band_any[rb] += 1
            if age >= 15 and has[0]:
                dm_total_15p += 1
                dm_by_band[rb] += 1
                if has[1]:
                    dm_and_cvd_15p += 1
                if age >= 70:
                    dm_70p += 1
                    if has[2]:
                        dm_and_ckd_70p += 1
            pansim_band_n[pb] += 1
            pansim_band_pre[pb][new_pre] += 1
            if sx == "M":
                pansim_band_male[pb] += 1

    # Write output JSON using PanSim's native compact formatting
    with open(out_path, "w") as f:
        json.dump(data, f)
    out_sha = sha256_file(out_path)

    # Print comprehensive audit table
    classes = ["0", "1", "2", "3", "4"] + (["5"] if args.multimorbid_mode == "class5" else [])
    print(f"Input:  {in_path} (sha256 {in_sha})")
    print(f"Output: {out_path} (sha256 {out_sha})")
    print(f"Params: rho_cvd={args.rho_cvd:.3f}, rho_cross={rho_cross:.4f}, care_home_mult={args.care_home_mult:.2f}, "
          f"undiagnosed_dm_mult={args.undiagnosed_dm_mult:.2f}, mode={args.multimorbid_mode}, "
          f"priority={args.priority}, seed={args.seed}")
    print("\n=== Realized Residents (typeID != 9) by EHIS/Report Age Band ===")
    hdr = f"{'Band':<7} {'N':>6} {'Any%':>6} {'>=2c%':>6} | " + " ".join(f"{'c'+c+'%':>6}" for c in classes)
    hdr += " | {'latDM':>6} {'latCVD':>6} {'latCKD':>6} {'latCOPD':>7}"
    print(f"{'Band':<7} {'N':>6} {'Any%':>6} {'>=2c%':>6} | " + " ".join(f"{'c'+c+'%':>6}" for c in classes)
          + " |  latDM latCVD latCKD latCOPD")
    for b, _, _ in ALL_REPORT_BANDS:
        n = res_band_n[b]
        any_p = 100.0 * (n - res_band_pre[b]["0"]) / n
        multi_p = 100.0 * sum(v for k, v in res_band_cnt[b].items() if k >= 2) / n
        c_str = " ".join(f"{100.0 * res_band_pre[b][c] / n:6.2f}" for c in classes)
        lat = [100.0 * x / n for x in res_band_latent[b]]
        print(f"{b:<7} {n:6d} {any_p:6.2f} {multi_p:6.2f} | {c_str} | {lat[0]:6.2f} {lat[1]:6.2f} {lat[2]:6.2f} {lat[3]:7.2f}")

    print("\n=== Care-Home Residents (entry typeID==2 in locType==22) ===")
    for b in ("60-69", "70-79", "80+"):
        n = ch_band_n[b]
        if n:
            print(f"  {b:<6}: n={n:3d}, any_comorb={100.0*ch_band_any[b]/n:5.2f}%")

    cvd_given_dm = 100.0 * dm_and_cvd_15p / dm_total_15p if dm_total_15p else 0.0
    ckd_given_dm_70p = 100.0 * dm_and_ckd_70p / dm_70p if dm_70p else 0.0
    dm_share_60_69 = 100.0 * dm_by_band["60-69"] / dm_total_15p if dm_total_15p else 0.0
    dm_share_70p = 100.0 * (dm_by_band["70-79"] + dm_by_band["80+"]) / dm_total_15p if dm_total_15p else 0.0
    tot_15p = sum(res_band_n[b] for b, _, _ in ADULT_BANDS)
    print("\n=== Epidemiological Cross-Checks (15+ Residents) ===")
    print(f"  Latent diabetes prevalence (15+): {100.0*dm_total_15p/tot_15p:.2f}% (n={dm_total_15p}; EHIS 2019 Hungary: 8.9%)")
    print(f"  P(CVD | diabetes, 15+):           {cvd_given_dm:.2f}% (target {100.0 * args.target_cvd_given_dm:.1f}%; Ulambayar 2023 EHIS 2019: 20.4%)")
    print(f"  P(CKD | diabetes, 70+):           {ckd_given_dm_70p:.2f}% (Ladanyi 2023 NHIFM claims >70y: 14.85% [under-recorded])")
    print(f"  Diabetes age share 60-69 / 70+:   {dm_share_60_69:.1f}% / {dm_share_70p:.1f}% (Ladanyi 2023 NHIFM claims: 34.1% / 36.1%)")

    print("\n=== PanSim 7-Band Precondition Weights (for generate_grounded_transitions.py) ===")
    weights_out = {}
    male_out = {}
    for b, _, _ in PANSIM_BANDS:
        n = pansim_band_n[b]
        w = {c: pansim_band_pre[b][c] / n for c in classes}
        m = pansim_band_male[b] / n
        weights_out[b] = w
        male_out[b] = m
        print(f"  {b:<6}: any={100*(1-w['0']):5.2f}%, weights=" + ", ".join(f"{c}:{w[c]:.6f}" for c in classes))

    if args.summary_json:
        summary = {
            "input_path": str(in_path),
            "input_sha256": in_sha,
            "output_path": str(out_path),
            "output_sha256": out_sha,
            "parameters": {
                "rho_cvd": args.rho_cvd,
                "rho_cross": rho_cross,
                "target_cvd_given_dm": args.target_cvd_given_dm,
                "care_home_mult": args.care_home_mult,
                "undiagnosed_dm_mult": args.undiagnosed_dm_mult,
                "multimorbid_mode": args.multimorbid_mode,
                "priority": priority,
                "seed": args.seed,
            },
            "cross_checks": {
                "latent_dm_15p_pct": 100.0 * dm_total_15p / tot_15p,
                "cvd_given_dm_15p_pct": cvd_given_dm,
                "ckd_given_dm_70p_pct": ckd_given_dm_70p,
                "dm_age_share_60_69_pct": dm_share_60_69,
                "dm_age_share_70p_pct": dm_share_70p,
            },
            "pansim_band_weights": weights_out,
            "pansim_band_male_share": male_out,
            "report_bands": {
                b: {
                    "n": res_band_n[b],
                    "any_pct": 100.0 * (res_band_n[b] - res_band_pre[b]["0"]) / res_band_n[b],
                    "multimorbid_2plus_pct": 100.0 * sum(v for k, v in res_band_cnt[b].items() if k >= 2) / res_band_n[b],
                    "precond_pct": {c: 100.0 * res_band_pre[b][c] / res_band_n[b] for c in classes},
                    "latent_marginal_pct": {
                        "diabetes": 100.0 * res_band_latent[b][0] / res_band_n[b],
                        "cvd": 100.0 * res_band_latent[b][1] / res_band_n[b],
                        "ckd": 100.0 * res_band_latent[b][2] / res_band_n[b],
                        "copd": 100.0 * res_band_latent[b][3] / res_band_n[b],
                    },
                }
                for b, _, _ in ALL_REPORT_BANDS
            },
            "care_home_residents": {
                b: {"n": ch_band_n[b], "any_pct": 100.0 * ch_band_any[b] / ch_band_n[b]}
                for b in ("60-69", "70-79", "80+") if ch_band_n[b] > 0
            },
        }
        Path(args.summary_json).parent.mkdir(parents=True, exist_ok=True)
        with open(args.summary_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nWrote summary JSON to {args.summary_json}")


if __name__ == "__main__":
    main()
