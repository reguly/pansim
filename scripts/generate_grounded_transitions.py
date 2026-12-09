#!/usr/bin/env python3
"""
Generate literature-grounded PanSim transition matrices (`inputConfigFiles/progressions_grounded/`).

Grounded against `disease_parameter_review/COVID_PARAMETER_REVIEW.md` and
`disease_parameter_review/data/severity_recommended_parameters_ages.csv`:
- 7 explicit strain slots: [WT, Alpha, Delta, BA.1, BA.2, BA.5, XBB/JN.1]
- Strain-specific incubation (E+I1), symptomatic/onset-to-admission (I3/I4),
  ward stay (I5_h), ICU survivor & fatal stay (I6_h), post-ICU (R_h), and refractory (R)
- Age-varying ward stay multipliers (<30: 0.6, 30-59: 1.0, 60-69: 1.5, 70-79: 1.8, 80+: 2.0)
- Hospital maxlength >= 60 (90 for 70+) and discrete gamma shape parameters
- Literature asymptomatic shares (I1 -> I2) by age band
- Odds-scale age-adjusted comorbidity hazard ratios applied ONCE at hospitalization
  (diabetes 1.60, CVD 1.30, CKD 1.35, COPD 1.55) + 1.20 on P(death | ICU)
- Healthy baselines solved via bisection so synthetic-population-weighted averages
  (including male/female sex scaling from parameters_grounded.json) match
  seroprevalence-anchored population IHR, P(ICU|hosp), and P(death|ICU) targets
- Asymptomatic infectiousness weight states[I2].infectious = 0.45
"""

import argparse
import json
import os
from collections import defaultdict
from pathlib import Path

AGE_BANDS = [
    ("0-4", 0, 4),
    ("5-14", 5, 14),
    ("15-29", 15, 29),
    ("30-59", 30, 59),
    ("60-69", 60, 69),
    ("70-79", 70, 79),
    ("80+", 80, 200),
]

# Recommended asymptomatic share P(I2 | infected) by age band
# Round 2 P14: aligned to Wang et al. (2023) age curve (peak 36.2% [26.0-46.5] at 13.5y
# falling monotonically to 8.1% [3.4-12.7] at 90.5y; pop-weighted ~30.5% overall).
# Healthy h0 is re-solved via bisection so population IHR and IFR remain invariant.
P_ASYMPT = {
    "0-4": 0.44,
    "5-14": 0.44,
    "15-29": 0.38,
    "30-59": 0.30,
    "60-69": 0.22,
    "70-79": 0.16,
    "80+": 0.12,
}

# Population-average ancestral-strain severity targets (severity_recommended_parameters_ages.csv)
# Note: Herrera critical = ICU or out-of-ICU death, matching PanSim I6_h as sole death pathway.
# target_IFR for 30+ uses the multi-study mean (Herrera, Levin, IHME); for <30 uses Herrera consistent with IHR*xi*mu.
# Care-home note: the 70-79 (5.0%) and 80+ (15.5%) IFR targets are care-home-inclusive (higher than
# community-only estimates such as O'Driscoll et al. 2021 ~8.3% at 80+), which is consistent with
# PanSim explicitly representing nursing-home residents (locType == 22).
# Population weights: healthy baselines are solved against the EHIS 2019-calibrated Szeged
# `agents1.json` population weights (generated via `scripts/update_agents_comorbidities.py`).
# Re-run this script whenever `agents1.json` comorbidity prevalences change so population IHR/IFR
# stays anchored to the seroprevalence targets.
SEVERITY_TARGETS = {
    "0-4":   {"IHR": 0.000821, "P_icu_hosp": 0.079046, "P_death_icu": 0.054634, "IFR": 0.000004},
    "5-14":  {"IHR": 0.001477, "P_icu_hosp": 0.095158, "P_death_icu": 0.072219, "IFR": 0.000010},
    "15-29": {"IHR": 0.003923, "P_icu_hosp": 0.129737, "P_death_icu": 0.114819, "IFR": 0.000058},
    "30-59": {"IHR": 0.024551, "P_icu_hosp": 0.245473, "P_death_icu": 0.296612, "IFR": 0.002386},
    "60-69": {"IHR": 0.087829, "P_icu_hosp": 0.358083, "P_death_icu": 0.476656, "IFR": 0.015475},
    "70-79": {"IHR": 0.170182, "P_icu_hosp": 0.470547, "P_death_icu": 0.675925, "IFR": 0.050174},
    "80+":   {"IHR": 0.303505, "P_icu_hosp": 0.620995, "P_death_icu": 0.930420, "IFR": 0.155033},
}

# Adjusted comorbidity HRs applied on odds scale at hospitalization and P(death | ICU)
# Calibrated jointly in Round 2 (Experiment E1) to match both Williamson et al. (2020)
# population-level total COVID-19 death HRs (P1: DM ~1.5, CVD ~1.3 [CHD 1.17 + stroke 2.16 composite],
# CKD 1.4-2.0, COPD ~1.5) and Henkens et al. (2022) in-hospital conditional mortality ORs.
# Class "5" (multimorbid, >=2 conditions) receives a capped combined HR (hosp 2.00, death 2.40 -> ~2.0-2.1x total death)
# so single-condition classes 1..4 remain pure and within-age-band risk stratification is preserved.
# Hypertension is intentionally omitted (P2: strong age inversion in Williamson 2020, HR 3.10 -> 0.73).
NUM_PRECOND_CLASSES = 6
COMORB_HR_HOSP = {
    "0": 1.00,  # healthy
    "1": 1.45,  # diabetes (single condition)
    "2": 1.25,  # cardiovascular disease (CHD/angina + MI + stroke composite)
    "3": 1.50,  # CKD (mixed EHIS kidney problems)
    "4": 1.45,  # COPD / chronic respiratory excl. asthma
    "5": 2.00,  # multimorbid (>=2 chronic conditions, capped combined HR)
}
COMORB_HR_DEATH = {
    "0": 1.00,
    "1": 1.75,
    "2": 1.35,
    "3": 2.00,
    "4": 1.60,
    "5": 2.40,
}

# Ward length-of-stay age multipliers (Round 2 P12: Tobin et al. 2023 Delta age gradient
# 70+ ~ 3.4x ages 0-39 and ~ 2.1x ages 40-69)
WARD_LOS_AGE_MULT = {
    "0-4": 0.45,
    "5-14": 0.45,
    "15-29": 0.45,
    "30-59": 0.90,
    "60-69": 1.40,
    "70-79": 2.00,
    "80+": 2.35,
}

# Admission-to-death age multiplier (shorter in 80+, Faes 2020)
DEATH_LOS_AGE_MULT = {
    "0-4": 1.0,
    "5-14": 1.0,
    "15-29": 1.0,
    "30-59": 1.0,
    "60-69": 1.0,
    "70-79": 0.9,
    "80+": 0.75,
}

# Normalized sex multipliers matching parameters_grounded.json
# Round 2 P3: M/F = 1.24 hosp, 1.21 ICU, 1.10 death -> 1.650 per-infection IFR
# (slightly above Williamson 2020 population-level 1.59 [1.53-1.65]).
SEX_HOSP = {"F": 0.892857, "M": 1.107143}
SEX_ICU = {"F": 0.904977, "M": 1.095023}
SEX_DEATH = {"F": 0.952381, "M": 1.047619}

# Precomputed band comorbidity weights and male shares from the EHIS 2019-updated Szeged synthetic
# population (`inputRealExample/agents1.json`, sha256 eea1fcb1418cd1cac09e9108fecf3d8705b5279a5fa571ac06979f53155e1767,
# generated by `scripts/update_agents_comorbidities.py --multimorbid-mode class5`, non-tourist residents typeID != 9).
# Embedded so clean clones without the untracked `agents1.json` can still regenerate all 43 committed
# JSONs byte-for-byte.
SZEGED_AGENTS1_WEIGHTS = {
    "0-4":   {"0": 1.0, "1": 0.0, "2": 0.0, "3": 0.0, "4": 0.0, "5": 0.0},
    "5-14":  {"0": 1.0, "1": 0.0, "2": 0.0, "3": 0.0, "4": 0.0, "5": 0.0},
    "15-29": {"0": 0.9728213977566867, "1": 0.010912043851190174, "2": 0.0009896970004567832,
              "3": 0.0027660762320458815, "4": 0.00888189615794549, "5": 0.003628889001674872},
    "30-59": {"0": 0.9025205181580727, "1": 0.034420121716763235, "2": 0.011893239283488684,
              "3": 0.008684583869214145, "4": 0.020034207979210035, "5": 0.022447328993251216},
    "60-69": {"0": 0.7220630372492837, "1": 0.10596778974409644, "2": 0.05202055132892007,
              "3": 0.009188815334453118, "4": 0.021242960181800216, "5": 0.0895168461614465},
    "70-79": {"0": 0.6599819738621, "1": 0.08675078864353312, "2": 0.09215863001351961,
              "3": 0.012843623253717891, "4": 0.01900255370286916, "5": 0.12926243052426018},
    "80+":   {"0": 0.6328938237335184, "1": 0.07760814249363868, "2": 0.10467268100855887,
              "3": 0.017117742308582004, "4": 0.018505667360629194, "5": 0.14920194309507286},
}
SZEGED_AGENTS1_MALE_SHARE = {
    "0-4":   0.4966334894613583,
    "5-14":  0.49190460194827007,
    "15-29": 0.4981474902299142,
    "30-59": 0.500881717293592,
    "60-69": 0.5023713071830846,
    "70-79": 0.49519302989334535,
    "80+":   0.5018505667360629,
}


def odds_scale(p: float, hr: float) -> float:
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    return (hr * p) / (1.0 - p + hr * p)


def measure_population_weights(agents_path: Path, skip_tourists: bool = True):
    with open(agents_path) as f:
        data = json.load(f)
    people = data["people"] if "people" in data else data
    counts = defaultdict(lambda: defaultdict(int))
    sex_counts = defaultdict(lambda: defaultdict(int))
    for p in people:
        if skip_tourists and p.get("typeID") == 9:
            continue
        age = p["age"]
        band = None
        for name, lo, hi in AGE_BANDS:
            if lo <= age <= hi:
                band = name
                break
        if band is None:
            continue
        counts[band][str(p["preCond"])] += 1
        sex_counts[band][str(p["sex"])] += 1

    weights = {}
    male_share = {}
    for name, _, _ in AGE_BANDS:
        tot = sum(counts[name].values())
        if tot == 0:
            weights[name] = {str(c): (1.0 if c == 0 else 0.0) for c in range(NUM_PRECOND_CLASSES)}
            male_share[name] = 0.5
        else:
            weights[name] = {str(c): counts[name][str(c)] / tot for c in range(NUM_PRECOND_CLASSES)}
            male_share[name] = sex_counts[name]["M"] / tot
    return weights, male_share


def solve_healthy_baseline(target_prob: float, band_weights: dict, hr_map: dict,
                           male_frac: float, sex_mults: dict) -> float:
    """Solve for healthy baseline b in (0, 1) so pop-weighted mean of min(1, sex*odds(b, HR_c)) == target_prob."""
    def eval_mean(b: float) -> float:
        total = 0.0
        for c, w in band_weights.items():
            if w <= 0.0:
                continue
            pc = odds_scale(b, hr_map[c])
            p_f = min(1.0, pc * sex_mults["F"])
            p_m = min(1.0, pc * sex_mults["M"])
            total += w * ((1.0 - male_frac) * p_f + male_frac * p_m)
        return total

    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if eval_mean(mid) < target_prob:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def solve_healthy_mu_for_ifr(target_ifr: float, p_sympt: float, h0: float, target_xi: float,
                             band_weights: dict, male_frac: float) -> float:
    """Solve for healthy baseline mu0 so the exact population-weighted joint IFR matches target_ifr."""
    def eval_ifr(mu0: float) -> float:
        total = 0.0
        for c, w in band_weights.items():
            if w <= 0.0:
                continue
            hc = odds_scale(h0, COMORB_HR_HOSP[c])
            muc = odds_scale(mu0, COMORB_HR_DEATH[c])
            for sex_label, sex_w in (("F", 1.0 - male_frac), ("M", male_frac)):
                h_eff = min(1.0, hc * SEX_HOSP[sex_label])
                xi_eff = min(1.0, target_xi * SEX_ICU[sex_label])
                mu_eff = min(1.0, muc * SEX_DEATH[sex_label])
                total += w * sex_w * p_sympt * h_eff * xi_eff * mu_eff
        return total

    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if eval_ifr(mid) < target_ifr:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def build_state_list(band_name: str, precond: str, p_asym: float, h_cond: float, xi: float, mu: float,
                     wt_e_avg: float = 3.0, wt_i1_avg: float = 2.0):
    ward_mult = WARD_LOS_AGE_MULT[band_name]
    death_mult = DEATH_LOS_AGE_MULT[band_name]
    ward_max = 90.0 if band_name in ("70-79", "80+") else 60.0

    # 7 strains: [WT, Alpha, Delta, BA.1, BA.2, BA.5, XBB/JN.1]
    # E + I1 preserves exact literature incubation [5.0 (sens 6.5), 5.0, 4.5, 3.6, 3.9, 3.5, 3.5] d,
    # with I1 calibrated jointly against emergent presymptomatic transmission share (0.45-0.55)
    # and generation/serial intervals under PanSim's symptomatic stay-home mobility.
    e_avg = [wt_e_avg, 3.0, 2.5, 2.0, 2.3, 2.0, 2.0]
    e_max = [12.0 if wt_e_avg > 3.5 else 10.0, 10.0, 10.0, 8.0, 8.0, 8.0, 8.0]
    i1_avg = [wt_i1_avg, 2.0, 2.0, 1.6, 1.6, 1.5, 1.5]
    i1_max = [10.0, 10.0, 10.0, 8.0, 8.0, 8.0, 8.0]
    i2_avg = [3.5] * 7
    i2_max = [10.0] * 7
    i34_avg = [4.5, 4.5, 4.5, 5.0, 5.0, 5.0, 5.0]
    i34_max = [10.0] * 7
    # Round 2 P10: BA.1/BA.2 ward stay 4.8 d = 0.60x Delta 8.0 d (Tobin 2023 target 0.55-0.65)
    ward_base = [9.0, 9.0, 8.0, 4.8, 4.8, 4.4, 4.4]
    i5_avg = [round(v * ward_mult, 3) for v in ward_base]
    i5_max = [ward_max] * 7
    i6_surv_avg = [11.0, 11.0, 10.0, 5.5, 5.5, 5.5, 5.5]
    i6_death_base = [10.0, 10.0, 10.0, 7.0, 7.0, 7.0, 7.0]
    i6_death_avg = [round(v * death_mult, 3) for v in i6_death_base]
    i6_max = [ward_max] * 7
    rh_avg = [8.0, 8.0, 8.0, 5.0, 5.0, 5.0, 5.0]
    rh_max = [45.0] * 7
    r_avg = [21.0] * 7
    r_max = [60.0] * 7

    p_sympt = 1.0 - p_asym
    p_i3 = round(0.5 * p_sympt, 10)
    p_i4 = round(p_sympt - p_i3, 10)
    p_i2 = round(1.0 - p_i3 - p_i4, 10)

    p_i5 = round(h_cond * (1.0 - xi), 10)
    p_i6 = round(h_cond * xi, 10)
    p_r_from_sympt = round(1.0 - p_i5 - p_i6, 10)

    p_d1 = round(mu, 10)
    p_rh = round(1.0 - p_d1, 10)

    return {
        "states": [
            {
                "stateName": "S",
                "avgLength": [-1.0] * 7,
                "maxlength": [-1.0] * 7,
                "progressions": [],
            },
            {
                "stateName": "E",
                "avgLength": e_avg,
                "maxlength": e_max,
                "shape": [2.5] * 7,
                "progressions": [{"name": "I1", "chance": 1.0, "isBadProgression": True}],
            },
            {
                "stateName": "I1",
                "avgLength": i1_avg,
                "maxlength": i1_max,
                "shape": [2.5] * 7,
                "progressions": [
                    {"name": "I2", "chance": p_i2, "isBadProgression": False},
                    {"name": "I3", "chance": p_i3, "isBadProgression": True},
                    {"name": "I4", "chance": p_i4, "isBadProgression": True},
                ],
            },
            {
                "stateName": "I2",
                "avgLength": i2_avg,
                "maxlength": i2_max,
                "shape": [2.0] * 7,
                "progressions": [{"name": "R", "chance": 1.0, "isBadProgression": False}],
            },
            {
                "stateName": "I3",
                "avgLength": i34_avg,
                "maxlength": i34_max,
                "shape": [1.5] * 7,
                "progressions": [
                    {"name": "I5_h", "chance": p_i5, "isBadProgression": True},
                    {"name": "I6_h", "chance": p_i6, "isBadProgression": True},
                    {"name": "R", "chance": p_r_from_sympt, "isBadProgression": False},
                ],
            },
            {
                "stateName": "I4",
                "avgLength": i34_avg,
                "maxlength": i34_max,
                "shape": [1.5] * 7,
                "progressions": [
                    {"name": "I5_h", "chance": p_i5, "isBadProgression": True},
                    {"name": "I6_h", "chance": p_i6, "isBadProgression": True},
                    {"name": "R", "chance": p_r_from_sympt, "isBadProgression": False},
                ],
            },
            {
                "stateName": "I5_h",
                "avgLength": i5_avg,
                "maxlength": i5_max,
                "shape": [1.3] * 7,
                "progressions": [{"name": "R", "chance": 1.0, "isBadProgression": False}],
            },
            {
                "stateName": "I6_h",
                "avgLength": i6_surv_avg,
                "maxlength": i6_max,
                "shape": [1.3] * 7,
                "deathAvgLength": i6_death_avg,
                "deathMaxLength": i6_max,
                "progressions": [
                    {"name": "R_h", "chance": p_rh, "isBadProgression": False},
                    {"name": "D1", "chance": p_d1, "isBadProgression": True},
                ],
            },
            {
                "stateName": "R_h",
                "avgLength": rh_avg,
                "maxlength": rh_max,
                "shape": [1.5] * 7,
                "progressions": [{"name": "R", "chance": 1.0, "isBadProgression": False}],
            },
            {
                "stateName": "R",
                "avgLength": r_avg,
                "maxlength": r_max,
                "shape": [2.0] * 7,
                "progressions": [{"name": "S", "chance": 1.0, "isBadProgression": False}],
            },
            {
                "stateName": "D1",
                "avgLength": [-1.0] * 7,
                "maxlength": [-1.0] * 7,
                "progressions": [],
            },
            {
                "stateName": "D2",
                "avgLength": [-1.0] * 7,
                "maxlength": [-1.0] * 7,
                "progressions": [],
            },
        ]
    }


def main():
    parser = argparse.ArgumentParser(description="Generate grounded PanSim progression matrices")
    parser.add_argument("--agents", default="inputRealExample/agents1.json",
                        help="Synthetic population file used to compute band precondition prevalences "
                             "(falls back to embedded Szeged agents1.json weights if absent)")
    parser.add_argument("--use-embedded-weights", action="store_true",
                        help="Use embedded Szeged agents1.json prevalence weights without reading --agents")
    parser.add_argument("--out", default="inputConfigFiles/progressions_grounded",
                        help="Output directory for transition_config.json and transition_illness*.json")
    parser.add_argument("--i2-infectious", type=float, default=0.45,
                        help="Asymptomatic (I2) relative infectiousness weight (default 0.45)")
    parser.add_argument("--wt-e-avg", type=float, default=3.0,
                        help="Ancestral (WT) latent E mean duration in days (default 3.0; E3 6.5d sensitivity uses 4.0)")
    parser.add_argument("--wt-i1-avg", type=float, default=2.0,
                        help="Ancestral (WT) presymptomatic I1 mean duration in days (default 2.0; E3 6.5d sensitivity uses 2.5)")
    args = parser.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    agents_path = Path(args.agents)
    if args.use_embedded_weights or not agents_path.exists():
        if not args.use_embedded_weights:
            print(f"Note: {agents_path} not found; using embedded Szeged agents1.json prevalence weights "
                  "(sha256 eea1fcb1418cd1ca...).")
        weights = SZEGED_AGENTS1_WEIGHTS
        male_share = SZEGED_AGENTS1_MALE_SHARE
    else:
        weights, male_share = measure_population_weights(agents_path, skip_tourists=True)

    transition_matrices_index = []
    print(f"{'Band':<7} {'PopComorb':>9} {'TargetIHR':>10} {'AchievIHR':>10} {'TargetIFR':>10} {'AchievIFR':>10} {'HealthyH':>9} {'HealthyMu':>9}")

    for band_idx, (band_name, age_lo, age_hi) in enumerate(AGE_BANDS, start=1):
        p_asym = P_ASYMPT[band_name]
        p_sympt = 1.0 - p_asym
        tgt = SEVERITY_TARGETS[band_name]
        target_h_given_sympt = tgt["IHR"] / p_sympt
        target_xi = tgt["P_icu_hosp"]
        target_mu = tgt["P_death_icu"]

        # Solve healthy baseline h0 (exact IHR) and mu0 (exact joint IFR accounting for sex/comorbidity covariance)
        h0 = solve_healthy_baseline(target_h_given_sympt, weights[band_name], COMORB_HR_HOSP,
                                    male_share[band_name], SEX_HOSP)
        mu0 = solve_healthy_mu_for_ifr(tgt["IFR"], p_sympt, h0, target_xi,
                                       weights[band_name], male_share[band_name])

        # Verify achieved population-average IHR and IFR
        ach_ihr = 0.0
        ach_ifr = 0.0
        m = male_share[band_name]
        for c in range(NUM_PRECOND_CLASSES):
            ck = str(c)
            hc = odds_scale(h0, COMORB_HR_HOSP[ck])
            muc = odds_scale(mu0, COMORB_HR_DEATH[ck])
            fname = f"transition_illness{c}_{band_idx}.json"
            doc = build_state_list(band_name, ck, p_asym, hc, target_xi, muc,
                                   wt_e_avg=args.wt_e_avg, wt_i1_avg=args.wt_i1_avg)
            with open(out_dir / fname, "w") as f:
                json.dump(doc, f, indent=2)
            transition_matrices_index.append({
                "fileName": fname,
                "age": [age_lo, age_hi],
                "preCond": ck,
            })

            w = weights[band_name][ck]
            for sex_label, sex_w in (("F", 1.0 - m), ("M", m)):
                h_eff = min(1.0, hc * SEX_HOSP[sex_label])
                xi_eff = min(1.0, target_xi * SEX_ICU[sex_label])
                mu_eff = min(1.0, muc * SEX_DEATH[sex_label])
                ihr_cs = p_sympt * h_eff
                ifr_cs = ihr_cs * xi_eff * mu_eff
                ach_ihr += w * sex_w * ihr_cs
                ach_ifr += w * sex_w * ifr_cs

        tgt_ifr = tgt["IFR"]
        pop_comorb = 1.0 - weights[band_name]["0"]
        print(f"{band_name:<7} {pop_comorb*100:8.2f}% {tgt['IHR']:10.6f} {ach_ihr:10.6f} {tgt_ifr:10.6f} {ach_ifr:10.6f} {h0:9.5f} {mu0:9.5f}")

    config = {
        "stateInformation": {
            "stateNames": ["S", "E", "I1", "I2", "I3", "I4", "I5_h", "I6_h", "R_h", "R", "D1", "D2"],
            "firstInfectedState": "E",
            "nonCOVIDDeadState": "D2",
            "susceptibleStates": ["S"],
            "infectedStates": ["E", "I1", "I2", "I3", "I4", "I5_h", "I6_h"],
        },
        "transitionMatrices": transition_matrices_index,
        "states": [
            {"stateName": "S",    "WB": "W", "infectious": 0.0,                "accuracyPCR": 0.0, "accuracyAntigen": 0.0},
            {"stateName": "E",    "WB": "W", "infectious": 0.0,                "accuracyPCR": 1.0, "accuracyAntigen": 0.25},
            {"stateName": "I1",   "WB": "W", "infectious": 1.0,                "accuracyPCR": 1.0, "accuracyAntigen": 0.5},
            {"stateName": "I2",   "WB": "W", "infectious": args.i2_infectious, "accuracyPCR": 1.0, "accuracyAntigen": 0.5},
            {"stateName": "I3",   "WB": "N", "infectious": 1.0,                "accuracyPCR": 1.0, "accuracyAntigen": 0.5},
            {"stateName": "I4",   "WB": "M", "infectious": 1.0,                "accuracyPCR": 1.0, "accuracyAntigen": 0.5},
            {"stateName": "I5_h", "WB": "S", "infectious": 0.1,                "accuracyPCR": 1.0, "accuracyAntigen": 0.1},
            {"stateName": "I6_h", "WB": "S", "infectious": 0.1,                "accuracyPCR": 1.0, "accuracyAntigen": 0.1},
            {"stateName": "R_h",  "WB": "S", "infectious": 0.0,                "accuracyPCR": 0.0, "accuracyAntigen": 0.0},
            {"stateName": "R",    "WB": "W", "infectious": 0.0,                "accuracyPCR": 0.0, "accuracyAntigen": 0.0},
            {"stateName": "D1",   "WB": "D", "infectious": 0.0,                "accuracyPCR": 0.0, "accuracyAntigen": 0.0},
            {"stateName": "D2",   "WB": "D", "infectious": 0.0,                "accuracyPCR": 0.0, "accuracyAntigen": 0.0},
        ],
    }
    with open(out_dir / "transition_config.json", "w") as f:
        json.dump(config, f, indent=2)
    print(f"Wrote grounded transition matrices to {out_dir}")


if __name__ == "__main__":
    main()
