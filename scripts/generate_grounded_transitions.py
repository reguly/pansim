#!/usr/bin/env python3
"""
Generate literature-grounded PanSim transition matrices (`inputConfigFiles/progressions_grounded/`).

Literature-grounded progression matrix generator for PanSim v2.0 (see `docs/V2_DISEASE_MODEL.md`):
- 7 explicit strain slots: [WT, Alpha, Delta, BA.1, BA.2, BA.5, XBB/JN.1]
- Strain-specific incubation (E+I1), symptomatic/onset-to-admission (I3/I4),
  ward stay (I5_h), ICU survivor & fatal stay (I6_h), post-ICU (R_h), and refractory (R)
- Age-varying ward stay multipliers (<30: 0.45, 30-39: 0.59, 40-59: 0.948, 60-69: 1.4, 70-79: 2.0, 80+: 2.35)
- Nine age bands: 0-4, 5-14, 15-29, 30-39, 40-49, 50-59, 60-69, 70-79, 80+ (54 matrices)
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
import hashlib
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

AGE_BANDS = [
    ("0-4", 0, 4),
    ("5-14", 5, 14),
    ("15-29", 15, 29),
    # HUPOP-S16: 30-59 split into decades. One risk for the whole band put 10 % of the model's
    # deaths under 50, against 2.9 % reported in Hungary from September 2020 to January 2021.
    ("30-39", 30, 39),
    ("40-49", 40, 49),
    ("50-59", 50, 59),
    ("60-69", 60, 69),
    ("70-79", 70, 79),
    ("80+", 80, 200),
]

# Recommended asymptomatic share P(I2 | infected) by age band
# Round 2 P14: aligned to Wang et al. (2023) age curve (peak 36.2% [26.0-46.5] at 13.5y
# falling monotonically to 8.1% [3.4-12.7] at 90.5y; pop-weighted ~30.5% overall).
# Healthy h0 is re-solved via bisection so population IHR and IFR remain invariant.
P_ASYMPT = {
    "0-4": 0.38,
    "5-14": 0.38,
    "15-29": 0.36,
    # HUPOP-S16: only the abstract of Wang et al. could be read, which gives the two ends of the
    # curve but no value inside 30-59. These three are interpolated
    # between the published neighbouring bands (0.36 at the 15-29 mean age 22.3, 0.22 at the
    # 60-69 mean age 64.7) on the logit scale, then scaled by 1.064 so that their mean over
    # Hungary's ages of 2021 is exactly the 0.30 of the band they replace.
    "30-39": 0.336,
    "40-49": 0.299,
    "50-59": 0.267,
    "60-69": 0.22,
    "70-79": 0.16,
    "80+": 0.12,
}

# Population-average ancestral-strain severity targets (severity_recommended_parameters_ages.csv)
# Note: Herrera critical = ICU or out-of-ICU death, matching PanSim I6_h as sole death pathway.
# target_IFR for 30+ uses the multi-study mean (Herrera, Levin, IHME); for <30 uses Herrera consistent with IHR*xi*mu.
# HUPOP-S16, bands 30-39, 40-49 and 50-59: the same three sources, read in full, by decade.
#   IHR  = Herrera-Esposito 2022 ISR (severe = admitted to hospital, or died outside it),
#   P_icu_hosp = that paper's ICR / ISR (critical = ICU, or died outside the ICU),
#   IFR  = mean of Herrera-Esposito, Levin 2020 and the COVID-19 Forecasting Team 2022,
# each averaged over the decade with Hungary's ages of 2021 rather than read at the midpoint.
# Against the single 30-59 band these move the band mean by -1.5 % (IHR), -0.4 % (ICR) and
# -4.2 % (IFR), all inside the 10 % the card allows. O'Driscoll 2021 (nursing-home deaths
# removed) and Pezzullo 2023 give lower IFRs, 0.032/0.100/0.260 and 0.011/0.035/0.123 %.
# P_death_icu is recorded for the reader only: this script never reads it, because mu0 is solved
# from IFR. The column therefore holds what the solved matrices actually give, IFR / (IHR *
# P_icu_hosp). Until HUPOP-S16 it held other numbers (0.2966 for 30-59, 0.9304 for 80+) that no
# matrix ever used.
# Care-home note: the 70-79 (5.0%) and 80+ (15.5%) IFR targets are care-home-inclusive (higher than
# community-only estimates such as O'Driscoll et al. 2021 ~8.3% at 80+), which is consistent with
# PanSim explicitly representing nursing-home residents (locType == 22).
# Population weights: healthy baselines are solved against the EHIS 2019-calibrated Szeged
# `agents1.json` population weights (generated via `scripts/update_agents_comorbidities.py`).
# Re-run this script whenever `agents1.json` comorbidity prevalences change so population IHR/IFR
# stays anchored to the seroprevalence targets.
SEVERITY_TARGETS = {
    "0-4":   {"IHR": 0.000821, "P_icu_hosp": 0.079046, "P_death_icu": 0.061600, "IFR": 0.000004},
    "5-14":  {"IHR": 0.001477, "P_icu_hosp": 0.095158, "P_death_icu": 0.071100, "IFR": 0.000010},
    "15-29": {"IHR": 0.003923, "P_icu_hosp": 0.129737, "P_death_icu": 0.114000, "IFR": 0.000058},
    "30-39": {"IHR": 0.009784, "P_icu_hosp": 0.173200, "P_death_icu": 0.328700, "IFR": 0.000557},
    "40-49": {"IHR": 0.020870, "P_icu_hosp": 0.221400, "P_death_icu": 0.371800, "IFR": 0.001718},
    "50-59": {"IHR": 0.042006, "P_icu_hosp": 0.281200, "P_death_icu": 0.392000, "IFR": 0.004630},
    "60-69": {"IHR": 0.087829, "P_icu_hosp": 0.358083, "P_death_icu": 0.492100, "IFR": 0.015475},
    "70-79": {"IHR": 0.170182, "P_icu_hosp": 0.470547, "P_death_icu": 0.626600, "IFR": 0.050174},
    "80+":   {"IHR": 0.303505, "P_icu_hosp": 0.620995, "P_death_icu": 0.822600, "IFR": 0.155033},
}

# Adjusted comorbidity HRs applied on odds scale at hospitalization and P(death | ICU)
# Calibrated jointly to match Williamson et al. (2020) (CHD 1.17, DM ~1.5, CKD 1.4-2.0, COPD ~1.5),
# Li et al. (2022, Neurol Sci, 47 studies, N=7.27M; stroke-specific adjusted pooled 1.30 [1.16-1.44]),
# and Henkens et al. (2022) in-hospital conditional mortality ORs.
# Class "5" (multimorbid, >=2 conditions) receives a capped combined HR (hosp 2.00, death 2.40 -> ~2.1x total death)
# so single-condition classes 1..4 remain pure and within-age-band risk stratification is preserved.
# Hypertension is intentionally omitted (strong age inversion in Williamson 2020, HR 3.10 -> 0.73).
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
# HUPOP-S16: Tobin's groups are 0-39, 40-69 and 70+, so the paper puts one step inside the old
# 30-59 band, at 40: ward-to-discharge 3.60 d below 40 against 5.78 d from 40 to 69, a factor of
# 1.606. The three values below carry that step and keep the mean stay per ward admission of
# ages 30-59 where it was, at 0.90 (weights: Hungary's ages of 2021 times IHR times 1 - P_icu_hosp).
# Tobin's grouping would also join 30-39 to the bands below 30, which PanSim keeps at 0.45;
# changing that would move ward occupancy and is not part of this card.
WARD_LOS_AGE_MULT = {
    "0-4": 0.45,
    "5-14": 0.45,
    "15-29": 0.45,
    "30-39": 0.590,
    "40-49": 0.948,
    "50-59": 0.948,
    "60-69": 1.40,
    "70-79": 2.00,
    "80+": 2.35,
}

# Admission-to-death age multiplier (shorter in 80+, Faes 2020)
# HUPOP-S16: Faes groups ages as <20, 20-60, 60-80 and 80+, so it says nothing about differences
# inside 30-59; all three new bands keep the 1.0 of the band they replace. (Its median time to death
# is 12.1 d at 20-60 and 6.7 d at 60-80, a step that the 1.0 of 60-69 does not carry.)
DEATH_LOS_AGE_MULT = {
    "0-4": 1.0,
    "5-14": 1.0,
    "15-29": 1.0,
    "30-39": 1.0,
    "40-49": 1.0,
    "50-59": 1.0,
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
# population (`inputRealExample/agents1.json`, sha256 f8f976fe340d1478291c5eafd8138b945467ffeebc5b9d7128800959ba1dbb4f,
# generated by `scripts/update_agents_comorbidities.py --multimorbid-mode class5` with P(CVD | diabetes) = 0.204, non-tourist residents typeID != 9).
# Embedded so clean clones without the untracked `agents1.json` can still regenerate all 43 committed
# JSONs byte-for-byte.
SZEGED_AGENTS1_WEIGHTS = {
    "0-4":  {"0": 1.0, "1": 0.0, "2": 0.0, "3": 0.0, "4": 0.0, "5": 0.0},
    "5-14": {"0": 1.0, "1": 0.0, "2": 0.0, "3": 0.0, "4": 0.0, "5": 0.0},
    "15-29":{"0": 0.970283713140131, "1": 0.012637669390448155, "2": 0.0017002486930924226,
              "3": 0.003781150078668223, "4": 0.00974470892757448, "5": 0.0018525097700857738},
    # HUPOP-S16: the three decades carry the comorbidity mix recorded for the 30-59 band they
    # replace. That is the assumption the single band already made inside itself; agents1.json is
    # not in the repository, so the mix cannot be measured by decade here. Refining it by decade
    # (EHIS gives 30-44 and 45-59) would change the matrices of these bands again and is a
    # separate piece of work.
    "30-39":{"0": 0.8907598679412896, "1": 0.04033359409183119, "2": 0.015963723631349357,
              "3": 0.012118640696888134, "4": 0.02508585142069185, "5": 0.015738322217949907},
    "40-49":{"0": 0.8907598679412896, "1": 0.04033359409183119, "2": 0.015963723631349357,
              "3": 0.012118640696888134, "4": 0.02508585142069185, "5": 0.015738322217949907},
    "50-59":{"0": 0.8907598679412896, "1": 0.04033359409183119, "2": 0.015963723631349357,
              "3": 0.012118640696888134, "4": 0.02508585142069185, "5": 0.015738322217949907},
    "60-69":{"0": 0.687530876395613, "1": 0.12414781148107895, "2": 0.0673352435530086,
              "3": 0.016796759213516452, "4": 0.03137041794289102, "5": 0.0728188914138919},
    "70-79":{"0": 0.6171698963497071, "1": 0.1050022532672375, "2": 0.10980922337389214,
              "3": 0.02178158329577888, "4": 0.029067147363677333, "5": 0.11716989634970708},
    "80+":  {"0": 0.5796900300717095, "1": 0.09796437659033079, "2": 0.12919269026139255,
              "3": 0.0260235947258848, "4": 0.03261623872310895, "5": 0.13451306962757345},
}
DEFAULT_AGENTS = "inputRealExample/agents1.json"
SZEGED_AGENTS1_SHA256 = "f8f976fe340d1478291c5eafd8138b945467ffeebc5b9d7128800959ba1dbb4f"
SZEGED_AGENTS1_RESIDENTS = {
    # 30-59's 75,421 residents split by Hungary's ages of 2021 (HUPOP-S16); only the printed
    # provenance uses these counts.
    "0-4": 6832, "5-14": 14885, "15-29": 39406, "30-39": 22779, "40-49": 28889, "50-59": 23753,
    "60-69": 20242, "70-79": 13314, "80+": 8646,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


SZEGED_AGENTS1_MALE_SHARE = {
    "0-4":  0.4966334894613583,
    "5-14": 0.49190460194827007,
    "15-29":0.4981474902299142,
    "30-39":0.500881717293592,
    "40-49":0.500881717293592,
    "50-59":0.500881717293592,
    "60-69":0.5023713071830846,
    "70-79":0.49519302989334535,
    "80+":  0.5018505667360629,
}


def odds_scale(p: float, hr: float) -> float:
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    return (hr * p) / (1.0 - p + hr * p)


def measure_population_weights(agents_path: Path, skip_tourists: bool = True):
    """Measure per-band comorbidity-class shares and male share.

    Rejects values PanSim itself would reject, so a malformed population cannot silently
    produce matrices anchored to weights that do not sum to 1 (preCond outside 0..5) or to a
    male share of 0 (sex spelled other than "M"/"F").
    """
    with open(agents_path) as f:
        data = json.load(f)
    people = data["people"] if "people" in data else data
    valid_classes = {str(c) for c in range(NUM_PRECOND_CLASSES)}
    counts = defaultdict(lambda: defaultdict(int))
    sex_counts = defaultdict(lambda: defaultdict(int))
    bad_cond = defaultdict(int)
    bad_sex = defaultdict(int)
    out_of_band = 0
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
            out_of_band += 1
            continue
        if "preCond" not in p or "sex" not in p:
            missing = ", ".join(k for k in ("preCond", "sex") if k not in p)
            raise SystemExit(
                f"Error: {agents_path} has an agent (age {age}) without {missing}. "
                "Every agent needs preCond and sex to be assigned to a comorbidity class."
            )
        cond = str(p["preCond"])
        sex = str(p["sex"])
        if cond not in valid_classes:
            bad_cond[cond] += 1
        if sex not in ("M", "F"):
            bad_sex[sex] += 1
        counts[band][cond] += 1
        sex_counts[band][sex] += 1

    problems = []
    if bad_cond:
        listed = ", ".join(f"{v!r} ({n} agents)" for v, n in sorted(bad_cond.items())[:5])
        problems.append(f"preCond values outside 0..{NUM_PRECOND_CLASSES - 1}: {listed}")
    if bad_sex:
        listed = ", ".join(f"{v!r} ({n} agents)" for v, n in sorted(bad_sex.items())[:5])
        problems.append(f"sex values other than 'M'/'F': {listed}")
    if problems:
        raise SystemExit(
            f"Error: {agents_path} contains values PanSim would reject:\n  - "
            + "\n  - ".join(problems)
            + "\nFix the population; these agents would otherwise be counted in the band total but in no class."
        )
    if out_of_band:
        print(f"Warning: {out_of_band} agents fall outside the age bands 0..200 and were ignored.", file=sys.stderr)

    weights = {}
    male_share = {}
    residents = {}
    empty_bands = []
    for name, _, _ in AGE_BANDS:
        tot = sum(counts[name].values())
        residents[name] = tot
        if tot == 0:
            empty_bands.append(name)
            weights[name] = {str(c): (1.0 if c == 0 else 0.0) for c in range(NUM_PRECOND_CLASSES)}
            male_share[name] = 0.5
        else:
            weights[name] = {str(c): counts[name][str(c)] / tot for c in range(NUM_PRECOND_CLASSES)}
            male_share[name] = sex_counts[name]["M"] / tot
            total_weight = sum(weights[name].values())
            if abs(total_weight - 1.0) > 1e-9:
                raise SystemExit(
                    f"Error: band {name} class shares sum to {total_weight:.6f}, not 1.0 "
                    f"(from {agents_path}). This should not happen after validation; please report it."
                )
    if all(n == 0 for n in residents.values()):
        raise SystemExit(
            f"Error: {agents_path} has no residents in any age band, so there is nothing to anchor "
            "the healthy baselines to. Check the file, --disableTourists filtering and the agents' ages."
        )
    if empty_bands:
        print(
            "Warning: age bands with no residents, assumed 100% healthy and 50% male: "
            + ", ".join(empty_bands)
            + ". Their matrices are not anchored to this population.",
            file=sys.stderr,
        )
    return weights, male_share, residents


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
    parser.add_argument("--agents", default=None,
                        help=f"Synthetic population file used to compute band precondition prevalences "
                             f"(default: {DEFAULT_AGENTS}, which falls back to the embedded Szeged weights "
                             f"when absent; an explicitly given path must exist)")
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
    agents_path = Path(args.agents) if args.agents is not None else Path(DEFAULT_AGENTS)
    explicit_agents = args.agents is not None
    if explicit_agents and args.use_embedded_weights:
        raise SystemExit("Error: --agents and --use-embedded-weights are mutually exclusive.")
    if explicit_agents and not agents_path.exists():
        raise SystemExit(
            f"Error: --agents {agents_path} does not exist. Pass an existing population, "
            "or --use-embedded-weights to anchor to the built-in Szeged weights on purpose."
        )
    provenance_source = agents_path.name
    provenance_sha = ""
    if args.use_embedded_weights or not agents_path.exists():
        if not args.use_embedded_weights:
            print(f"Note: default {agents_path} not found; using embedded Szeged agents1.json prevalence "
                  f"weights (sha256 {SZEGED_AGENTS1_SHA256[:16]}...).")
        weights = SZEGED_AGENTS1_WEIGHTS
        male_share = SZEGED_AGENTS1_MALE_SHARE
        residents = SZEGED_AGENTS1_RESIDENTS
        # The embedded weights were measured from exactly this file, so the record names the
        # population, not how it was read: both routes describe the same population identically.
        provenance_source = Path(DEFAULT_AGENTS).name
        provenance_sha = SZEGED_AGENTS1_SHA256
    else:
        weights, male_share, residents = measure_population_weights(agents_path, skip_tourists=True)
        provenance_sha = sha256_file(agents_path)

    transition_matrices_index = []
    band_expectations = {}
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
        # Per (class, sex) expected IHR/IFR of a single infected agent, recorded so PanSim can
        # work out the expected burden of whatever population it loads without re-deriving the
        # severity model. This is what a population mismatch actually changes.
        cell_ihr = {"M": [], "F": []}
        cell_ifr = {"M": [], "F": []}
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
                cell_ihr[sex_label].append(round(ihr_cs, 9))
                cell_ifr[sex_label].append(round(ifr_cs, 9))

        band_expectations[band_name] = {
            "expectedIhr": round(ach_ihr, 9),
            "expectedIfr": round(ach_ifr, 9),
            "cellIhrM": cell_ihr["M"], "cellIhrF": cell_ihr["F"],
            "cellIfrM": cell_ifr["M"], "cellIfrF": cell_ifr["F"],
        }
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
        "populationProvenance": {
            "source": provenance_source,
            "sha256": provenance_sha,
            "residents": sum(residents[b] for b, _, _ in AGE_BANDS),
            "bands": [
                {
                    "band": band_name,
                    "age": [age_lo, age_hi],
                    "residents": residents[band_name],
                    "maleShare": round(male_share[band_name], 6),
                    "classShares": [round(weights[band_name][str(c)], 6) for c in range(NUM_PRECOND_CLASSES)],
                    **band_expectations[band_name],
                }
                for band_name, age_lo, age_hi in AGE_BANDS
            ],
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
