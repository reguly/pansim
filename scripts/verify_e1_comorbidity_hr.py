#!/usr/bin/env python3
"""
Round 2 Experiment E1: Analytic verification of implied IHR, IFR, male/female ratio,
total death HRs, conditional in-hospital death ORs, within-age-band risk spread, and
care-home vs. community 80+ IFR from PanSim transition matrices and parameters_grounded.json.
"""

import argparse
import json
from collections import Counter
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

COND_NAMES = {"0": "healthy", "1": "diabetes", "2": "cvd", "3": "ckd", "4": "copd", "5": "multimorbid"}


def or_ratio(p1: float, p0: float) -> float:
    if p0 <= 0.0 or p0 >= 1.0 or p1 <= 0.0 or p1 >= 1.0:
        return float("nan")
    return (p1 / (1.0 - p1)) / (p0 / (1.0 - p0))


def main():
    parser = argparse.ArgumentParser(description="E1 analytic comorbidity, sex & risk-spread verification")
    parser.add_argument("--progressions-dir", default="inputConfigFiles/progressions_grounded")
    parser.add_argument("--parameters", default="inputConfigFiles/parameters_grounded.json")
    parser.add_argument("--agents", default="inputRealExample/agents1.json")
    parser.add_argument("--locations", default="inputRealExample/locations0.json")
    parser.add_argument("--out-json", default="")
    args = parser.parse_args()

    prog_dir = Path(args.progressions_dir)
    params = json.load(open(args.parameters))
    classes = [str(c["ID"]) for c in params["preCondition"]]
    non_healthy = [c for c in classes if c != "0"]
    sex_map = {s["name"]: s for s in params["sex"]}
    sex_hosp = {k: float(sex_map[k].get("hospitalization", 1.0)) for k in ("F", "M")}
    sex_icu = {k: float(sex_map[k].get("icu", 1.0)) for k in ("F", "M")}
    sex_death = {k: float(sex_map[k].get("death", 1.0)) for k in ("F", "M")}

    care_home_ids = set()
    loc_path = Path(args.locations)
    if loc_path.exists():
        places = json.load(open(loc_path))["places"]
        care_home_ids = {p["ID"] for p in places if p.get("type") == 22}

    people = [p for p in json.load(open(args.agents))["people"] if p.get("typeID") != 9]
    band_pop, band_joint, band_male = {}, {}, {}
    ch_80_joint = Counter()
    comm_80_joint = Counter()
    ch_80_n = comm_80_n = 0

    for bname, lo, hi in AGE_BANDS:
        sub = [p for p in people if lo <= p["age"] <= hi]
        tot = len(sub)
        band_pop[bname] = tot
        band_male[bname] = sum(1 for p in sub if p["sex"] == "M") / tot if tot else 0.5
        cc = Counter((str(p["preCond"]), p["sex"]) for p in sub)
        band_joint[bname] = {k: v / tot for k, v in cc.items()} if tot else {}
        if bname == "80+":
            for p in sub:
                is_ch = any(e.get("typeID") == 2 and e.get("locID") in care_home_ids for e in p.get("locations", []))
                key = (str(p["preCond"]), p["sex"])
                if is_ch:
                    ch_80_joint[key] += 1
                    ch_80_n += 1
                else:
                    comm_80_joint[key] += 1
                    comm_80_n += 1

    print(f"=== E1 Analytic Audit ({prog_dir}, {len(classes)} precondition classes) ===")
    hdr_hr = " ".join(f"{COND_NAMES.get(c, c)[:5]+'_HR':>8}" for c in non_healthy)
    print(f"{'Band':<7} | {'PopIHR':>7} {'PopIFR':>7} {'M/F':>5} | {hdr_hr} | {'Max/Min':>7}")

    rows = []
    dw_hr = {c: 0.0 for c in non_healthy}
    dw_cor = {c: 0.0 for c in non_healthy}
    dw_mf = dw_den = hosp_den = 0.0
    ch_80_ifr = comm_80_ifr = 0.0

    for b_idx, (bname, _, _) in enumerate(AGE_BANDS, start=1):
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
                if bname == "80+":
                    if ch_80_n:
                        ch_80_ifr += (ch_80_joint[(ck, sx)] / ch_80_n) * ifr[(ck, sx)]
                    if comm_80_n:
                        comm_80_ifr += (comm_80_joint[(ck, sx)] / comm_80_n) * ifr[(ck, sx)]
            ihr[(ck, "T")] = (1.0 - m) * ihr[(ck, "F")] + m * ihr[(ck, "M")]
            ifr[(ck, "T")] = (1.0 - m) * ifr[(ck, "F")] + m * ifr[(ck, "M")]
            p_d_h[(ck, "T")] = ifr[(ck, "T")] / ihr[(ck, "T")]

        mf_std = ifr[("0", "M")] / ifr[("0", "F")]
        hrs = {c: ifr[(c, "T")] / ifr[("0", "T")] for c in non_healthy}
        cors = {c: or_ratio(p_d_h[(c, "T")], p_d_h[("0", "T")]) for c in non_healthy}
        # Within-band risk spread across present strata: max (multimorbid M or highest c M) / min (healthy F)
        present_ifrs = [ifr[(ck, sx)] for (ck, sx), w in band_joint[bname].items() if w > 0.0]
        spread = (max(present_ifrs) / min(present_ifrs)) if present_ifrs and min(present_ifrs) > 0 else 1.0
        hr_str = " ".join(f"{hrs[c]:8.3f}" for c in non_healthy)
        print(f"{bname:<7} | {100*pop_ihr:6.3f}% {100*pop_ifr:6.4f}% {mf_std:5.3f} | {hr_str} | {spread:6.2f}x")

        exp_d = band_pop[bname] * pop_ifr
        exp_h = band_pop[bname] * pop_ihr
        for c in non_healthy:
            dw_hr[c] += exp_d * hrs[c]
            dw_cor[c] += exp_h * cors[c]
        dw_mf += exp_d * mf_std
        dw_den += exp_d
        hosp_den += exp_h

        rows.append({
            "band": bname,
            "pop_ihr": pop_ihr,
            "pop_ifr": pop_ifr,
            "mf_ifr_standardized": mf_std,
            "within_band_max_over_min_ifr": spread,
            "min_stratum_ifr": min(present_ifrs) if present_ifrs else 0.0,
            "max_stratum_ifr": max(present_ifrs) if present_ifrs else 0.0,
            "total_death_hr": {COND_NAMES.get(c, c): hrs[c] for c in non_healthy},
            "in_hospital_death_or": {COND_NAMES.get(c, c): cors[c] for c in non_healthy},
        })

    summary = {
        "death_weighted_mf_ifr": dw_mf / dw_den,
        "death_weighted_total_hr": {COND_NAMES.get(c, c): dw_hr[c] / dw_den for c in non_healthy},
        "hosp_weighted_inhosp_or": {COND_NAMES.get(c, c): dw_cor[c] / hosp_den for c in non_healthy},
        "care_home_80p_ifr": ch_80_ifr,
        "community_80p_ifr": comm_80_ifr,
        "care_home_over_community_80p_ratio": ch_80_ifr / comm_80_ifr if comm_80_ifr > 0 else float("nan"),
        "bands": rows,
    }
    print("-" * 100)
    print(f"Death-weighted standardized M/F IFR: {summary['death_weighted_mf_ifr']:.3f}  "
          f"(Williamson pop-level 1.59 [1.53-1.65]; per-infection slightly >1.59)")
    for c in non_healthy:
        lbl = COND_NAMES.get(c, c)
        print(f"  {lbl:<11}: total HR = {summary['death_weighted_total_hr'][lbl]:.3f}, "
              f"in-hosp cOR = {summary['hosp_weighted_inhosp_or'][lbl]:.3f}")
    if ch_80_n:
        print(f"80+ Care-home IFR (n={ch_80_n}) vs Community (n={comm_80_n}): "
              f"{100*ch_80_ifr:.2f}% vs {100*comm_80_ifr:.2f}% (ratio {ch_80_ifr/comm_80_ifr:.3f}x)")

    if args.out_json:
        Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
        with open(args.out_json, "w") as f:
            json.dump(summary, f, indent=2)


if __name__ == "__main__":
    main()
