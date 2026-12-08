#!/usr/bin/env python3
"""Shared utilities for PanSim disease-model calibration, sensitivity, and Hungarian benchmarking."""

import csv
import json
import math
import subprocess
from collections import Counter
from datetime import date, timedelta
from pathlib import Path

STEPS_PER_DAY = 144
UNKNOWN_U32 = 4294967295
SIM_DAY0 = date(2020, 9, 23)
HU_POP = 9_967_304.0
SZEGED_N = 178_746.0  # agents1.json with --disableTourists 1


def load_grounded_args(repo_root: Path) -> dict:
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


def parse_pansim_stdout(text: str) -> list:
    """Parse daily PanSim TSV stdout into a list of dicts keyed by column header."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    header = None
    rows = []
    for ln in lines:
        if "\t" not in ln:
            continue
        parts = ln.split("\t")
        if header is None and parts[0] == "S":
            header = parts
            continue
        if header is not None and len(parts) >= len(header):
            # Must start with integer S count
            try:
                int(parts[0])
            except ValueError:
                continue
            row = {}
            for i, col in enumerate(header):
                val = parts[i]
                if "," in val:
                    row[col] = val
                else:
                    try:
                        row[col] = int(val)
                    except ValueError:
                        row[col] = val
            rows.append(row)
    return rows


def extract_daily_series(rows: list, scale_to_hu: bool = True) -> dict:
    """Extract hospital occupancy (I5_h+I6_h+R_h), ICU (I6_h), deaths (D1), active infections, cumulative NI."""
    scale = (HU_POP / SZEGED_N) if scale_to_hu else 1.0
    hosp = []
    icu = []
    deaths = []
    active = []
    new_inf = []
    for r in rows:
        hosp.append((r.get("I5_h", 0) + r.get("I6_h", 0) + r.get("R_h", 0)) * scale)
        icu.append(r.get("I6_h", 0) * scale)
        deaths.append(r.get("D1", 0) * scale)
        act = sum(r.get(k, 0) for k in ("E", "I1", "I2", "I3", "I4", "I5_h", "I6_h"))
        active.append(act * scale)
        new_inf.append(r.get("NI", 0) * scale)
    return {
        "n_days": len(rows),
        "hosp": hosp,
        "icu": icu,
        "deaths": deaths,
        "active": active,
        "new_inf": new_inf,
    }


def wave_windows():
    """Standard Hungarian 2020-2022 wave day ranges relative to SIM_DAY0 (2020-09-23)."""
    def d(y, m, day):
        return (date(y, m, day) - SIM_DAY0).days

    return {
        "wildtype": (d(2020, 9, 23), d(2021, 1, 31)),
        "alpha":    (d(2021, 2, 1),  d(2021, 6, 15)),
        "delta":    (d(2021, 8, 15), d(2022, 1, 10)),
        "ba1_ba2":  (d(2022, 1, 11), d(2022, 5, 31)),
        "ba5":      (d(2022, 6, 1),  d(2022, 9, 5)),
    }


def summarize_series(series: dict) -> dict:
    """Compute scalar epidemiological summary metrics across the full run and each Hungarian wave."""
    n = series["n_days"]
    hosp = series["hosp"]
    icu = series["icu"]
    deaths = series["deaths"]
    active = series["active"]
    new_inf = series["new_inf"]

    out = {
        "n_days": n,
        "total_cum_infections": sum(new_inf),
        "total_deaths": deaths[-1] if deaths else 0.0,
        "total_hosp_bed_days": sum(hosp),
        "total_icu_bed_days": sum(icu),
        "overall_peak_hosp": max(hosp) if hosp else 0.0,
        "overall_peak_icu": max(icu) if icu else 0.0,
    }
    for wname, (d0, d1) in wave_windows().items():
        s0 = max(0, d0)
        s1 = min(n, d1 + 1)
        if s1 <= s0:
            continue
        wh = hosp[s0:s1]
        wi = icu[s0:s1]
        wa = active[s0:s1]
        wn = new_inf[s0:s1]
        wd0 = deaths[s0] if s0 < n else 0.0
        wd1 = deaths[s1 - 1] if s1 - 1 < n else 0.0
        peak_h = max(wh)
        peak_day = s0 + wh.index(peak_h)
        out[f"{wname}_peak_hosp"] = peak_h
        out[f"{wname}_peak_day"] = peak_day
        out[f"{wname}_bed_days"] = sum(wh)
        out[f"{wname}_peak_icu"] = max(wi)
        out[f"{wname}_deaths"] = max(0.0, wd1 - wd0)
        out[f"{wname}_peak_active"] = max(wa)
        out[f"{wname}_cum_inf"] = sum(wn)
    return out


def fit_nb_k_ml(counts):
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


def analyze_trace_file(path: Path, early_day_cutoff: int = 12) -> dict:
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({
                "agent": int(r["agent"]),
                "infector": int(r["infector"]),
                "timestamp": int(r["timestamp"]),
                "infectorTimestamp": int(r["infectorTimestamp"]),
                "symptomOnset": int(r["symptomOnset"]),
                "infectorState": int(r["infectorState"]),
                "age": int(r["age"]),
                "worstState": int(r["worstState"]),
            })
    by_agent = {r["agent"]: r for r in rows}
    # Index cases seeded at day 0 (timestamp == 0) vs early generation (days 0..cutoff)
    index_ids = {r["agent"] for r in rows if r["timestamp"] == 0}
    early_ids = {r["agent"] for r in rows if r["timestamp"] <= early_day_cutoff * STEPS_PER_DAY}
    off_index = Counter()
    off_early = Counter()
    gen_ints = []
    ser_ints = []
    inf_states = Counter()
    for r in rows:
        inf = r["infector"]
        if inf == UNKNOWN_U32:
            continue
        if inf in index_ids:
            off_index[inf] += 1
        if inf in early_ids:
            off_early[inf] += 1
            if r["infectorTimestamp"] != UNKNOWN_U32 and r["timestamp"] >= r["infectorTimestamp"]:
                gen_ints.append((r["timestamp"] - r["infectorTimestamp"]) / STEPS_PER_DAY)
            if r["infectorState"] >= 0:
                inf_states[r["infectorState"]] += 1
            parent = by_agent.get(inf)
            if parent and parent["symptomOnset"] != UNKNOWN_U32 and r["symptomOnset"] != UNKNOWN_U32:
                ser_ints.append((r["symptomOnset"] - parent["symptomOnset"]) / STEPS_PER_DAY)

    counts_idx = [off_index[a] for a in index_ids]
    counts_early = [off_early[a] for a in early_ids]
    k_ml_idx, k_mom_idx, r0_idx = fit_nb_k_ml(counts_idx)
    k_ml_early, k_mom_early, r_early = fit_nb_k_ml(counts_early)
    tot_tx = sum(inf_states.values())
    return {
        "n_total": len(rows),
        "n_index": len(index_ids),
        "n_early": len(early_ids),
        "r0_index": r0_idx,
        "r_early": r_early,
        "k_ml_index": k_ml_idx,
        "k_ml_early": k_ml_early,
        "k_mom_early": k_mom_early,
        "gen_mean": sum(gen_ints) / len(gen_ints) if gen_ints else float("nan"),
        "ser_mean": sum(ser_ints) / len(ser_ints) if ser_ints else float("nan"),
        "presympt_share": inf_states[2] / tot_tx if tot_tx else float("nan"),
        "asympt_share": inf_states[3] / tot_tx if tot_tx else float("nan"),
    }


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


def run_pansim_cmd(binary: str, repo_root: Path, args: list, timeout: int = 600) -> str:
    cmd = [str(binary)] + args
    proc = subprocess.run(cmd, cwd=str(repo_root), capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"panSim failed rc={proc.returncode}:\n{proc.stderr[-1500:]}")
    return proc.stdout
