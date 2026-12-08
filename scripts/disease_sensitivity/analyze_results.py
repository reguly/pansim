#!/usr/bin/env python3
"""
Aggregate and analyze outputs from:
  - run_r0_calibration.py
  - run_sensitivity_suite.py --mode oat
  - run_sensitivity_suite.py --mode lhs
  - run_sensitivity_suite.py --mode benchmark

Computes:
  1. Calibrated infectionCoefficient (-k) for emergent naive WT R0 = 2.5 (and 2.0..3.3 bounds)
  2. OAT tornado table (relative % change vs central across all 14 parameters)
  3. LHS Partial Rank Correlation Coefficients (PRCC) + 5th/25th/50th/75th/95th uncertainty envelopes
  4. Hungarian 2020-2022 benchmark metrics (per-wave RMSE, Pearson r, peak ratios vs korona_hun.xlsx
     and Full_reconstruction_2026-09-26.xlsx)

Outputs clean CSVs and a JSON summary into `--out-dir`.
"""

import argparse
import csv
import glob
import json
import math
import statistics
from collections import defaultdict
from datetime import date, datetime
from pathlib import Path

from common import SIM_DAY0, wave_windows


def rank_array(vals):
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


def invert_matrix(mat):
    """Gauss-Jordan matrix inversion for small square matrices (pure Python)."""
    n = len(mat)
    aug = [row[:] + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-12:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        aug[col] = [x / div for x in aug[col]]
        for r in range(n):
            if r != col:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def compute_prcc(samples: list, param_names: list, output_key: str) -> dict:
    """Compute Partial Rank Correlation Coefficient (PRCC) for each input param against output_key."""
    n = len(samples)
    p = len(param_names)
    if n < p + 3:
        return {k: float("nan") for k in param_names}

    cols = [rank_array([s[name] for s in samples]) for name in param_names]
    cols.append(rank_array([s[output_key] for s in samples]))
    m = p + 1

    # Correlation matrix R (m x m)
    means = [sum(c) / n for c in cols]
    stds = [math.sqrt(sum((x - mu) ** 2 for x in c) / (n - 1)) for c, mu in zip(cols, means)]
    R = [[0.0] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if i == j:
                R[i][j] = 1.0
            elif stds[i] > 0 and stds[j] > 0:
                cov = sum((cols[i][k] - means[i]) * (cols[j][k] - means[j]) for k in range(n)) / (n - 1)
                R[i][j] = cov / (stds[i] * stds[j])
    C = invert_matrix(R)
    if C is None:
        return {k: float("nan") for k in param_names}

    prcc = {}
    for i, name in enumerate(param_names):
        denom = math.sqrt(max(1e-15, C[i][i] * C[p][p]))
        prcc[name] = -C[i][p] / denom
    return prcc


def quantile(vals, q):
    s = sorted(vals)
    if not s:
        return float("nan")
    pos = q * (len(s) - 1)
    lo = int(math.floor(pos))
    hi = min(len(s) - 1, lo + 1)
    return s[lo] + (pos - lo) * (s[hi] - s[lo])


def load_shards(results_dir: Path, prefix: str) -> list:
    rows = []
    for p in sorted(results_dir.glob(f"{prefix}_shard_*.json")):
        with open(p) as f:
            rows.extend(json.load(f))
    return rows


def _read_xlsx_rows_stdlib(path: Path, preferred_sheet: str = None):
    """Dependency-free XLSX sheet reader using Python stdlib zipfile + xml.etree."""
    import xml.etree.ElementTree as ET
    import zipfile
    from datetime import timedelta

    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        shared = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", ns):
                shared.append("".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")))

        # Map sheet names to target xml paths
        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {}
        for rel in rels_root:
            rid_to_target[rel.attrib["Id"]] = rel.attrib["Target"]

        sheet_target = None
        sheets = wb_root.findall(".//m:sheets/m:sheet", ns)
        for sh in sheets:
            name = sh.attrib.get("name", "")
            rid = sh.attrib.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            if preferred_sheet and name == preferred_sheet:
                sheet_target = rid_to_target.get(rid)
                break
        if sheet_target is None and sheets:
            rid = sheets[0].attrib.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            sheet_target = rid_to_target.get(rid)
        if not sheet_target:
            return []
        if not sheet_target.startswith("xl/"):
            sheet_target = "xl/" + sheet_target.lstrip("/")

        def col_to_idx(ref: str) -> int:
            idx = 0
            for ch in ref:
                if ch.isalpha():
                    idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
                else:
                    break
            return idx - 1

        sheet_root = ET.fromstring(zf.read(sheet_target))
        rows = []
        for row_el in sheet_root.findall(".//m:sheetData/m:row", ns):
            cells = {}
            max_c = -1
            for c_el in row_el.findall("m:c", ns):
                ref = c_el.attrib.get("r", "")
                ci = col_to_idx(ref) if ref else (max_c + 1)
                if ci > max_c:
                    max_c = ci
                ctype = c_el.attrib.get("t", "")
                v_el = c_el.find("m:v", ns)
                if v_el is None or v_el.text is None:
                    val = None
                elif ctype == "s":
                    val = shared[int(v_el.text)]
                elif ctype == "str" or ctype == "inlineStr":
                    val = v_el.text
                else:
                    try:
                        val = float(v_el.text)
                    except ValueError:
                        val = v_el.text
                cells[ci] = val
            if max_c >= 0:
                rows.append([cells.get(i) for i in range(max_c + 1)])
        return rows


def _excel_cell_to_date(val):
    from datetime import timedelta
    if isinstance(val, datetime):
        return val.date()
    if isinstance(val, date):
        return val
    if isinstance(val, (int, float)) and 30000 < val < 60000:
        return date(1899, 12, 30) + timedelta(days=int(round(val)))
    if isinstance(val, str):
        s = val.strip()[:10]
        for fmt in ("%Y-%m-%d", "%Y.%m.%d", "%d/%m/%Y"):
            try:
                return datetime.strptime(s, fmt).date()
            except ValueError:
                pass
    return None


def load_hungarian_ground_truth(repo_root: Path):
    """Load korona_hun.xlsx and Full_reconstruction_2026-09-26.xlsx indexed by day since SIM_DAY0."""
    kh_path = repo_root / "korona_hun.xlsx"
    gt_kh = {}
    if kh_path.exists():
        rows = _read_xlsx_rows_stdlib(kh_path, preferred_sheet="koronahun")
        if rows:
            hdr = [str(c).strip() if c is not None else "" for c in rows[0]]
            col_date = next((i for i, h in enumerate(hdr) if "dátum" in h.lower() or "date" in h.lower()), 0)
            col_hosp = next((i for i, h in enumerate(hdr) if h.lower() == "kórházi ápoltak száma"), None)
            col_vent = next((i for i, h in enumerate(hdr) if h.lower() == "lélegeztetőgépen lévők száma"), None)
            col_dead = next((i for i, h in enumerate(hdr) if h.lower() == "elhunytak"), None)
            for row in rows[1:]:
                if col_date >= len(row):
                    continue
                dt = _excel_cell_to_date(row[col_date])
                if dt is None:
                    continue
                day_idx = (dt - SIM_DAY0).days
                if day_idx < 0:
                    continue
                def get_num(idx):
                    if idx is None or idx >= len(row) or row[idx] is None:
                        return None
                    try:
                        return float(row[idx])
                    except (ValueError, TypeError):
                        return None
                gt_kh[day_idx] = {
                    "hosp": get_num(col_hosp),
                    "vent": get_num(col_vent),
                    "deaths": get_num(col_dead),
                }

    rec_path = repo_root / "Full_reconstruction_2026-09-26.xlsx"
    gt_rec = {}
    if rec_path.exists():
        rows = _read_xlsx_rows_stdlib(rec_path)
        if rows:
            hdr = [str(c).strip() if c is not None else "" for c in rows[0]]
            col_date = next((i for i, h in enumerate(hdr) if "date" in h.lower()), 0)
            col_inf = next((i for i, h in enumerate(hdr) if h.lower() == "infected"), None)
            for row in rows[1:]:
                if col_date >= len(row) or col_inf is None or col_inf >= len(row):
                    continue
                dt = _excel_cell_to_date(row[col_date])
                if dt is None or row[col_inf] is None:
                    continue
                day_idx = (dt - SIM_DAY0).days
                if day_idx < 0:
                    continue
                try:
                    gt_rec[day_idx] = float(row[col_inf])
                except (ValueError, TypeError):
                    pass

    return gt_kh, gt_rec


def rmse_and_corr(sim_vals, gt_vals):
    pairs = [(s, g) for s, g in zip(sim_vals, gt_vals) if g is not None]
    if len(pairs) < 5:
        return float("nan"), float("nan")
    n = len(pairs)
    rmse = math.sqrt(sum((s - g) ** 2 for s, g in pairs) / n)
    ms = sum(s for s, _ in pairs) / n
    mg = sum(g for _, g in pairs) / n
    num = sum((s - ms) * (g - mg) for s, g in pairs)
    ds = math.sqrt(sum((s - ms) ** 2 for s, _ in pairs))
    dg = math.sqrt(sum((g - mg) ** 2 for _, g in pairs))
    corr = num / (ds * dg) if ds > 0 and dg > 0 else float("nan")
    return rmse, corr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--repo-root", default=".")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    res_dir = Path(args.results_dir)
    repo_root = Path(args.repo_root).resolve()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {}

    # 1. R0 calibration
    r0_file = res_dir / "r0_calibration.json"
    if r0_file.exists():
        with open(r0_file) as f:
            r0_rows = json.load(f)
        by_sk = defaultdict(list)
        for r in r0_rows:
            by_sk[(r["sheddingShape"], r["k"])].append(r)
        r0_table = []
        for (shed, kval), grp in sorted(by_sk.items()):
            r0_table.append({
                "sheddingShape": shed,
                "k": kval,
                "R0_idx_mean": statistics.mean(g["r0_index"] for g in grp),
                "R0_idx_sd": statistics.stdev(g["r0_index"] for g in grp) if len(grp) > 1 else 0.0,
                "R_early_mean": statistics.mean(g["r_early"] for g in grp),
                "k_ml_mean": statistics.mean(g["k_ml_early"] for g in grp),
                "gen_mean": statistics.mean(g["gen_mean"] for g in grp),
                "ser_mean": statistics.mean(g["ser_mean"] for g in grp),
                "presympt_mean": statistics.mean(g["presympt_share"] for g in grp),
            })
        summary["r0_calibration"] = r0_table
        with open(out_dir / "r0_calibration_summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(r0_table[0].keys()))
            w.writeheader()
            w.writerows(r0_table)

    # 2. OAT sensitivity
    oat_rows = load_shards(res_dir, "oat")
    if oat_rows:
        by_arm = defaultdict(list)
        for r in oat_rows:
            by_arm[(r["arm_id"], r["param"], r["level"])].append(r)
        metrics = [
            "total_deaths", "total_hosp_bed_days", "total_cum_infections",
            "wildtype_peak_hosp", "alpha_peak_hosp", "delta_peak_hosp",
            "ba1_ba2_peak_hosp", "ba5_peak_hosp",
        ]
        central_grp = by_arm[("central", "baseline", "central")]
        central_means = {m: statistics.mean(r[m] for r in central_grp) for m in metrics}
        oat_table = []
        for (arm_id, param, level), grp in sorted(by_arm.items()):
            row = {"arm_id": arm_id, "param": param, "level": level, "n_reps": len(grp)}
            for m in metrics:
                val = statistics.mean(r[m] for r in grp)
                row[m] = val
                row[f"{m}_pct"] = ((val - central_means[m]) / central_means[m] * 100.0) if central_means[m] > 0 else 0.0
            oat_table.append(row)
        summary["oat"] = oat_table
        with open(out_dir / "oat_sensitivity_summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(oat_table[0].keys()))
            w.writeheader()
            w.writerows(oat_table)

    # 3. LHS global uncertainty & PRCC
    lhs_rows = load_shards(res_dir, "lhs")
    if lhs_rows:
        param_names = [
            "k_mult", "shedding_shape", "i2_inf", "child_susc", "vei_scale",
            "sev_scale", "var_trans_scale", "omicron_ward_mult", "hosp_floor", "waning_mult",
        ]
        out_metrics = [
            "total_deaths", "total_hosp_bed_days", "total_cum_infections",
            "wildtype_peak_hosp", "alpha_peak_hosp", "delta_peak_hosp",
            "ba1_ba2_peak_hosp", "ba5_peak_hosp",
        ]
        prcc_table = []
        envelopes = {}
        for m in out_metrics:
            vals = [r[m] for r in lhs_rows]
            envelopes[m] = {
                "mean": statistics.mean(vals),
                "sd": statistics.stdev(vals) if len(vals) > 1 else 0.0,
                "p05": quantile(vals, 0.05),
                "p25": quantile(vals, 0.25),
                "p50": quantile(vals, 0.50),
                "p75": quantile(vals, 0.75),
                "p95": quantile(vals, 0.95),
            }
            prccs = compute_prcc(lhs_rows, param_names, m)
            prcc_table.append({"output": m, **prccs})
        summary["lhs_envelopes"] = envelopes
        summary["lhs_prcc"] = prcc_table
        with open(out_dir / "lhs_prcc.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["output"] + param_names)
            w.writeheader()
            w.writerows(prcc_table)
        with open(out_dir / "lhs_envelopes.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["output", "mean", "sd", "p05", "p25", "p50", "p75", "p95"])
            w.writeheader()
            for m, env in envelopes.items():
                w.writerow({"output": m, **env})

    # 4. Hungarian multi-wave benchmark
    bench_rows = load_shards(res_dir, "benchmark")
    if bench_rows:
        gt_kh, gt_rec = load_hungarian_ground_truth(repo_root)
        by_cfg = defaultdict(list)
        for r in bench_rows:
            by_cfg[r["config_id"]].append(r)

        bench_summary = []
        series_dir = res_dir / "series"
        for cid, grp in sorted(by_cfg.items()):
            # Average daily series across replicates
            all_series = []
            for r in grp:
                sp = series_dir / f"{r['task_id']}.json"
                if sp.exists():
                    with open(sp) as f:
                        all_series.append(json.load(f))
            if not all_series:
                continue
            n_days = min(s["n_days"] for s in all_series)
            mean_h = [statistics.mean(s["hosp"][d] for s in all_series) for d in range(n_days)]
            mean_icu = [statistics.mean(s["icu"][d] for s in all_series) for d in range(n_days)]
            mean_dead = [statistics.mean(s["deaths"][d] for s in all_series) for d in range(n_days)]
            mean_act = [statistics.mean(s["active"][d] for s in all_series) for d in range(n_days)]

            entry = {
                "config_id": cid,
                "n_reps": len(all_series),
                "total_deaths_sim": mean_dead[-1],
                "total_bed_days_sim": sum(mean_h),
            }
            if gt_kh:
                gt_h_all = [gt_kh[d]["hosp"] if d in gt_kh else None for d in range(n_days)]
                gt_v_all = [gt_kh[d]["vent"] if d in gt_kh else None for d in range(n_days)]
                gt_d0 = gt_kh.get(0, {}).get("deaths") or 0.0
                gt_d_end = next((gt_kh[d]["deaths"] for d in range(n_days - 1, -1, -1) if d in gt_kh and gt_kh[d]["deaths"] is not None), 0.0)
                entry["total_deaths_gt"] = gt_d_end - gt_d0
                entry["overall_hosp_rmse"], entry["overall_hosp_corr"] = rmse_and_corr(mean_h, gt_h_all)
                entry["overall_icu_rmse"], entry["overall_icu_corr"] = rmse_and_corr(mean_icu, gt_v_all)
                for wname, (d0, d1) in wave_windows().items():
                    s0, s1 = max(0, d0), min(n_days, d1 + 1)
                    if s1 <= s0:
                        continue
                    wh_sim = mean_h[s0:s1]
                    wh_gt = [gt_kh[d]["hosp"] if d in gt_kh else None for d in range(s0, s1)]
                    valid_gt = [x for x in wh_gt if x is not None]
                    rmse, corr = rmse_and_corr(wh_sim, wh_gt)
                    entry[f"{wname}_hosp_rmse"] = rmse
                    entry[f"{wname}_hosp_corr"] = corr
                    entry[f"{wname}_peak_hosp_sim"] = max(wh_sim)
                    entry[f"{wname}_peak_hosp_gt"] = max(valid_gt) if valid_gt else float("nan")
            if gt_rec:
                gt_a_all = [gt_rec.get(d) for d in range(n_days)]
                entry["overall_active_rmse"], entry["overall_active_corr"] = rmse_and_corr(mean_act, gt_a_all)
                for wname, (d0, d1) in wave_windows().items():
                    s0, s1 = max(0, d0), min(n_days, d1 + 1)
                    if s1 <= s0:
                        continue
                    wa_gt = [gt_rec.get(d) for d in range(s0, s1)]
                    valid_a = [x for x in wa_gt if x is not None]
                    entry[f"{wname}_peak_active_sim"] = max(mean_act[s0:s1])
                    entry[f"{wname}_peak_active_gt"] = max(valid_a) if valid_a else float("nan")
            bench_summary.append(entry)
        summary["benchmark"] = bench_summary
        if bench_summary:
            with open(out_dir / "hungarian_benchmark_summary.csv", "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(bench_summary[0].keys()))
                w.writeheader()
                w.writerows(bench_summary)

    with open(out_dir / "analysis_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Analysis complete; saved outputs to {out_dir}")


if __name__ == "__main__":
    main()
