"""SZTE COVID-centre test: the city epidemic against the real Hungarian data (korona_hun.xlsx).

The national series (hospitalised COVID patients, cumulative COVID deaths) are scaled to the simulated city
(kalibracio.load_real: N_ALL / Hungarian population). Period: 2020-09-23 (panSim day 0) - 2021-06-30.
Shows how the hospInf round (higher infectiousness of hospitalised COVID patients) moves the city curves away
from the real ones, next to the validated setting (0.1).

Panels: hospitalised COVID patients (I5_h + I6_h), cumulative COVID deaths from day 0, and the hospital peak per
wave against the real peak. Registered cases are not compared: testing found only about a quarter of the
infections, so only the shapes would be comparable.

Outputs (outputs/ is git-ignored):  outputs/koronahun.png, outputs/koronahun.csv, outputs/koronahun_weekly.csv
Run from anywhere:  python compare_koronahun.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "hcw_interventions"))
sys.path.insert(0, str(here.parent / "hcw_interventions/ODE"))
from hcw import load  # noqa: E402
import kalibracio as K  # noqa: E402

OLD = here.parent / "hcw_interventions/results_hci_split/baseline"
RESULTS = here / "results"
OUT = here / "outputs"
START = pd.Timestamp("2020-09-23")
END_DAY = 280  # 2021-06-30
WAVES = {"2. hullám": (0, 130), "3. hullám": (131, END_DAY)}  # 2020-09-23..2021-01-31, 2021-02-01..2021-06-30
SERIES = {  # name -> (label, colour, linestyle)
    "korabbi_baseline": ("korábbi baseline (0,1)", "#7f7f7f", "--"),
    "covidCenter": ("JEK-be, fertőzőképesség 0,1", "#bdbdbd", "-"),
    "covidCenter_hospInf03": ("JEK-be, fertőzőképesség 0,3", "#f4a582", "-"),
    "covidCenter_hospInf05": ("JEK-be, fertőzőképesség 0,5", "#e7745b", "-"),
    "covidCenter_hospInf07": ("JEK-be, fertőzőképesség 0,7", "#c8403a", "-"),
    "covidCenter_hospInf10": ("JEK-be, fertőzőképesség 1,0", "#8b0a1f", "-"),
    "baseline_hospInf10": ("átirányítás nélkül, fertőzőképesség 1,0", "#2166ac", "-"),
    # round 3: exclusive COVID centre (non-COVID inpatients moved out of the JEK)
    "covidExcl": ("kizárólagos JEK, fertőzőképesség 0,1", "#9ecae1", "-."),
    "covidExcl_hospInf03": ("kizárólagos JEK, fertőzőképesség 0,3", "#4292c6", "-."),
    "covidExcl_hospInf10": ("kizárólagos JEK, fertőzőképesség 1,0", "#08306b", "-."),
}


def main():
    OUT.mkdir(exist_ok=True)
    real = K.load_real().loc[:END_DAY]
    old = load.load_scenario(OLD)
    old.insert(0, "scenario", "korabbi_baseline")
    df = pd.concat([old, load.load_all(RESULTS)], ignore_index=True)
    df = df[df["scenario"].isin(SERIES) & (df["day"] <= END_DAY)]
    df["hosp"] = df["I5_h"] + df["I6_h"]
    mean = df.groupby(["scenario", "day"])[["hosp", "D1"]].mean()
    names = [s for s in SERIES if s in mean.index.get_level_values(0)]

    rows, curves = [], {}
    rh, rd = real["hosp"].to_numpy(), real["deaths"].to_numpy()
    ok = ~np.isnan(rh)
    for s in names:
        d = mean.loc[s]
        h = d["hosp"].to_numpy()
        D = d["D1"].to_numpy() - d["D1"].iloc[0]
        curves[s] = (h, D)
        row = {"scenario": s, "hosp_r": round(np.corrcoef(h[ok], rh[ok])[0, 1], 3),
               "hosp_rmse": round(float(np.sqrt(np.mean((h[ok] - rh[ok]) ** 2))), 1),
               "deaths_total": round(float(D[END_DAY])), "deaths_ratio": round(float(D[END_DAY] / rd[END_DAY]), 3)}
        for w, (a, b) in WAVES.items():
            row[f"hosp_peak_{w}"] = round(float(h[a:b + 1].max()))
            row[f"hosp_peak_{w}_ratio"] = round(float(h[a:b + 1].max() / np.nanmax(rh[a:b + 1])), 3)
        rows.append(row)
    summary = pd.DataFrame(rows)
    real_row = {"scenario": "valós (koronahun)", "deaths_total": round(float(rd[END_DAY]))}
    for w, (a, b) in WAVES.items():
        real_row[f"hosp_peak_{w}"] = round(float(np.nanmax(rh[a:b + 1])))
    summary = pd.concat([summary, pd.DataFrame([real_row])], ignore_index=True)
    summary.to_csv(OUT / "koronahun.csv", index=False)
    print(summary.to_string(index=False))

    dates = START + pd.to_timedelta(np.arange(END_DAY + 1), "D")
    wk = pd.DataFrame({"date": dates, "real_hosp": rh, "real_deaths": rd})
    for s, (h, D) in curves.items():
        wk[f"{s}_hosp"], wk[f"{s}_deaths"] = h, D
    wk.set_index("date").resample("W-SUN").mean().round(1).to_csv(OUT / "koronahun_weekly.csv")
    plot(dates, real, curves, summary.set_index("scenario"), names)


def plot(dates, real, curves, t, names):
    fig = plt.figure(figsize=(16, 9))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.2, 1])
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])]
    for ax, i, real_col, ylab in [(axes[0], 0, "hosp", "kórházi COVID-betegek (fő)"),
                                  (axes[1], 1, "deaths", "kumulált COVID-halálozás 2020-09-23-tól (fő)")]:
        for s in names:
            lab, c, ls = SERIES[s]
            ax.plot(dates, curves[s][i], color=c, ls=ls, lw=1.8 if "hospInf" in s or "Excl" in s else 1.4, label=lab)
        ax.plot(dates, real[real_col].to_numpy(), color="black", lw=2.4, label="valós (koronahun, arányosítva)")
        ax.set_ylabel(ylab)
        ax.grid(alpha=0.3)
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    axes[0].axvline(pd.Timestamp("2021-02-01"), color="grey", lw=0.8, ls=":")
    axes[0].legend(fontsize=8, ncol=2)
    axes[0].set_title("Kórházi COVID-betegek: modell és valós adat (20 futás átlaga)")

    ax = axes[2]
    y = np.arange(len(names))[::-1].astype(float)
    cols = [SERIES[s][1] for s in names]
    for col, dy, mk, lab in [("hosp_peak_2. hullám_ratio", 0.22, "o", "kórházi csúcs, 2. hullám"),
                             ("hosp_peak_3. hullám_ratio", 0.0, "s", "kórházi csúcs, 3. hullám"),
                             ("deaths_ratio", -0.22, "D", "halálozás 2021-06-30-ig")]:
        v = t.loc[names, col].to_numpy(float)
        ax.scatter(v, y + dy, c=cols, marker=mk, s=45, edgecolors="black", linewidths=0.5, zorder=3)
        ax.scatter([], [], marker=mk, color="white", edgecolors="black", label=lab)
        for yi, vi in zip(y, v):
            ax.annotate(f"{vi:.2f}".replace(".", ","), (vi, yi + dy), xytext=(6, 0), textcoords="offset points",
                        va="center", fontsize=8)
    ax.axvline(1, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([SERIES[s][0] for s in names], fontsize=9)
    ax.set_xlabel("modell / valós (1 = egyezik a koronahun-adattal)")
    ax.set_xlim(0.4, 2.3)
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(alpha=0.3, axis="x")
    fig.suptitle("A város a koronahun-adathoz képest (országos adat a város méretére arányosítva, "
                 "2020-09-23 – 2021-06-30)")
    fig.tight_layout()
    fig.savefig(OUT / "koronahun.png", dpi=150)


if __name__ == "__main__":
    main()
