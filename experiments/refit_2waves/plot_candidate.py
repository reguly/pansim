"""Egy refit-forgatókönyv és a valós adatok egy ábrán: kórházban lévők, napi halálozás, JEK-dolgozói kiesés
(az SZTE-hez), alfa-arány. A modell vonala a futások átlaga, a sáv a futások 5-95%-a.

Futtatás a repó gyökeréből:
    python experiments/refit_2waves/plot_candidate.py [forgatókönyv]      # alapértelmezés: r1c_w114_a220
Kimenet: experiments/refit_2waves/outputs/jelolt_<forgatókönyv>.png (gitignored: az SZTE-görbe bizalmas).
"""
import sys
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from pansim_common import config as C, real as R, sim  # noqa: E402
from pansim_common.plots import GRID, INK, INK2, REAL, SIM  # noqa: E402

RESULTS = HERE / "results"
OUT = HERE / "outputs"
END = C.LAST_DAY  # 2021-09-20 (a populációs cél a teljes évre szól; a 26 hetes futások addig érnek, ameddig)


def band(ax, d, col, scale=1.0):
    """Átlag + 5-95%-os sáv a futásokon át; dátum szerinti x tengely."""
    g = d.groupby("day")[col]
    q = g.quantile([0.05, 0.95]).unstack()
    m = g.mean()
    x = C.day_to_date(m.index)
    ax.fill_between(x, q[0.05] * scale, q[0.95] * scale, color=SIM["color"], alpha=0.18, lw=0)
    ax.plot(x, m * scale, **SIM)
    return m * scale


def style(ax, title, ylabel):
    ax.set_title(title, loc="left", fontsize=11, color=INK, fontweight="bold")
    ax.set_ylabel(ylabel, color=INK2, fontsize=9)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax.set_xlim(C.START, C.day_to_date(END))
    ax.set_ylim(bottom=0)
    w3 = C.day_to_date(C.WAVES["w3"][0])
    ax.axvline(w3, color=GRID, lw=1, ls=":")


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else "r1c_w114_a220"
    path = sim.scenario_dirs(RESULTS, sim.archived(RESULTS), names={name}).get(name)
    if path is None:
        sys.exit(f"Nincs ilyen forgatókönyv: {name}")
    d = sim.load_scenario(path)
    d = d[d["day"] <= END].copy()
    d["hosp"] = sim.hosp(d)
    d["hal_napi"] = d.groupby("run")["D1"].diff().fillna(0)
    d["hal_napi"] = d.groupby("run")["hal_napi"].transform(lambda s: s.rolling(7, center=True, min_periods=1).mean())
    d["kieses"] = sim.focus_absence(d)
    d["alfa"] = sim.variant_share(d, 0)
    n_runs = d["run"].nunique()

    real = R.load_real().loc[:END]
    x = C.day_to_date(real.index)
    real_deaths = real["deaths"].diff().fillna(0).rolling(7, center=True, min_periods=1).mean()

    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5), sharex=True)
    (a1, a2), (a3, a4) = axes

    band(a1, d, "hosp")
    a1.plot(x, real["hosp"], **REAL)
    style(a1, "Kórházban lévő COVID-betegek", "fő (178 746 lakosra)")

    band(a2, d, "hal_napi")
    a2.plot(x, real_deaths, **REAL)
    style(a2, "Napi halálozás (7 napos átlag)", "fő / nap")

    band(a3, d, "kieses")
    szte = R.load_szte()
    a3.plot(szte.index, szte.values, **REAL)
    style(a3, f"Kieső dolgozók a JEK-en (n = {int(d['FHCW'].iloc[0])}); cél csak jan. 31-ig", "a dolgozók %-a")
    p0, p1 = (pd.Timestamp(t) for t in C.PLATEAU)
    a3.axvspan(p0, p1, color=GRID, alpha=0.5, lw=0)
    a3.text(p0 + (p1 - p0) / 2, a3.get_ylim()[1] * 0.97, "plató", ha="center", va="top", fontsize=8, color=INK2)

    band(a4, d, "alfa")
    style(a4, "Alfa-variáns aránya a fertőzöttek között", "%")
    a4.set_ylim(0, 102)
    a4.axhline(50, color=GRID, lw=1)
    a4.axvspan(pd.Timestamp("2021-02-10"), pd.Timestamp("2021-02-20"), color=INK2, alpha=0.12, lw=0)
    a4.text(pd.Timestamp("2021-02-21"), 8, "irodalom: domináns febr. közepén\n(Róka et al. 2022, szennyvíz)", fontsize=8, color=INK2)

    # Közvetlen címkék az első panelen, jelmagyarázat felül
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [Line2D([], [], **SIM), Patch(color=SIM["color"], alpha=0.18), Line2D([], [], **REAL)]
    labels = [f"panSim {name} (átlag, {n_runs} futás)", "futások 5–95%-a",
              "valós (koronahun a populációra skálázva; SZTE-kiesés)"]
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.985))
    fig.text(0.5, 0.005, "A pontozott függőleges vonal a 2. és 3. hullám határa (2021-02-01).",
             ha="center", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))

    OUT.mkdir(exist_ok=True)
    out = OUT / f"jelolt_{name}.png"
    fig.savefig(out, dpi=160)
    print(out)


if __name__ == "__main__":
    main()
