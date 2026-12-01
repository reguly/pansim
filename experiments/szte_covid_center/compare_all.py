"""SZTE COVID-centre test: every COVID-hospital scenario so far in one table, against the real data.

Rounds 1-3 (README.md): redirection to the JEK (+ mild cases, + Korányi), the infectiousness of hospitalised COVID
patients (hospInf 0.1-1.0) and the exclusive COVID centre (covidExcl). Each scenario is compared with
  - the SZTE HCW absence curve (confidential): wave-2 peak of the mean curve (+ 5-95 % of per-run peaks), peak date,
    Sept-Oct plateau, RMSE on the SZTE dates in waves 2 and 3;
  - the city against korona_hun.xlsx scaled to the simulated city (kalibracio.load_real): hospitalised COVID patients
    (peak per wave, correlation, RMSE), COVID deaths (per wave and total), new infections in the year.
The earlier baseline (hcw_interventions/results_hci_split/baseline) has no focus-HCW columns: city only.

"eltérés" = geometric mean of the model/real ratios of the HCW peak, the plateau, both hospital peaks and the total
deaths (exp(mean |ln ratio|) - 1): 0 = all five hit, 0.2 = off by 20 % on average.

Outputs (outputs/ is git-ignored, the SZTE curve is confidential):
  outputs/osszes_osszevetes.csv, outputs/osszes_osszevetes.md,
  outputs/osszes_heatmap.png (every scenario x metric, model / real), outputs/osszes_tradeoff.png
Run from anywhere:  python compare_all.py
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "hcw_interventions"))
sys.path.insert(0, str(here.parent / "hcw_interventions/ODE"))
from hcw import load  # noqa: E402
import kalibracio as K  # noqa: E402

RESULTS = here / "results"
OLD = here.parent / "hcw_interventions/results_hci_split/baseline"
OUT = here / "outputs"
SZTE_CSV = here.parent / "validation_1yr/data/hungarian_data/szte_kieso_digitalizalt.csv"
START = pd.Timestamp("2020-09-23")  # panSim day 0
END_DAY = 280  # 2021-06-30
W2, W3 = (0, 130), (131, END_DAY)  # 2020-09-23..2021-01-31, 2021-02-01..2021-06-30
PLATEAU = ("2020-09-29", "2020-10-27")

# scenario -> (round, placement of the COVID patients, infectiousness of I5_h/I6_h, measured HCW group)
SCEN = {
    "korabbi_baseline": ("0", "nincs", 0.1, None),
    "baseline_szte": ("1", "nincs", 0.1, "központ"),
    "baseline_focusJEK": ("1", "nincs", 0.1, "JEK"),
    "covidCenter": ("1", "irányítva", 0.1, "központ"),
    "covidCenter_focusJEK": ("1", "irányítva", 0.1, "JEK"),
    "covidCenterMild": ("1", "irányítva + enyhe", 0.1, "központ"),
    "covidCenterKoranyi": ("1", "irányítva + Korányi", 0.1, "központ"),
    "covidCenter_hospInf03": ("2", "irányítva", 0.3, "központ"),
    "covidCenter_hospInf05": ("2", "irányítva", 0.5, "központ"),
    "covidCenter_hospInf07": ("2", "irányítva", 0.7, "központ"),
    "covidCenter_hospInf10": ("2", "irányítva", 1.0, "központ"),
    "covidCenter_focusJEK_hospInf10": ("2", "irányítva", 1.0, "JEK"),
    "baseline_hospInf10": ("2", "nincs", 1.0, "központ"),
    "covidExcl": ("3", "kizárólagos", 0.1, "központ"),
    "covidExcl_hospInf03": ("3", "kizárólagos", 0.3, "központ"),
    "covidExcl_hospInf10": ("3", "kizárólagos", 1.0, "központ"),
    "covidExcl_focusJEK_hospInf10": ("3", "kizárólagos", 1.0, "JEK"),
}
# colour = placement family (reference palette, first three categorical slots + neutral grey)
FAMILY = {"nincs": "#898781", "irányítva": "#2a78d6", "irányítva + enyhe": "#1baf7a",
          "irányítva + Korányi": "#1baf7a", "kizárólagos": "#eb6834"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"


def label(s):
    _, place, inf, group = SCEN[s]
    return f"{place} · {fmt(inf, 1)} · {group or 'csak város'}"


def fmt(v, d=2):
    return "–" if pd.isna(v) else f"{v:.{d}f}".replace(".", ",")


def main():
    OUT.mkdir(exist_ok=True)
    old = load.load_scenario(OLD)
    old.insert(0, "scenario", "korabbi_baseline")
    df = pd.concat([old, load.load_all(RESULTS)], ignore_index=True)
    df = df[df["scenario"].isin(SCEN)].copy()
    missing = [s for s in SCEN if s not in set(df["scenario"])]
    if missing:
        print("hiányzó forgatókönyvek:", missing)
    df["date"] = START + pd.to_timedelta(df["day"], "D")
    df["hosp"] = df["I5_h"] + df["I6_h"]
    if "FHCW" in df:
        df["absence"] = 100 * (df["FHCWH"] + df["FHCWD"] + df["FHCWQI"] + df["FHCWQN"]) / df["FHCW"]

    szte = pd.read_csv(SZTE_CSV, comment="#", parse_dates=["datum"]).set_index("datum")["kieso_szazalek"]
    real = K.load_real().loc[:END_DAY]
    rh, rd = real["hosp"].to_numpy(), real["deaths"].to_numpy()
    ok = ~np.isnan(rh)
    szte_peak = szte.loc[START:START + pd.Timedelta(days=W2[1])].max()
    szte_peak_date = szte.loc[START:START + pd.Timedelta(days=W2[1])].idxmax()
    szte_plateau = szte.loc[PLATEAU[0]:PLATEAU[1]].mean()

    names = [s for s in SCEN if s in set(df["scenario"])]
    mean = df.groupby(["scenario", "day"])[["hosp", "D1", "absence"]].mean()
    rows = []
    for s in names:
        rnd, place, inf, group = SCEN[s]
        d, m = df[df["scenario"] == s], mean.loc[s]
        h = m["hosp"].to_numpy()[:END_DAY + 1]
        D = m["D1"].to_numpy()[:END_DAY + 1] - m["D1"].iloc[0]
        row = {"scenario": s, "kor": rnd, "elhelyezes": place, "fertozokepesseg": inf, "mert_kor": group or "–",
               "FHCW": int(d["FHCW"].iloc[0]) if group else np.nan}
        if group:
            a = m["absence"]
            a.index = START + pd.to_timedelta(a.index, "D")
            w2 = a.loc[:START + pd.Timedelta(days=W2[1])]
            pk = d[d["day"] <= W2[1]].groupby("run")["absence"].max()
            row.update(kieses_csucs=w2.max(), kieses_csucs_q05=pk.quantile(0.05),
                       kieses_csucs_q95=pk.quantile(0.95), kieses_csucs_datum=w2.idxmax().date(),
                       csucs_keses_nap=(w2.idxmax() - szte_peak_date).days,
                       plato=a.loc[PLATEAU[0]:PLATEAU[1]].mean())
            for w, (lo, hi) in {"w2": W2, "w3": W3}.items():
                obs = szte.loc[START + pd.Timedelta(days=lo):START + pd.Timedelta(days=hi)]
                row[f"kieses_rmse_{w}"] = float(np.sqrt(((a.reindex(obs.index) - obs) ** 2).mean()))
            row["kieses_csucs_arany"] = row["kieses_csucs"] / szte_peak
            row["plato_arany"] = row["plato"] / szte_plateau
        row.update(
            H_csucs_w2=h[W2[0]:W2[1] + 1].max(), H_csucs_w3=h[W3[0]:W3[1] + 1].max(),
            H_csucs_w2_arany=h[W2[0]:W2[1] + 1].max() / np.nanmax(rh[W2[0]:W2[1] + 1]),
            H_csucs_w3_arany=h[W3[0]:W3[1] + 1].max() / np.nanmax(rh[W3[0]:W3[1] + 1]),
            H_r=np.corrcoef(h[ok], rh[ok])[0, 1], H_rmse=float(np.sqrt(np.mean((h[ok] - rh[ok]) ** 2))),
            hal_w2_arany=(D[W2[1]] - D[W2[0]]) / (rd[W2[1]] - rd[W2[0]]),
            hal_w3_arany=(D[W3[1]] - D[W2[1]]) / (rd[W3[1]] - rd[W2[1]]),
            hal_ossz=D[END_DAY], hal_ossz_arany=D[END_DAY] / rd[END_DAY],
            uj_fertozes_ev=d.groupby("run")["NI"].sum().mean())
        if group:
            r = [row[k] for k in ("kieses_csucs_arany", "plato_arany", "H_csucs_w2_arany", "H_csucs_w3_arany",
                                  "hal_ossz_arany")]
            row["elteres"] = float(np.exp(np.mean(np.abs(np.log(r)))) - 1)
        rows.append(row)
    t = pd.DataFrame(rows)
    real_row = {"scenario": "VALÓS", "kieses_csucs": szte_peak, "kieses_csucs_datum": szte_peak_date.date(),
                "plato": szte_plateau, "H_csucs_w2": np.nanmax(rh[W2[0]:W2[1] + 1]),
                "H_csucs_w3": np.nanmax(rh[W3[0]:W3[1] + 1]), "hal_ossz": rd[END_DAY]}
    t_out = pd.concat([t, pd.DataFrame([real_row])], ignore_index=True)
    t_out.round(3).to_csv(OUT / "osszes_osszevetes.csv", index=False)
    write_md(t, real_row)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        print(t_out.round(2).set_index("scenario").T.to_string())
    heatmap(t)
    tradeoff(t, mean, szte, real)


def write_md(t, real):
    cols = [("forgatókönyv", lambda r: f"`{r.scenario}`"), ("kör", lambda r: r.kor),
            ("elhelyezés", lambda r: r.elhelyezes), ("fert.", lambda r: fmt(r.fertozokepesseg, 1)),
            ("mért kör", lambda r: r.mert_kor),
            ("kiesés csúcs % (5–95%)", lambda r: "–" if pd.isna(r.get("kieses_csucs")) else
             f"{fmt(r.kieses_csucs)} ({fmt(r.kieses_csucs_q05, 1)}–{fmt(r.kieses_csucs_q95, 1)})"),
            ("csúcs késése (nap)", lambda r: "–" if pd.isna(r.get("csucs_keses_nap")) else
             f"{int(r.csucs_keses_nap):+d}"),
            ("plató %", lambda r: fmt(r.get("plato"))), ("RMSE 2. h.", lambda r: fmt(r.get("kieses_rmse_w2"))),
            ("H-csúcs 2. h. / valós", lambda r: fmt(r.H_csucs_w2_arany)),
            ("H-csúcs 3. h. / valós", lambda r: fmt(r.H_csucs_w3_arany)), ("H r", lambda r: fmt(r.H_r, 3)),
            ("halálozás 2. h. / valós", lambda r: fmt(r.hal_w2_arany)),
            ("halálozás 3. h. / valós", lambda r: fmt(r.hal_w3_arany)),
            ("halálozás össz. / valós", lambda r: fmt(r.hal_ossz_arany)),
            ("új fertőzés / év", lambda r: f"{r.uj_fertozes_ev:,.0f}".replace(",", " ")),
            ("eltérés", lambda r: fmt(r.get("elteres")))]
    lines = ["| " + " | ".join(c for c, _ in cols) + " |", "|" + "---|" * len(cols)]
    for _, r in t.iterrows():
        lines.append("| " + " | ".join(str(f(r)) for _, f in cols) + " |")
    lines.append(f"| **VALÓS** | | | | | {fmt(real['kieses_csucs'], 1)} ({real['kieses_csucs_datum']}) | 0 | "
                 f"{fmt(real['plato'])} | | 1 ({real['H_csucs_w2']:.0f} fő) | 1 ({real['H_csucs_w3']:.0f} fő) | | 1 | 1 | "
                 f"1 ({real['hal_ossz']:.0f} fő) | | |")
    (OUT / "osszes_osszevetes.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def heatmap(t):
    """Every scenario x metric as model / real on a log2 diverging scale (blue = too low, red = too high)."""
    metrics = [("kieses_csucs_arany", "kiesés\ncsúcsa"), ("plato_arany", "kiesés\nplatója"),
               ("H_csucs_w2_arany", "kórházi\ncsúcs 2. h."), ("H_csucs_w3_arany", "kórházi\ncsúcs 3. h."),
               ("hal_w2_arany", "halálozás\n2. h."), ("hal_w3_arany", "halálozás\n3. h."),
               ("hal_ossz_arany", "halálozás\nösszesen")]
    vals = t[[m for m, _ in metrics]].to_numpy(float)
    z = np.clip(np.log2(vals), -1, 1)
    cmap = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0efec", "#e34948"])
    fig, ax = plt.subplots(figsize=(13, 0.48 * len(t) + 2.4))
    ax.imshow(np.ma.masked_invalid(z), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    for i in range(len(t)):
        for j, (m, _) in enumerate(metrics):
            v = vals[i, j]
            if np.isnan(v):
                ax.text(j, i, "–", ha="center", va="center", color=INK2, fontsize=9)
                continue
            txt = fmt(v)
            if m == "kieses_csucs_arany":
                txt = f"{fmt(t['kieses_csucs'].iloc[i], 1)}%"
            elif m == "plato_arany":
                txt = f"{fmt(t['plato'].iloc[i], 1)}%"
            ax.text(j, i, txt, ha="center", va="center", fontsize=9,
                    color="white" if abs(z[i, j]) > 0.65 else INK)
    # per-row overall deviation in a right-hand column
    for i, e in enumerate(t["elteres"]):
        ax.text(len(metrics) - 0.35, i, "–" if pd.isna(e) else f"{fmt(100 * e, 0)}%", ha="left", va="center",
                fontsize=9, color=INK, fontweight="bold" if not pd.isna(e) and e == t["elteres"].min() else None)
    ax.text(len(metrics) - 0.35, -0.85, "átlagos\neltérés", ha="left", va="bottom", fontsize=9, color=INK2)
    ax.set_xticks(range(len(metrics)))
    ax.set_xticklabels([lab for _, lab in metrics], fontsize=9, color=INK2)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(t)))
    ax.set_yticklabels([label(s) for s in t["scenario"]], fontsize=9)
    for tick, s in zip(ax.get_yticklabels(), t["scenario"]):
        tick.set_color(INK)
    for i, s in enumerate(t["scenario"]):  # placement colour chip beside the label
        ax.add_patch(plt.Rectangle((-0.62, i - 0.32), 0.1, 0.64, color=FAMILY[SCEN[s][1]], clip_on=False,
                                   transform=ax.transData))
    rounds = t["kor"].to_numpy()
    for i in range(1, len(t)):
        if rounds[i] != rounds[i - 1]:
            ax.axhline(i - 0.5, color="white", lw=3)
    ax.axvline(1.5, color="white", lw=6)
    ax.set_xlim(-0.5, len(metrics) + 0.6)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    ax.tick_params(axis="y", pad=16)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-1, 1))
    cb = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.035, pad=0.02, aspect=50)
    cb.set_ticks(np.log2([0.5, 0.67, 0.8, 1, 1.25, 1.5, 2]))
    cb.set_ticklabels(["0,5", "0,67", "0,8", "1", "1,25", "1,5", "≥2"], fontsize=8)
    cb.set_label("modell / valós (kék: kevesebb, piros: több; a kiesésnél a cellában a modell %-os értéke)",
                 fontsize=9, color=INK2)
    cb.outline.set_visible(False)
    ax.set_title("Minden COVID-kórházas forgatókönyv a valós adathoz képest\n"
                 "HCW-kiesés: SZTE (csúcs 10,0%, plató 3,2%) · város: koronahun a város méretére arányosítva · "
                 "20 futás átlaga, 2020-09-23 – 2021-06-30", fontsize=11, color=INK, pad=42)
    fig.tight_layout()
    fig.savefig(OUT / "osszes_heatmap.png", dpi=150, facecolor="#fcfcfb")


def tradeoff(t, mean, szte, real):
    fig = plt.figure(figsize=(17, 10.5), facecolor="#fcfcfb")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1])
    h = t.dropna(subset=["kieses_csucs"])
    for k, (xcol, xlab) in enumerate([("H_csucs_w2_arany", "városi kórházi csúcs, 2. hullám / valós"),
                                      ("hal_ossz_arany", "városi COVID-halálozás 2021-06-30-ig / valós")]):
        ax = fig.add_subplot(gs[0, k])
        ax.axhspan(8, 12, color=GRID, alpha=0.5, lw=0)
        ax.axvspan(0.9, 1.1, color=GRID, alpha=0.5, lw=0)
        ax.axhline(10, color=INK2, lw=0.8, ls=":")
        ax.axvline(1, color=INK2, lw=0.8, ls=":")
        ax.plot(1, 10, marker="*", ms=18, color=INK, zorder=5)
        ax.annotate("cél", (1, 10), xytext=(8, 6), textcoords="offset points", fontsize=9, color=INK)
        for _, r in h.iterrows():
            c = FAMILY[r.elhelyezes]
            mk = "^" if r.mert_kor == "JEK" else "o"
            ax.vlines(r[xcol], r.kieses_csucs_q05, r.kieses_csucs_q95, color=c, alpha=0.45, lw=3)
            ax.plot(r[xcol], r.kieses_csucs, marker=mk, ms=9, color=c, mec="#fcfcfb", mew=1.5, zorder=4)
            if r.fertozokepesseg == 0.1:  # the 0.1 runs form one cluster, labelled once below
                continue
            ax.annotate(fmt(r.fertozokepesseg, 1), (r[xcol], r.kieses_csucs), xytext=(7, -3),
                        textcoords="offset points", fontsize=8, color=INK2)
        c01 = h[h["fertozokepesseg"] == 0.1]
        ax.annotate("fertőzőképesség 0,1\n(minden 1. körös és kontroll futás)",
                    (c01[xcol].min(), c01["kieses_csucs_q05"].min()), xytext=(0, -30), textcoords="offset points",
                    fontsize=8, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
        ax.set_xlabel(xlab, color=INK2)
        ax.set_ylabel("HCW-kiesés csúcsa a 2. hullámban (%), futásonként 5–95%", color=INK2)
        ax.grid(alpha=0.4, color=GRID)
        ax.set_ylim(0, 13)
        if k == 0:
            hs = [Line2D([], [], color=FAMILY[f], marker="o", ls="", ms=8, label=lab) for f, lab in
                  [("nincs", "nincs átirányítás"), ("irányítva", "JEK-be irányítva"),
                   ("irányítva + enyhe", "irányítva + enyhe esetek / Korányi"),
                   ("kizárólagos", "kizárólagos JEK")]]
            hs += [Line2D([], [], color=INK2, marker="o", ls="", ms=8, label="mért kör: klinikai központ (6811)"),
                   Line2D([], [], color=INK2, marker="^", ls="", ms=8, label="mért kör: JEK (1802)")]
            ax.legend(handles=hs, fontsize=8, loc="lower right", frameon=False)
            ax.set_title("A két cél egyszerre: HCW-kiesés (SZTE) és városi kórházi csúcs\n"
                         "a címkék a kórházi COVID-betegek fertőzőképességét jelölik; szürke sáv: ±10–20%",
                         fontsize=10, color=INK)
        else:
            ax.set_title("HCW-kiesés és városi halálozás", fontsize=10, color=INK)

    # time series of the key scenarios: JEK-measured absence vs SZTE, and the city's hospital curve vs koronahun
    key = [("baseline_focusJEK", "korabbi_baseline", "alapeset (0,1)", FAMILY["nincs"], "--"),
           ("covidCenter_focusJEK", "covidCenter", "JEK-be irányítva, 0,1", FAMILY["irányítva"], ":"),
           ("covidCenter_focusJEK_hospInf10", "covidCenter_hospInf10", "JEK-be irányítva, 1,0",
            FAMILY["irányítva"], "-"),
           ("covidExcl_focusJEK_hospInf10", "covidExcl_hospInf10", "kizárólagos JEK, 1,0", FAMILY["kizárólagos"],
            "-")]
    ax = fig.add_subplot(gs[1, 0])
    end = START + pd.Timedelta(days=END_DAY)
    for s, _, lab, c, ls in key:
        a = mean.loc[s, "absence"]
        a.index = START + pd.to_timedelta(a.index, "D")
        ax.plot(a.loc[:end].index, a.loc[:end], color=c, ls=ls, lw=2, label=lab)
    ax.plot(szte.loc[:end].index, szte.loc[:end], color=INK, lw=2.2, marker="o", ms=3, label="SZTE (valós)")
    ax.set_ylabel("kieső JEK-dolgozók (%)", color=INK2)
    ax.set_title("HCW-kiesés a JEK dolgozóira mérve (1802 fő)", fontsize=10, color=INK)
    ax.legend(fontsize=8, frameon=False)
    ax.grid(alpha=0.4, color=GRID)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))

    ax = fig.add_subplot(gs[1, 1])
    dates = START + pd.to_timedelta(np.arange(END_DAY + 1), "D")
    for _, s, lab, c, ls in key:
        ax.plot(dates, mean.loc[s, "hosp"].to_numpy()[:END_DAY + 1], color=c, ls=ls, lw=2, label=lab)
    ax.plot(dates, real["hosp"].to_numpy(), color=INK, lw=2.2, label="koronahun (arányosítva)")
    ax.set_ylabel("kórházi COVID-betegek a városban (fő)", color=INK2)
    ax.set_title("Városi kórházi COVID-betegek", fontsize=10, color=INK)
    ax.legend(fontsize=8, frameon=False)
    ax.grid(alpha=0.4, color=GRID)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    for a in fig.axes:
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
        a.set_facecolor("#fcfcfb")
    fig.suptitle("COVID-kórházas forgatókönyvek: SZTE HCW-kiesés és a városi járvány egyszerre (20 futás átlaga)",
                 fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "osszes_tradeoff.png", dpi=150, facecolor="#fcfcfb")


if __name__ == "__main__":
    main()
