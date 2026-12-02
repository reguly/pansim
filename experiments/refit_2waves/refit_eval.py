"""panSim újraillesztés (README.md): minden forgatókönyv a valós adathoz mérve, hullámonként.

Célok (koronahun, a szimulált populációra skálázva; kalibracio.load_real):
  - kórházi COVID-betegek (I5_h + I6_h): csúcs és csúcsnap hullámonként, korreláció és RMSE 2021-06-30-ig;
  - COVID-halálozás (D1) hullámonként;
  - átfertőződés: a szimulált új fertőzések (NI) a populáció %-ában, és a regisztrált esetek / szimulált fertőzések
    aránya (korona_hun.xlsx, "Regisztrált esetek száma"); a célarány a --cel-arany kapcsolóval adható meg.
Validáció (nem illesztési cél): a mért HCW-kör (FHCW, --hcwFocus) kiesése az SZTE-görbe mellett.

Hullámok: 2. = 0-130. nap (2020-09-23 - 2021-01-31), 3. = 131-280. nap (2021-02-01 - 2021-06-30).

Használat (bárhonnan):
  python refit_eval.py                       # results/ minden forgatókönyve + a referenciák
  python refit_eval.py --cel-arany 0.15      # a regisztrált / fertőzés célarány (pl. szeroprevalenciából)
  python refit_eval.py --csak s1_ref s1_inf115_prog070
Kimenet (outputs/ git-ignored, az SZTE-görbe bizalmas): outputs/refit_eval.csv, .md, .png
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
REPO = here.parent.parent
sys.path.insert(0, str(here.parent / "hcw_interventions"))
sys.path.insert(0, str(here.parent / "hcw_interventions/ODE"))
from hcw import load  # noqa: E402
import kalibracio as K  # noqa: E402

RESULTS = here / "results"
OUT = here / "outputs"
SZTE_CSV = here.parent / "validation_1yr/data/hungarian_data/szte_kieso_digitalizalt.csv"
KORONA_XLSX = REPO / "korona_hun.xlsx"
START = pd.Timestamp("2020-09-23")  # panSim 0. nap
END_DAY = 280                       # 2021-06-30
N_POP = 178_746
HU_POP = 9_700_000
WAVES = {"w2": (0, 130), "w3": (131, END_DAY)}
PLATEAU = ("2020-09-29", "2020-10-27")
# Referenciák: a mostani validált beállítás (kizárólagos JEK nélkül és vele, 20 futás)
REFERENCES = {
    "ref_validalt_baseline": REPO / "experiments/hcw_interventions/results_hci_split/baseline",
    "ref_covidExcl_JEK_hospInf10": REPO / "experiments/szte_covid_center/results/covidExcl_focusJEK_hospInf10",
}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e1e0d9"


def registered_cumulative():
    """A regisztrált esetek kumulált száma a 0. naptól, napra, a populációra skálázva."""
    x = pd.read_excel(KORONA_XLSX, sheet_name="koronahun", header=0)
    reg = x.set_index(x.columns[0])[x.columns[1]].astype(float)
    days = START + pd.to_timedelta(np.arange(END_DAY + 1), "D")
    reg = reg.reindex(reg.index.union(days)).ffill().reindex(days)
    reg_before = float(x.set_index(x.columns[0])[x.columns[1]].loc[:START - pd.Timedelta(days=1)].dropna().iloc[-1])
    return (reg.to_numpy() - reg_before) * N_POP / HU_POP


def scenario_metrics(name, df, real, reg, szte, cel_arany):
    d = df[df["day"] <= END_DAY]
    m = d.groupby("day").mean(numeric_only=True)
    n_runs = d["run"].nunique()
    h = (m["I5_h"] + m["I6_h"]).to_numpy()
    D = m["D1"].to_numpy() - m["D1"].iloc[0]
    ni = m["NI"].to_numpy()
    rh, rd = real["hosp"].to_numpy(), real["deaths"].to_numpy()
    ok = ~np.isnan(rh)
    row = {"forgatokonyv": name, "futas": n_runs}
    for w, (a, b) in WAVES.items():
        inf_w = ni[a:b + 1].sum()
        reg_w = reg[b] - (reg[a - 1] if a > 0 else 0.0)
        row[f"fertozes_{w}_pct"] = 100 * inf_w / N_POP
        row[f"reg_per_fert_{w}"] = reg_w / inf_w
        row[f"H_csucs_{w}_arany"] = h[a:b + 1].max() / np.nanmax(rh[a:b + 1])
        row[f"H_csucsnap_{w}_elteres"] = int(np.argmax(h[a:b + 1]) - np.nanargmax(rh[a:b + 1]))
        row[f"hal_{w}_arany"] = (D[b] - D[a - 1 if a > 0 else 0]) / (rd[b] - rd[a - 1 if a > 0 else 0])
    # kórházban lévők az intenzív osztály utáni lábadozókkal (R_h) együtt: az irodalmi ápolási idő a teljes bent
    # töltött időt jelenti, ezért a 2026-os progressziónál ezt érdemes a koronahunhoz mérni
    h_rh = h + m["R_h"].to_numpy()
    for w, (a, b) in WAVES.items():
        row[f"H_Rh_csucs_{w}_arany"] = h_rh[a:b + 1].max() / np.nanmax(rh[a:b + 1])
    row["fertozes_ossz_pct"] = 100 * ni.sum() / N_POP
    row["reg_per_fert_ossz"] = reg[END_DAY] / ni.sum()
    row["hal_ossz_arany"] = D[END_DAY] / rd[END_DAY]
    row["IFR_pct"] = 100 * D[END_DAY] / ni.sum()
    # tünetmentes arány: I2, I3, I4 átlagos hossza egyaránt 4 nap, így a személynapok aránya az ágak aránya
    row["tunetmentes_arany"] = m["I2"].sum() / (m["I2"] + m["I3"] + m["I4"]).sum()
    if "MUT" in d:
        alfa = d["MUT"].astype(str).str.split(",").str[0].astype(float).groupby(d["day"]).mean()
        row["alfa50_datum"] = (START + pd.Timedelta(days=int((alfa >= 50).idxmax()))).date() if (alfa >= 50).any() else None
    row["H_r"] = np.corrcoef(h[ok], rh[ok])[0, 1]
    row["H_rmse"] = float(np.sqrt(np.mean((h[ok] - rh[ok]) ** 2)))
    if cel_arany:
        row["reg_per_fert_elteres"] = row["reg_per_fert_ossz"] / cel_arany
    curves = {"hosp": h, "deaths": D, "cum_inf_pct": 100 * np.cumsum(ni) / N_POP}
    if "FHCW" in m:
        a = 100 * (m["FHCWH"] + m["FHCWD"] + m["FHCWQI"] + m["FHCWQN"]) / m["FHCW"]
        a.index = START + pd.to_timedelta(a.index, "D")
        w2 = a.loc[:START + pd.Timedelta(days=WAVES["w2"][1])]
        row["mert_kor_fo"] = int(m["FHCW"].iloc[0])
        row["kieses_csucs"] = w2.max()
        row["kieses_csucs_datum"] = w2.idxmax().date()
        row["kieses_plato"] = a.loc[PLATEAU[0]:PLATEAU[1]].mean()
        obs = szte.loc[START:START + pd.Timedelta(days=WAVES["w2"][1])]
        row["kieses_rmse_w2"] = float(np.sqrt(((a.reindex(obs.index) - obs) ** 2).mean()))
        curves["absence"] = a
    return row, curves


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cel-arany", type=float, default=None,
                    help="cél: regisztrált esetek / fertőzések 2021-06-30-ig (pl. szeroprevalenciából)")
    ap.add_argument("--csak", nargs="*", help="csak ezek a forgatókönyvek (a results/ mappából)")
    ap.add_argument("--elotag", help="csak az ezzel kezdődő forgatókönyvek (pl. r0_)")
    ap.add_argument("--nincs-referencia", action="store_true", help="a referenciafutások nélkül")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    real = K.load_real().loc[:END_DAY]
    reg = registered_cumulative()
    szte = pd.read_csv(SZTE_CSV, comment="#", parse_dates=["datum"]).set_index("datum")["kieso_szazalek"]

    dirs = {} if args.nincs_referencia else {k: v for k, v in REFERENCES.items() if (v / "all_runs.tsv").exists()}
    if RESULTS.exists():
        for p in sorted(RESULTS.iterdir()):
            if ((p / "all_runs.tsv").exists() and (not args.csak or p.name in args.csak)
                    and (not args.elotag or p.name.startswith(args.elotag))):
                dirs[p.name] = p
    if not dirs:
        sys.exit(f"Nincs kiértékelhető futás: {RESULTS} üres, és a referenciák sincsenek meg.")

    rows, curves = [], {}
    for name, path in dirs.items():
        row, c = scenario_metrics(name, load.load_scenario(path), real, reg, szte, args.cel_arany)
        rows.append(row)
        curves[name] = c
    t = pd.DataFrame(rows)
    real_row = {"forgatokonyv": "VALÓS", "H_csucs_w2_arany": np.nanmax(real["hosp"].to_numpy()[:131]),
                "H_csucs_w3_arany": np.nanmax(real["hosp"].to_numpy()[131:]), "hal_ossz_arany": real["deaths"].iloc[-1],
                "kieses_csucs": szte.loc[START:START + pd.Timedelta(days=130)].max(),
                "kieses_plato": szte.loc[PLATEAU[0]:PLATEAU[1]].mean(),
                "reg_per_fert_ossz": args.cel_arany}
    t.round(3).to_csv(OUT / "refit_eval.csv", index=False)
    write_md(t, real_row, args.cel_arany)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        print(t.round(2).set_index("forgatokonyv").T.to_string())
    print(f"\nValós: kórházi csúcs {real_row['H_csucs_w2_arany']:.0f} / {real_row['H_csucs_w3_arany']:.0f} fő, "
          f"halálozás {real_row['hal_ossz_arany']:.0f} fő, regisztrált eset {reg[END_DAY]:.0f} "
          f"({100 * reg[END_DAY] / N_POP:.1f}%), SZTE-csúcs {real_row['kieses_csucs']:.1f}%")
    plot(curves, real, szte, reg)


def fmt(v, d=2):
    return "–" if v is None or pd.isna(v) else f"{v:.{d}f}".replace(".", ",")


def write_md(t, real, cel):
    head = ["forgatókönyv", "futás", "fertőzés 2. / 3. h. (% pop.)", "regisztrált / fertőzés", "kórházi csúcs 2. / 3. h.",
            "csúcsnap eltérés 2. / 3. h. (nap)", "halálozás 2. / 3. h.", "halálozás össz.", "H r",
            "kórházi csúcs R_h-val 2. / 3. h.", "IFR (%)", "tünetmentes", "alfa > 50%", "kiesés csúcs (plató)"]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for _, r in t.iterrows():
        kies = "–" if pd.isna(r.get("kieses_csucs")) else f"{fmt(r.kieses_csucs, 1)}% ({fmt(r.kieses_plato, 1)}%)"
        lines.append("| " + " | ".join([
            f"`{r.forgatokonyv}`", str(r.futas),
            f"{fmt(r.fertozes_w2_pct, 1)} / {fmt(r.fertozes_w3_pct, 1)}", fmt(r.reg_per_fert_ossz),
            f"{fmt(r.H_csucs_w2_arany)} / {fmt(r.H_csucs_w3_arany)}",
            f"{r.H_csucsnap_w2_elteres:+d} / {r.H_csucsnap_w3_elteres:+d}",
            f"{fmt(r.hal_w2_arany)} / {fmt(r.hal_w3_arany)}", fmt(r.hal_ossz_arany), fmt(r.H_r, 3),
            f"{fmt(r.H_Rh_csucs_w2_arany)} / {fmt(r.H_Rh_csucs_w3_arany)}", fmt(r.IFR_pct),
            fmt(r.tunetmentes_arany), str(r.get("alfa50_datum") or "–"), kies]) + " |")
    lines.append(f"| **VALÓS** | | | {fmt(cel) if cel else 'nincs még célérték'} | 1 / 1 | 0 / 0 | 1 / 1 | 1 | | "
                 f"1 / 1 | Levin kb. 1,1 | 0,19–0,40 | 2021. febr. közepe (szennyvíz) | "
                 f"{fmt(real['kieses_csucs'], 1)}% ({fmt(real['kieses_plato'], 1)}%) |")
    (OUT / "refit_eval.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def plot(curves, real, szte, reg):
    names = list(curves)
    cmap = plt.get_cmap("viridis", max(len(names), 2))
    ref_styles = iter([(INK2, "--"), ("#eb6834", ":")])
    style = {n: next(ref_styles) if n.startswith("ref_") else (cmap(i), "-") for i, n in enumerate(names)}
    dates = START + pd.to_timedelta(np.arange(END_DAY + 1), "D")
    fig, axes = plt.subplots(2, 2, figsize=(16, 10), facecolor="#fcfcfb")
    panels = [(axes[0, 0], "hosp", real["hosp"].to_numpy(), "kórházi COVID-betegek (fő)"),
              (axes[0, 1], "deaths", real["deaths"].to_numpy(), "kumulált COVID-halálozás (fő)"),
              (axes[1, 0], "cum_inf_pct", 100 * reg / N_POP, "kumulált fertőzés (a populáció %-a)")]
    for ax, key, ref, ylab in panels:
        for n in names:
            c, ls = style[n]
            y = curves[n][key]
            ax.plot(dates[:len(y)], y, color=c, ls=ls, lw=1.6, label=n)
        lab = "regisztrált esetek (valós)" if key == "cum_inf_pct" else "valós (koronahun, arányosítva)"
        ax.plot(dates, ref, color=INK, lw=2.4, label=lab)
        ax.set_ylabel(ylab, color=INK2)
    ax = axes[1, 1]
    for n in names:
        if "absence" in curves[n]:
            c, ls = style[n]
            a = curves[n]["absence"].loc[:dates[-1]]
            ax.plot(a.index, a, color=c, ls=ls, lw=1.6, label=n)
    ax.plot(szte.loc[:dates[-1]].index, szte.loc[:dates[-1]], color=INK, lw=2.4, marker="o", ms=3, label="SZTE (valós)")
    ax.set_ylabel("kieső dolgozók a mért körben (%)", color=INK2)
    ax.set_title("Validáció: HCW-kiesés (nem illesztési cél)", fontsize=10, color=INK)
    axes[0, 0].legend(fontsize=7, frameon=False, ncol=2)
    for a in axes.ravel():
        a.grid(alpha=0.4, color=GRID)
        a.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
        a.set_facecolor("#fcfcfb")
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.suptitle("panSim újraillesztés: forgatókönyvek a valós adat mellett (futások átlaga, 2020-09-23 – 2021-06-30)",
                 fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "refit_eval.png", dpi=130, facecolor="#fcfcfb")


if __name__ == "__main__":
    main()
