"""panSim újraillesztés (README.md): minden forgatókönyv a valós adathoz mérve, hullámonként.

Célok (koronahun, a szimulált populációra skálázva; pansim_common.real.load_real):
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
  python refit_eval.py --elotag r1b_         # csak ezek (a --csak és az --elotag az archívumban is keres)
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
sys.path.insert(0, str(here.parent))
from pansim_common import config as C, metrics, real as R, sim  # noqa: E402
from pansim_common.metrics import fmt  # noqa: E402
from pansim_common.plots import GRID, INK, INK2  # noqa: E402

RESULTS = here / "results"
OUT = here / "outputs"
START, END_DAY, N_POP, WAVES = C.START, C.FIT_END_DAY, C.N_ALL, C.WAVES
# Referenciák: a validált beállítás (kizárólagos JEK nélkül és vele, 20 futás)
REFERENCES = {
    "ref_validalt_baseline": C.EXPERIMENTS / "hcw_interventions/results_hci_split/baseline",
    "ref_covidExcl_JEK_hospInf10": C.EXPERIMENTS / "szte_covid_center/results/covidExcl_focusJEK_hospInf10",
}


def scenario_metrics(name, df, real, reg, szte, cel_arany):
    d = df[df["day"] <= END_DAY]
    m = d.groupby("day").mean(numeric_only=True)
    h = sim.hosp(m).to_numpy()
    D = m["D1"].to_numpy() - m["D1"].iloc[0]
    ni = m["NI"].to_numpy()
    row = {"forgatokonyv": name, "futas": d["run"].nunique()}
    for w, (a, b) in WAVES.items():
        inf_w = ni[a:b + 1].sum()
        row[f"fertozes_{w}_pct"] = 100 * inf_w / N_POP
        row[f"reg_per_fert_{w}"] = (reg[b] - (reg[a - 1] if a > 0 else 0.0)) / inf_w
    hm = metrics.wave_metrics(h, D, real["hosp"], real["deaths"])
    row.update({k: v for k, v in hm.items() if k.endswith(("_arany", "_elteres"))})
    # kórházban lévők az intenzív osztály utáni lábadozókkal (R_h) együtt: az irodalmi ápolási idő a teljes bent
    # töltött időt jelenti, ezért a 2026-os progressziónál ezt érdemes a koronahunhoz mérni
    hrh = metrics.wave_metrics(h + m["R_h"].to_numpy(), D, real["hosp"], real["deaths"])
    row.update({f"H_Rh_csucs_{w}_arany": hrh[f"H_csucs_{w}_arany"] for w in WAVES})
    row["fertozes_ossz_pct"] = 100 * ni.sum() / N_POP
    row["reg_per_fert_ossz"] = reg[END_DAY] / ni.sum()
    row["hal_ossz_arany"] = D[END_DAY] / real["deaths"].iloc[END_DAY]
    row["IFR_pct"] = 100 * D[END_DAY] / ni.sum()
    # tünetmentes arány: I2, I3, I4 átlagos hossza egyaránt 4 nap, így a személynapok aránya az ágak aránya
    row["tunetmentes_arany"] = m["I2"].sum() / (m["I2"] + m["I3"] + m["I4"]).sum()
    if "MUT" in d:
        alfa = sim.variant_share(d, 0).groupby(d["day"]).mean()
        row["alfa50_datum"] = C.day_to_date(int((alfa >= 50).idxmax())).date() if (alfa >= 50).any() else None
    fs = metrics.fit_stats(h, real["hosp"])
    row["H_r"], row["H_rmse"] = fs["r"], fs["rmse"]
    if cel_arany:
        row["reg_per_fert_elteres"] = row["reg_per_fert_ossz"] / cel_arany
    curves = {"hosp": h, "deaths": D, "cum_inf_pct": 100 * np.cumsum(ni) / N_POP}
    if "FHCW" in m:
        a = sim.focus_absence(m)
        a.index = C.day_to_date(a.index)
        am = metrics.absence_metrics(a, szte, waves={"w2": WAVES["w2"]})
        row["mert_kor_fo"] = int(m["FHCW"].iloc[0])
        row.update({k: am[k] for k in ("kieses_csucs", "kieses_csucs_datum", "kieses_plato", "kieses_rmse_w2")})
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
    real = R.load_real().loc[:END_DAY]
    reg = R.registered_cumulative(END_DAY)
    szte = R.load_szte()

    dirs = {} if args.nincs_referencia else {k: v for k, v in REFERENCES.items() if (v / "all_runs.tsv").exists()}
    roots = [RESULTS, sim.archived(RESULTS)] if (args.csak or args.elotag) else [RESULTS]
    dirs.update(sim.scenario_dirs(*roots, names=args.csak or None, prefix=args.elotag))
    if not dirs:
        sys.exit(f"Nincs kiértékelhető futás: {RESULTS} üres, és a referenciák sincsenek meg.")

    rows, curves = [], {}
    for name, path in dirs.items():
        row, c = scenario_metrics(name, sim.load_scenario(path), real, reg, szte, args.cel_arany)
        rows.append(row)
        curves[name] = c
    t = pd.DataFrame(rows)
    rh = real["hosp"].to_numpy()
    real_row = {"forgatokonyv": "VALÓS", "H_csucs_w2_arany": np.nanmax(rh[:WAVES["w3"][0]]),
                "H_csucs_w3_arany": np.nanmax(rh[WAVES["w3"][0]:]), "hal_ossz_arany": real["deaths"].iloc[-1],
                **metrics.szte_reference(szte), "reg_per_fert_ossz": args.cel_arany}
    t.round(3).to_csv(OUT / "refit_eval.csv", index=False)
    write_md(t, real_row, args.cel_arany)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        print(t.round(2).set_index("forgatokonyv").T.to_string())
    print(f"\nValós: kórházi csúcs {real_row['H_csucs_w2_arany']:.0f} / {real_row['H_csucs_w3_arany']:.0f} fő, "
          f"halálozás {real_row['hal_ossz_arany']:.0f} fő, regisztrált eset {reg[END_DAY]:.0f} "
          f"({100 * reg[END_DAY] / N_POP:.1f}%), SZTE-csúcs {real_row['kieses_csucs']:.1f}%")
    plot(curves, real, szte, reg)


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
