"""Csökkentett (A) illesztés: kevesebb szabad paraméter, a többi irodalmi / panSim-értéken rögzítve.

Kiindulás: a témavezetői visszajelzés szerint az (A) illesztés néhány paramétere nem reális, és túl sok a
szabad paraméter. A rögzített értékek forrásai (lásd PARAMETEREK.md):
  - Polcz et al. 2025, PLOS Comput Biol 21(5): e1013028 ("Smart epidemic control"), SLPIAHDR-modell,
    a repóban: matlab/Study2/Step2_Manual_Parameter_Calibration.m, The_ODE_model_and_params.pdf
  - a csoport panSim-re kalibrált paramétertáblája: matlab/Parameters/Par_HUN_2024-02-26_Agens_Wild.xlsx
    (vad típus: Period_P 3, Period_I 4, Period_H 12, Pr_I 0,6, Pr_H 0,076, Pr_D 0,205, beta0 0,33)
A SIHDR-modellben nincs lappangó (L), tünetek előtti (P) és tünetmentes (A) szakasz, ezért:
  tau_I = 1/(Period_P + Period_I) = 1/7     a teljes fertőző időszak
  p_H   = Pr_I * Pr_H = 0,6 * 0,076 = 0,0456 kórházba kerülés fertőzésenként
  p_D   = Pr_D = 0,205,  tau_H = 1/12,  omega = 0 (a cikkben nincs védettségvesztés)
  beta_PH = theta*sigma_w*beta_p*q_H a v3 felbontásával, q_H = 0,1 (cikk és panSim; a v3-ban 0,7)
          = 0,5 * 0,3 * (1/3) * 0,1 = 0,005
Szabad marad: rho_c, kappa_comm és a c(t) (6 hetente, 10 csomópont). Változatok:
  R42_LOS10  a fenti forrásértékek, kórházi idő 10 nap (a panSim I5_h/I6_h átlagos hossza)
  T42        témavezetői értékek (SIHDR_HCW_A_kalibralt_reviewed.m, 2026-11-26): tau_I = 1/6 (variánsfüggő),
             omega = 1/365, p_D = 0,176, c(t) >= 0,2 (a nyári 0,05 nem reális); kórházi idő 10 nap
  T42_LOS12  mint T42, kórházi idő 12 nap (cikk, tábla)
Mindegyikben a kiszűrt fertőzött HCW-k aránya c_test = p_teszt * érzékenység = 0,467 * 0,75 = 0,35
(érzékenység: témavezetői érték), és a kórházi kimenet a javított egyenlettel (tau_H*DA) számol.

Futtatás: python kalibracio_csokkentett.py   (kimenet: kalibracio_kimenet/csokkentett/)
"""
import json

import numpy as np
import pandas as pd

import kalibracio as K

OUT = K.OUT / "csokkentett"
ROGZITETT = dict(          # rögzített értékek (a nem felsoroltak az (A)-val azonosak)
    beta=1/3, tau_I=1/7, p_H_c=0.0456, hpr=1.0, p_D=0.205, LOS=10.0, omega=0.0,
    beta_PH=0.5*0.3*(1/3)*0.1, beta_HH=0.5*0.3*(1/3)*0.1, erzekenyseg=0.75, p_teszt=0.35/0.75, c_test=0.35,
)
TEMAVEZETO = dict(tau_I=1/6, omega=1/365, p_D=0.176)
SZABAD = [("rho_c", 1.0, 0.1, 3.0), ("kappa_comm", 0.5, 0.0, 5.0)]
VALTOZATOK = {"R42_LOS10": dict(step=42),
              "T42": dict(step=42, c_min=0.2, **TEMAVEZETO),
              "T42_LOS12": dict(step=42, c_min=0.2, LOS=12.0, **TEMAVEZETO)}


def a_illesztes():
    """Az eredeti (A) illesztés teljes pontossággal (a kalibracio.py menti)."""
    d = json.loads((K.OUT / "A_teljes_pontossag.json").read_text())
    return {k: (np.array(v) if isinstance(v, list) else v) for k, v in d.items()}


def mutatok(o, m, sm, hci_obs):
    return {"kórházi ápoltak": K.metrics(o["hosp"].values, m["hosp"].values),
            "új civil fertőzés": K.metrics(o["new_civ"].values, sm(m["new_civ"])),
            "új HCW-fertőzés (HCE)": K.metrics(o["new_hcw"].values, sm(m["HCE"])),
            "HCI": K.metrics(hci_obs(o), m["HCI"].values),
            "kum. halálozás": K.metrics(o["deaths"].values - o["deaths"].iloc[0], (m["D1"] - m["D1"].iloc[0]).values)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    np.seterr(all="ignore")
    m = K.load_sim()
    day = m.index.values.astype(float)
    inp = K.make_inputs(day, m["alpha"].values, m["delta"].values, m["VAC"].values)
    x0 = lambda p: K.initial_state(m["I0"].iloc[0], m["hosp"].iloc[0], m["R"].iloc[0] + m["R_h"].iloc[0],  # noqa: E731
                                   m["D1"].iloc[0])
    hci_obs = lambda o: np.maximum(o["hci_pct"].values - 0.5, 0)  # noqa: E731
    sm = lambda s: s.rolling(7, center=True, min_periods=1).mean().values  # noqa: E731
    celok = [("hosp", m["hosp"].values, 1.0, "hosp"),            # ugyanazok, mint az (A)-ban
             ("new_civ", sm(m["new_civ"]), 1.0, "new_civ"),
             ("HCE", sm(m["HCE"]), 1.5, "new_hcw"),
             ("HCI", m["HCI"].values, 1.0, hci_obs),
             ("deaths", (m["D1"] - m["D1"].iloc[0]).values, 0.5,
              lambda o: o["deaths"].values - o["deaths"].iloc[0])]

    pA = a_illesztes()
    eredmeny = {"A (eredeti)": (pA, K.KNOTS, 5)}
    for nev, v in VALTOZATOK.items():
        knots = np.arange(0, K.T + v["step"], v["step"], dtype=float)
        base = dict(pA)
        base.update(ROGZITETT)
        base.update({k: x for k, x in v.items() if k not in ("step", "c_min")})
        base["tau_H_c"] = base["tau_H_h"] = 1/base["LOS"]
        base["p_H_h"] = base["p_H_c"]
        base["c_knot_days"] = knots
        base.pop("c_knots", None)
        c_min = v.get("c_min", 0.05)
        c_init = np.clip(np.interp(knots, K.KNOTS, pA["c_knots"]), c_min*1.2, 2.9)
        p = K.fit(celok, base, SZABAD, x0, inp, c_init=c_init, c_min=c_min, label=nev)
        eredmeny[nev] = (p, knots, len(SZABAD))

    sorok, mut, sim = [], {}, {}
    for nev, (p, knots, n_par) in eredmeny.items():
        o = K.simulate(p, inp, x0(p))
        sim[nev] = (o, p, knots)
        tot = o["cum_hcw"].iloc[-1]
        sorok.append({
            "illesztes": nev, "szabad_parameter": n_par, "c_csomopont": len(knots),
            "beta": p["beta"], "tau_I": round(1/p["tau_I"], 2), "p_H": round(p["p_H_c"], 4),
            "p_D": round(p["p_D"], 3), "korhazi_ido_nap": round(1/p["tau_H_c"], 1), "omega": p["omega"],
            "beta_PH": round(p["beta_PH"], 5), "beta_HH": round(p["beta_HH"], 5), "c_test": round(p["c_test"], 3),
            "c_min": round(float(np.min(p["c_knots"])), 3),
            "rho_c": round(p["rho_c"], 3), "kappa_comm": round(p["kappa_comm"], 3),
            "kum_HCW": round(float(tot)), "RR": round(float((tot/K.N_h)/(o["cum_civ"].iloc[-1]/K.N_c)), 3),
            "kozossegbol_pct": round(100*o["cum_comm"].iloc[-1]/tot, 1),
            "betegtol_pct": round(100*o["cum_pat"].iloc[-1]/tot, 1),
            "kollegatol_pct": round(100*o["cum_staff"].iloc[-1]/tot, 1),
            "kieso_csucs_2h": K.window_peak(o["kieso_pct"], "2020-09-23", "2021-01-31")[0]})
        for cel, d in mutatok(o, m, sm, hci_obs).items():
            mut[(nev, cel)] = d
    tab = pd.DataFrame(sorok).set_index("illesztes")
    sim_tot = m["HCE"].sum()
    tab.loc["panSim alapeset", ["kum_HCW", "RR"]] = [round(float(sim_tot)),
                                                    round(float((sim_tot/K.N_h)/(m["new_civ"].sum()/K.N_c)), 3)]
    met = pd.DataFrame(mut).T.round(3)
    met.index.names = ["illesztes", "cel"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(tab.T.to_string())
        print(met.to_string())
    tab.to_csv(OUT / "parameterek_osszevetes.csv")
    met.to_csv(OUT / "illeszkedes.csv")
    (OUT / "parameterek.json").write_text(json.dumps(
        {nev: K.to_json({**p, "c_knot_days": knots}) for nev, (o, p, knots) in sim.items()},
        indent=1, ensure_ascii=False), encoding="utf-8")

    styles = {"A (eredeti)": K.ODE_A, "R42_LOS10": dict(color="#7b3294", lw=1.6, ls=":"),
              "T42": dict(color="#1a9e77", lw=2.2, ls="--"), "T42_LOS12": dict(color="#666666", lw=1.4, ls="-.")}

    def ser(fn):
        return [(n, fn(o), styles[n]) for n, (o, p, kn) in sim.items()]
    K.plot(sim["A (eredeti)"][0], [
        ("Kórházi ápoltak (H_c + H_h)", "fő", [("panSim", m["hosp"].values, K.SIM)] + ser(lambda o: o["hosp"].values)),
        ("Új fertőzések, nem HCW", "fő/nap", [("panSim (7 napos átlag)", sm(m["new_civ"]), K.SIM)]
         + ser(lambda o: o["new_civ"].values)),
        ("Új HCW-fertőzések (HCE)", "fő/nap", [("panSim (7 napos átlag)", sm(m["HCE"]), K.SIM)]
         + ser(lambda o: o["new_hcw"].values)),
        ("HCI: fertőzött vagy karanténban lévő HCW-k (csonkolva)", "%", [("panSim HCI", m["HCI"].values, K.SIM)]
         + ser(hci_obs)),
        ("Kumulált COVID-halálozás a 0. naptól", "fő", [("panSim", (m["D1"] - m["D1"].iloc[0]).values, K.SIM)]
         + ser(lambda o: (o["deaths"] - o["deaths"].iloc[0]).values)),
        ("A közösségi kontaktusok szorzója, c(t)", "", [(n, np.interp(o.index, kn, p["c_knots"]), styles[n])
                                                       for n, (o, p, kn) in sim.items()]),
    ], "Csökkentett illesztés a panSim alapesetére: eredeti (A) és rögzített paraméterekkel",
        OUT / "csokkentett_illesztes.png")
    print("Kimenet:", OUT)


if __name__ == "__main__":
    main()
