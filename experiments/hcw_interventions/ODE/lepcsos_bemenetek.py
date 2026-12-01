"""Bemenetek a lépcsős illesztéshez (Polcz et al. 2025, PLOS Comput Biol 21(5): e1013028, Problem 1).

A panSim alapeset (results/baseline, 20 futás x 364 nap, 2020-09-23-tól) napi átlagai a SIHDR_HCW
kompartmentjeire vetítve. Ezek a lépésenkénti referenciák: elsődleges az I, másodlagos az S, H, D,
a kumulált HCW-fertőzés és a HCI.

Oszlopok (fő, ha nincs más jelölve):
  nap                    0 = 2020-09-23
  alfa_arany, delta_arany  a variánsok aránya a fertőzöttek között (0-1), a v(t) variánsszorzóhoz
  oltas_napi             napi oltásszám (panSim VAC)
  panSim_S               effektív fogékonyak a vad típusra: N - IMM[vad típus]. A panSim a gyógyultakat rövid R
                         szakasz után visszateszi az S állapotba, csökkentett fogékonysággal; az IMM a
                         (1 - fogékonyság) összege minden ágensre. Ez felel meg az ODE S-ének (a 0. napon
                         egyenlő a panSim S állapotával, a 280. napon 82 500 a nyers 176 700 helyett). Az alfa
                         megjelenése (132. nap) után a vad típusra vonatkozik, ezért csak a 0-131. napra használd.
  panSim_S_allapot       a nyers S állapot (összevetéshez; az immunis visszatérőket is tartalmazza)
  panSim_I               fertőzöttek kórházon kívül: E + I1 + I2 + I3 + I4 (mint a korábbi kezdeti feltételben)
  panSim_H               kórházban ápolt COVID-betegek: I5_h + I6_h
  panSim_D               kumulált COVID-halálozás (D1, abszolút; a 0. napon 1,15)
  panSim_R               effektív védettek: IMM[vad típus] - I - H - D - D2 (gyógyultak és beoltottak)
  panSim_D2              egyéb okú halálozás (D2, kumulált); a létszám: S + I + H + D + R + D2 = 178 746
  panSim_uj_civil        napi új fertőzés, nem HCW (NI - HCE)
  panSim_HCE             napi új HCW-fertőzés
  panSim_HCE_kum         kumulált HCW-fertőzés a 0. naptól
  panSim_HCI             fertőzött vagy karanténban lévő HCW-k (%, futásonként egészre csonkolt, átlagolva)
  panSim_HCI_pontos      ugyanez csonkolás nélkül (%): 100 * (HCWH+HCWD+HCWQI+HCWQN+HCWU) / N_h
  panSim_HCW_QN          kontaktkarantén miatt kieső, nem fertőzött HCW-k (%, HCWQN): az ODE Q_h-ja

A két utolsó oszlop a results_hci_split/baseline futásaiból jön (ugyanaz a panSim-parancs, 20 futás,
de az 5fce584-es panSim-mel, amely a HCI-t abszolút darabszámban, öt kategóriára bontva is kiírja).
A két futáscsomag 3-5 %-on belül egyezik (pl. HCI-összeg 519 vs 512, H-csúcs 210 vs 192).

Futtatás: python lepcsos_bemenetek.py   (kimenet: SIHDR_HCW_lepcsos_bemenetek.csv ugyanitt)
"""
import pandas as pd

import kalibracio as K
from hcw import load

OUT = K.HERE / "SIHDR_HCW_lepcsos_bemenetek.csv"
HCI_SPLIT = ["HCWH", "HCWD", "HCWQI", "HCWQN", "HCWU"]


def main():
    df = load.load_scenario(K.REPO / "experiments/hcw_interventions/results/baseline")
    mut = df["MUT"].str.split(",", expand=True).astype(float)
    df["alfa_arany"], df["delta_arany"] = mut[0]/100, mut[1]/100
    df["oltas_napi"] = df["VAC"]
    imm_vad = df["IMM"].str.split(",", expand=True)[0].astype(float)
    df["panSim_S"] = K.N_ALL - imm_vad
    df["panSim_S_allapot"] = df["S"]
    df["panSim_I"] = df[["E", "I1", "I2", "I3", "I4"]].sum(axis=1)
    df["panSim_H"] = df["I5_h"] + df["I6_h"]
    df["panSim_D"] = df["D1"]
    df["panSim_R"] = imm_vad - df["panSim_I"] - df["panSim_H"] - df["D1"] - df["D2"]
    df["panSim_D2"] = df["D2"]
    df["panSim_uj_civil"] = df["NI"] - df["HCE"]
    df["panSim_HCE"] = df["HCE"]
    df["panSim_HCI"] = df["HCI"]
    cols = ["alfa_arany", "delta_arany", "oltas_napi", "panSim_S", "panSim_S_allapot", "panSim_I", "panSim_H",
            "panSim_D", "panSim_R", "panSim_D2",
            "panSim_uj_civil", "panSim_HCE", "panSim_HCI"]
    m = df.groupby("day")[cols].mean()
    m.insert(m.columns.get_loc("panSim_HCE") + 1, "panSim_HCE_kum", m["panSim_HCE"].cumsum() - m["panSim_HCE"].iloc[0])
    # Pontos HCI és a nem fertőzött karanténosok a results_hci_split/baseline futásaiból
    sp = load.load_scenario(K.REPO / "experiments/hcw_interventions/results_hci_split/baseline")
    assert (sp[HCI_SPLIT].sum(axis=1)*100 // K.N_h == sp["HCI"]).all(), "a HCI-bontás nem adja ki a HCI-t"
    sp["panSim_HCI_pontos"] = 100*sp[HCI_SPLIT].sum(axis=1)/K.N_h
    sp["panSim_HCW_QN"] = 100*sp["HCWQN"]/K.N_h
    m = m.join(sp.groupby("day")[["panSim_HCI_pontos", "panSim_HCW_QN"]].mean())
    m.index.name = "nap"
    out = OUT
    m.round(4).to_csv(out)
    osszeg = m[["panSim_S", "panSim_I", "panSim_H", "panSim_D", "panSim_R", "panSim_D2"]].sum(axis=1)
    print(f"{len(m)} nap -> {out}")
    print(f"S+I+H+D+R+D2: {osszeg.min():.1f} - {osszeg.max():.1f} (N = {K.N_ALL})")
    print(m.loc[[0, 50, 131, 280]].round(1).to_string())


if __name__ == "__main__":
    main()
