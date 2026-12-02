"""Irodalomhoz igazított progressziós mátrixok a panSim-újraillesztéshez (README.md, "A" változat).

A validált inputConfigFiles/progressions_Jun17_tune mátrixaiból (generate_transition.m, Röst et al.) új mappát ír,
a régit nem módosítja. Mind a 35 mátrixfájlon (7 korcsoport x 5 alapbetegség) ugyanaz a művelet fut:

  1. tünetmentes ág (I1 -> I2): a' = mu * a. A kor és az alapbetegség szerinti arányok megmaradnak, a tünetes
     ág (I3, I4) a maradékot kapja, egymás közti arányuk változatlan.
  2. kórházi lépés (I3/I4 -> I5_h, I6_h): x (1 - a) / (1 - a') * hosp_scale. A fertőzésenkénti kórházi arány
     (tünetes x kórházba kerül) hosp_scale = 1 mellett nem változik; az intenzív osztályos arány és a halálozás sem.
     A hosp_scale a későbbi illesztés kórházi gombja (a --diseaseProgressionScaling a tünetes lépést is szorozza,
     ezért azt nem használjuk a súlyosság hangolására).

A mu alapértéke a valós populációra (agents1.json) mért arányból jön: s1_ref (d = 0,94) futásaiban az I2 / (I2+I3+I4)
személynap-arány 0,528 (a három állapot átlagos hossza egyaránt 4 nap, így ez a tünetmentes ág aránya). Ebből a
mátrixok fertőzésekre súlyozott tünetmentes valószínűsége E[a] = (0,528 - 0,06) / 0,94 = 0,498; a 37,5%-os cél
(Sah 2021: 35%, Ma 2021: 40%) d = 0,94 mellett: mu = (0,375 - 0,06) / (0,94 * 0,498) = 0,673.

Opcionális (függő döntések, alapból változatlan): kórházi ápolási idő (I5_h, I6_h, R_h átlag), I2 fertőzőképesség.
A kórházi fertőzőképesség-változatok (hospInf 0,3 / 0,5 / 1,0) is elkészülnek, mint a make_hosp_inf_configs.py-ban.

Futtatás a repó gyökeréből:  python experiments/refit_2waves/make_progressions.py [--mu 0.673] [--hosp-scale 1.0]
Használat:  --progression inputConfigFiles/progressions_lit2026/transition_config.json
"""
import argparse
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "inputConfigFiles/progressions_Jun17_tune"
HOSP_INF = {"03": 0.3, "05": 0.5, "10": 1.0}


def bad(state):
    return [p for p in state["progressions"] if p["isBadProgression"]]


def neutral(state):
    return [p for p in state["progressions"] if not p["isBadProgression"]]


def transform(m, mu, hosp_scale, los_hosp, los_rh):
    st = {s["stateName"]: s for s in m["states"]}
    (asym,) = neutral(st["I1"])
    assert asym["name"] == "I2"
    a = asym["chance"]
    a_new = mu * a
    sym, sym_new = 1.0 - a, 1.0 - a_new
    for p in bad(st["I1"]):                      # I3, I4: share of the symptomatic branch kept
        p["chance"] = p["chance"] / sym * sym_new
    asym["chance"] = a_new
    for name in ("I3", "I4"):
        (rec,) = neutral(st[name])
        for p in bad(st[name]):                  # I5_h, I6_h
            p["chance"] *= sym / sym_new * hosp_scale
        rec["chance"] = 1.0 - sum(p["chance"] for p in bad(st[name]))
        assert 0.0 <= rec["chance"] <= 1.0, (name, rec["chance"])
    if los_hosp is not None:
        for name in ("I5_h", "I6_h"):
            st[name]["avgLength"] = [los_hosp] * len(st[name]["avgLength"])
    if los_rh is not None:
        st["R_h"]["avgLength"] = [los_rh] * len(st["R_h"]["avgLength"])
    return m


def summary(m):
    st = {s["stateName"]: s for s in m["states"]}
    a = neutral(st["I1"])[0]["chance"]
    h = {p["name"]: p["chance"] for p in bad(st["I3"])}
    p_h = h["I5_h"] + h["I6_h"]
    p_d = {p["name"]: p["chance"] for p in st["I6_h"]["progressions"]}["D1"]
    L = {n: st[n]["avgLength"][0] for n in ("I5_h", "I6_h", "R_h")}
    stay = (h["I5_h"] * L["I5_h"] + h["I6_h"] * (L["I6_h"] + (1 - p_d) * L["R_h"])) / p_h if p_h else 0.0
    return {"asym": a, "h_sym": p_h, "ihr": (1 - a) * p_h, "ifr": (1 - a) * h["I6_h"] * p_d, "stay": stay,
            "hosp_death": h["I6_h"] * p_d / p_h if p_h else 0.0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mu", type=float, default=0.673, help="szorzó a tünetmentes ágra (I1 -> I2)")
    ap.add_argument("--hosp-scale", type=float, default=1.0, help="szorzó a kórházi lépésre (I3/I4 -> I5_h/I6_h)")
    ap.add_argument("--los-hosp", type=float, default=None, help="I5_h, I6_h átlagos hossza (nap), minden variánsra")
    ap.add_argument("--los-rh", type=float, default=None, help="R_h átlagos hossza (nap), minden variánsra")
    ap.add_argument("--inf-i2", type=float, default=None, help="I2 (tünetmentes) fertőzőképessége")
    ap.add_argument("--out", default="inputConfigFiles/progressions_lit2026")
    args = ap.parse_args()
    out = REPO / args.out
    out.mkdir(parents=True, exist_ok=True)

    cfg = json.loads((SRC / "transition_config.json").read_text())
    if args.inf_i2 is not None:
        next(s for s in cfg["states"] if s["stateName"] == "I2")["infectious"] = args.inf_i2
    (out / "transition_config.json").write_text(json.dumps(cfg, indent=2) + "\n")
    for tag, v in HOSP_INF.items():
        c = json.loads(json.dumps(cfg))
        for s in c["states"]:
            if s["stateName"] in ("I5_h", "I6_h"):
                s["infectious"] = v
        (out / f"transition_config_hospInf{tag}.json").write_text(json.dumps(c, indent=2) + "\n")

    rows = []
    for tm in cfg["transitionMatrices"]:
        f = tm["fileName"]
        old = json.loads((SRC / f).read_text())
        new = transform(json.loads(json.dumps(old)), args.mu, args.hosp_scale, args.los_hosp, args.los_rh)
        (out / f).write_text(json.dumps(new, indent=2) + "\n")
        if tm["preCond"] == "0":
            rows.append((tm["age"], summary(old), summary(new)))

    lines = [f"# {out.name}: generálta experiments/refit_2waves/make_progressions.py",
             f"forrás: {SRC.relative_to(REPO)}; mu = {args.mu}, hosp_scale = {args.hosp_scale}, "
             f"los_hosp = {args.los_hosp}, los_rh = {args.los_rh}, inf_I2 = {args.inf_i2}",
             "", "alapbetegség nélkül, d = 1 (a --diseaseProgressionScaling előtt):", "",
             "| kor | tünetmentes régi | új | kórházba, ha tünetes régi | új | kórházi arány / fertőzés régi | új "
             "| IFR régi | új | ápolási idő / felvétel régi | új | kórházi halálozás |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for (lo, hi), o, n in rows:
        lines.append(f"| {lo}-{'' if hi == -1 else hi} | {o['asym']:.3f} | {n['asym']:.3f} | {o['h_sym']:.4f} | "
                     f"{n['h_sym']:.4f} | {100 * o['ihr']:.3f}% | {100 * n['ihr']:.3f}% | {100 * o['ifr']:.4f}% | "
                     f"{100 * n['ifr']:.4f}% | {o['stay']:.1f} | {n['stay']:.1f} | {100 * n['hosp_death']:.1f}% |")
    (out / "PARAMS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
