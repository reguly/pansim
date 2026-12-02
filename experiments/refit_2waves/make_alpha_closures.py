"""Closures-változatok az alfa irodalom szerinti megjelenésével (README.md).

A validált closures fájlban az alfa (1. variáns) egyetlen impulzussal jön be: 2021-02-02-től (132. nap) 6 napig
naponta a fogékonyak 0,024%-a fertőződik meg vele (kb. 170 ágens, amikor kb. 730 fertőzött van), így az alfa 2 nap alatt
10% fölé ugrik. Az irodalom szerint az alfa 2021 január elején jelent meg Budapesten, és kb. 6 hét alatt vált
dominánssá a szennyvízben (Róka et al. 2022); a 3. hullámot februárban indította.

Itt az alfa 2021-01-03-tól (102. nap) 14 napig kis napi aránnyal jön be (folyamatos behurcolás). Becslés: az alfa
előnye ln(1,85 / 0,98) / kb. 5 nap generációs idő = kb. 0,13 / nap, így január eleji kb. 0,5%-os részarányból
február közepére lesz 50%; ehhez a 102. napi kb. 1200 fertőzött mellett kb. 5-20 behurcolt eset kell
(napi 2,5e-6 - 1e-5 a kb. 150 ezer fogékonyra). A pontos arányt a futás illeszti (refit_eval: alfa > 50% dátuma).
Minden más szabály (a többi variáns, korlátozások) változatlan.

Futtatás a repó gyökeréből:  python experiments/refit_2waves/make_alpha_closures.py
Használat:  --closures inputConfigFiles/closure_alphaJan_mid.json
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SRC = REPO / "inputConfigFiles/closureJun6_real_later3_delta_omicronBA2_earlier8.json"
START_DAY, WINDOW = 102, 14            # 2021-01-03, két hét
RATES = {"lo": 2.5e-6, "mid": 5e-6, "hi": 1e-5}


def main():
    base = json.loads(SRC.read_text())
    for tag, rate in RATES.items():
        cfg = json.loads(json.dumps(base))
        alfa = [r for r in cfg["rules"] if r["name"] == "ExposeToMutation" and r["threshold2"] == 1]
        assert len(alfa) == 1, "az alfa (threshold2 = 1) szabálya nem egyértelmű"
        alfa[0].update(threshold=START_DAY, openAfter=WINDOW, parameter=f"{rate:.7f}")  # szövegként, tizedes alakban
        out = REPO / f"inputConfigFiles/closure_alphaJan_{tag}.json"
        out.write_text(json.dumps(cfg, indent=1) + "\n")
        print(f"{out.relative_to(REPO)}: alfa {START_DAY}. naptól {WINDOW} napig, napi {rate:g}")


if __name__ == "__main__":
    main()
