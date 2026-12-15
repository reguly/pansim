"""Closures-változat a poszter nyitott helyzetéhez + HCW-PPE: korlátozások nélkül, de a kórházi PPE-vel.

A `..._earlier8_noClosures.json` a validált closures-fájl a korlátozások (zárások, kijárási tilalom, iskolai
megszorítások, ReduceMovement) nélkül; a variánsok behozatala, a szünetek és a 259. napi tesztelési szabály
megmarad. A `..._earlier8_hospitalPPE.json` a validált fájl + egyetlen szabály (HospitalPPE 0,3: a kórházi és
rendelői fertőzőképesség 70%-kal kisebb). Itt ugyanezt a szabályt adjuk a noClosures fájlhoz.

A closure*.json fájlok gitignore-ozottak, ezért a clusteren ez a szkript hozza létre (run_refit.sbatch).
Futtatás a repó gyökeréből:  python experiments/refit_2waves/make_poster_closures.py
"""
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
D = REPO / "inputConfigFiles"
STEM = "closureJun6_real_later3_delta_omicronBA2_earlier8"


def main():
    base = json.loads((D / f"{STEM}.json").read_text())
    noc = json.loads((D / f"{STEM}_noClosures.json").read_text())
    ppe = json.loads((D / f"{STEM}_hospitalPPE.json").read_text())
    key = lambda r: json.dumps(r, sort_keys=True)  # noqa: E731
    extra = [r for r in ppe["rules"] if key(r) not in {key(x) for x in base["rules"]}]
    assert len(extra) == 1 and extra[0]["name"] == "HospitalPPE", "a PPE-fájl nem egyetlen HospitalPPE szabállyal tér el"
    out = D / f"{STEM}_noClosures_hospitalPPE.json"
    out.write_text(json.dumps({**noc, "rules": noc["rules"] + extra}, indent=1) + "\n")
    print(f"{out.relative_to(REPO)}: {len(noc['rules'])} + 1 szabály (HospitalPPE {extra[0]['parameter']})")


if __name__ == "__main__":
    main()
