# panSim újraillesztése: két hullám és az átfertőződés

**Cél:** egy panSim-beállítás, amely a koronahun kórházi görbéjét és halálozását hullámonként visszaadja,
az átfertőződése reális, és ellenőrzésként az SZTE-kiesést is hozza. Ez lesz az új baseline, és erre kalibráljuk
újra az ODE-t.

## Miért kell?

- **A kizárólagos JEK nem elég.** A kizárólagos JEK és az 1,0-s kórházi fertőzőképesség
  (`szte_covid_center/results/covidExcl_focusJEK_hospInf10`) visszaadja az SZTE-kiesést (9,1%) és az éves halálozást
  (0,99). A hullámok megoszlását viszont rosszul adja:

  | | kórházi csúcs 2. / 3. h. | halálozás 2. / 3. h. |
  |---|---|---|
  | kizárólagos JEK, 1,0 | 1,18 / 0,79 | 1,22 / 0,83 |
  | validált baseline | 0,93 / 0,83 | 1,10 / 0,90 |

- **Alacsony az átfertőződés (Peti).** A panSim 2021-06-30-ig a populáció 31%-át fertőzi meg. Ez kb. 3,7 fertőzés egy
  regisztrált esetre (`refit_eval.py`). Ha a valós alulregisztráltság nagyobb volt, három dolog következik:
  - **Túl magas súlyosság:** ugyanannyi kórházi beteg túl kevés fertőzésből jön ki.
  - **Hullámmegoszlás:** a 3. hullám csak magasabb alfa-fertőzőképességgel jön ki, a nagyobb 2. hullám utáni
    kimerülés miatt.
  - **SZTE-kiesés:** a HCW-kiesés közösségi része nő. A kórházi fertőzőképesség 10-szeres értéke valószínűleg részben
    ezt kompenzálja.

## Gombok (variánsonként; a sorrend: vad, alfa, delta, ...)

| kapcsoló | most (`PARAM_SET=validated`) | hat |
|---|---|---|
| `--infectiousnessMultiplier` | `0.98,1.85,2.05,2.58,4.32,6.8,6.8` | fertőzés, átfertőződés, időzítés |
| `--diseaseProgressionScaling` | `0.94,1.03,1.40,0.72,0.57,0.463,0.45` | súlyos lefolyás, kórházba kerülés |
| `--diseaseProgressionDeathScaling` | nincs megadva: alapértelmezés `1.0,1.03,1.3,0.6,0.6` | halálozás a kórházban |

A `-k 0.00041` rögzített. Ha a `--diseaseProgressionDeathScaling`-et megadjuk, mind a 7 értéket meg kell adni.
Az alapértelmezésben csak 5 érték van, így a 6–7. variáns halálozási szorzója inicializálatlan marad
(`simulationOrchestration.cpp`). Ez a mostani, 2021-09-ig tartó futásokat nem érinti.

## Lépések

| kör | mit illesztünk | célok | fájl |
|---|---|---|---|
| 1 | vad típus: fertőzőképesség × lefolyás (3 × 3 rács + a mostani érték) | 2. hullám kórházi csúcsa és alakja, átfertőződés | `scenarios_step1.yaml` |
| 2 | vad típus: halálozási szorzó | 2. hullám halálozása | (az 1. kör után) |
| 3 | alfa: fertőzőképesség × lefolyás, majd halálozás | 3. hullám kórházi csúcsa, halálozása | (a 2. kör után) |
| 4 | kórházi fertőzőképesség 0,1 / 0,3 / 0,5 / 1,0 az új beállítással | SZTE-kiesés (validáció), JEK-re és központra | (a végén) |

Minden forgatókönyv kizárólagos JEK-kel (`--covidHospitals <JEK> --covidHospitalsExclusive 1`) fut, a JEK dolgozóit mérve.
Szűrésre 5 futás × 41 hét (2021-06-30-ig), a végső jelöltre 20 futás × 52 hét.

## Futtatás

A clusteren, a repó gyökeréből:

```
sbatch experiments/refit_2waves/run_refit.sbatch                 # 1. kör, 10 forgatókönyv, kb. 1,5 óra
N_RUNS=20 WEEKS=52 SCENARIOS=... sbatch experiments/refit_2waves/run_refit.sbatch
```

Az eredményeket (`experiments/refit_2waves/results/`) kézzel kell átmásolni, utána helyben:

```
python experiments/refit_2waves/refit_eval.py [--cel-arany 0.15]
```

A kimenet `outputs/refit_eval.csv`, `.md` és `.png`, gitignored, mert az SZTE-görbe bizalmas. A két referencia
(validált baseline és `covidExcl_focusJEK_hospInf10`, 20-20 futás) mindig bekerül.

## Nyitott kérdések

1. **Átfertőződési célszám** (`--cel-arany`): a regisztrált esetek és a fertőzések aránya 2021-06-30-ig, vagy
   szeroprevalencia egy adott napon. Peti / irodalom. Enélkül a súlyosság és az átfertőződés nem választható szét.
2. Témavezetői jóváhagyás az újraillesztésre és arra, hogy a kizárólagos JEK a baseline része legyen.
3. Illesztési végpont: 2021-06-30 (most) vagy a teljes év.
