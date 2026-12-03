# panSim-kísérletek

| mappa | mi van benne | állapot |
|---|---|---|
| `hcw_interventions/` | HCW-beavatkozások (forgatókönyvek, `results/`, `results_hci_split/`), statisztika, forest plot | kész, a cikk ábrái |
| `hcw_interventions/ODE/` | SIHDR-HCW ODE: kalibráció a panSim-re és a valós adatra (`kalibracio.py`, `KALIBRACIO.md`), lépcsős bemenetek, MATLAB-változat | folyamatban |
| `szte_covid_center/` | SZTE COVID-centrum: átirányítás, kórházi fertőzőképesség, kizárólagos JEK; összesítés: `compare_all.py` | kész (1–3. kör) |
| `refit_2waves/` | a panSim újraillesztése a két hullámra, irodalmi progresszióval (`README.md`) | folyamatban |
| `pansim_common/` | közös Python-kód minden elemzéshez (lásd lent) | |

## Közös kód: `pansim_common/`

| modul | tartalom |
|---|---|
| `config` | kezdőnap (2020-09-23), populáció (178 746, ebből 10 136 HCW), hullámhatárok, SZTE-plató, adatfájlok, JEK |
| `sim` | `all_runs.tsv` betöltése, forgatókönyv-mappák keresése (az archívumban is), kórházban lévők, HCW-kiesés, variánsarány |
| `real` | `korona_hun.xlsx` a populációra skálázva (kórház, halálozás, oltás, regisztrált esetek), SZTE-kiesés |
| `metrics` | illeszkedés (r, RMSE), hullámonkénti kórházi csúcs, csúcsnap és halálozás, kiesés az SZTE-hez, átlagos eltérés |
| `hcw_metrics` | HCW-beavatkozások: futásonkénti mutatók, Mann–Whitney + BH, HCW és a többi lakos |
| `plots` | közös színek, HCW-sávábrák |

Egy `experiments/<mappa>/` alatti szkriptből:

```python
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # az ODE/ alól: parents[2]
from pansim_common import config as C, metrics, real, sim
```

Új elemzésnél innen vegyük az állandókat és a mutatókat, ne másoljuk őket a szkriptbe.

## Helyi, gitignored mappák

- `data/hungarian_data/`: az SZTE-kiesés digitalizált görbéje. **Bizalmas (NDA)**, nem kerülhet gitbe, és az
  ebből számolt kimenetek (`*/outputs/`, `ODE/kalibracio_kimenet/`) sem.
- `*/results/`: a clusterről átmásolt futások (`scp -r "cl:~/PanSim/pansim/experiments/<mappa>/results/<név>" ...`).
- `_archiv/`: elavult futások és kimenetek, az eredeti útvonalukon (pl. `_archiv/refit_2waves/results/s1_*`).
  A `refit_eval.py --elotag` és a `compare_all.py` innen is olvas. Ha már nem kell, egyben törölhető.

A 2026-12-03-i takarításkor kikerült szkriptek (a `validation_1yr/` mappa, az SZTE-körök külön elemzői, a régi
forest plotok és ODE-változatok) a git-előzményben megvannak, pl.
`git show 74440b1:experiments/hcw_interventions/ODE/SIHDR_HCW_v3.py`.
