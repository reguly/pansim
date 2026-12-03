# SZTE COVID-központ teszt

**Kérdés:** visszaadja-e a panSim az SZTE kieső dolgozóinak görbéjét (2. hullám: 10%-os csúcs nov. 9-én,
3–4%-os szept.–okt. plató), ha a COVID-betegeket – a valósághoz hasonlóan – a kijelölt COVID-épületekben
látják el, és nem egyenletesen a város összes kórházában?

**Miért:** a panSim-ben jelenleg minden lakosnak egy véletlenszerűen kiosztott kórháza van (17 kórház, egyenként
kb. 10 500 lakos), így a súlyos COVID-betegek egyenletesen oszlanak el. A fertőzési kockázat egy helyszínen a
jelenlévők közti fertőzöttek arányától függ (`include/policies/infectionPolicies.h`), tehát a betegek
összevonása az ott dolgozók kitettségét erősen növeli.

## Az SZTE COVID-ellátása (a felhasználó jegyzetei alapján)

- **Kálvária sgt. 57. (Járványügyi Ellátó Központ, JEK):** légúti ambulancia, fekvőbeteg-ellátás és az
  intenzív terápia COVID részlege. Ez volt a fő COVID-épület.
- **Korányi fasor 8. (1–2. emelet):** a JEK fekvőbeteg-ellátásához kapcsolódott.
- **Temesvári krt. 35–37.:** a Gyermekgyógyászati Klinika COVID részlege.
- **ELI-ALPS csarnokok:** 118 ágyas tartalék kórház (2020 tavasz), a panSim helyszínei között nincs.
- A súlyos állapotú betegeket a régióból is Szegedre irányították, az enyhébbeket más intézmények látták el.
- A dolgozói adat (3798 fő) pontos köre nem ismert; feltevés: a teljes klinikai központot fedi.

## Helyszínek a panSim bemenetében

`hospital_census.py` → `hospitals.csv`. A 17 kórház (6811 dolgozó) koordinátái EOV-ban vannak, a szkript
WGS84-re váltja őket. Az azonosítás a koordinátákon alapul, **térképen ellenőrizendő**:

| épület | panSim helyszín(ek) | dolgozók | koordináta |
|---|---|---|---|
| JEK, Kálvária sgt. 57. (valószínű) | `28565_1491`, `178777_1503`, `221632_1504`, `221633_1505` (egy ponton) | 1802 | 46.25424, 20.12696 |
| Korányi fasor 8. (valószínű) | `64118_1496` | 420 | 46.24781, 20.15173 |
| Temesvári krt. 35–37., Újszeged (valószínű) | `148295_1686` (kis kórház) | 35 | 46.24327, 20.17001 |
| belvárosi klinikák | a többi 10 nagy és 1 kis kórház | 4554 | 46.243–46.252, 20.143–20.152 |

A rendelők (14-es típus, 95 db, 3325 dolgozó) nem részei a viszonyítási körnek.

## Új panSim-kapcsolók (alapértelmezésben kikapcsolva, a működés változatlan)

| kapcsoló | hatás | kód |
|---|---|---|
| `--covidHospitals id1,id2,...` | a súlyos COVID-betegek (WBState S) ezekben a kórházakban vannak a saját kórházuk helyett (több helyszín esetén egyenletesen elosztva); a nem COVID-os kórházi ápolás nem változik | `movementPolicies.h`, `RealMovement::movement()` és `initCovidHospitals()` |
| `--covidHospitalsMild 1` | az enyhe esetek (WBState M) kórházi látogatásai is ide mennek | ugyanott |
| `--hcwFocus id1,...` vagy `hospital` | a megadott munkahelyek HCW-ire külön oszlopok: `FHCW` (létszám), `FHCE` (napi új fertőzés), `FHCWH`, `FHCWD`, `FHCWQI`, `FHCWQN`, `FHCWU` (mint a HCI-bontás) | `simulationOrchestration.cpp`, `flagFocusWorkers()` és a statisztika vége |

Az SZTE-vel összevethető kiesés: `(FHCWH + FHCWD + FHCWQI + FHCWQN) / FHCW`.

## Futtatás

```bash
# a repó gyökeréből; előbb rövid próba
RESULTS_ROOT=experiments/szte_covid_center/results_smoke N_RUNS=2 WEEKS=2 \
SCENARIOS_FILE=experiments/szte_covid_center/scenarios.yaml ./experiments/hcw_interventions/run_scenarios.sh
# teljes köteg (6 forgatókönyv x 20 futás x 52 hét, kb. 4,5 óra, forgatókönyvenként 45 perc) Slurm-jobként
sbatch experiments/szte_covid_center/run_szte.sbatch
```

A `run_szte.sbatch` a korábbi `hci_split.sbatch` mintájára készült (`cpu` partíció, 16 szál, 12 óra,
`~/PanSim/pansim`). Ha a job időkorlát miatt leáll, újra beküldhető: a már kész forgatókönyveket
(van `all_runs.tsv`) átugorja. A napló a beküldés könyvtárában: `szte_covid_<jobid>.log`.

## Füstteszt (helyben, WSL/OMP, egy-egy 10 hetes futás)

Viszonyítási kör: a JEK négy helyszínének 1802 dolgozója.

| | JEK-dolgozók fertőzései (FHCE) | többi HCW | JEK-kiesés a 10. héten |
|---|---|---|---|
| átirányítás nélkül | 176 | 1123 | 2,7% |
| `--covidHospitals` = JEK | 287 | 876 | 3,4% |

Egyetlen futás, csak a működés ellenőrzése. A kapcsolók nélküli futás kimenete formailag változatlan.

## Eredmény (6 forgatókönyv x 20 futás, 2026-11-25)

`analyze_szte.py` (a kör saját elemző szkriptje 2026-12-03-án kikerült (a git-előzményben, `74440b1`); minden kör számait a `compare_all.py` egyesíti, a régi kimenetek és az 1–2. kör futásai az `experiments/_archiv/szte_covid_center/` alatt vannak (helyben).) Kiesés = pozitív +
kontaktkarantén, a 2. hullám csúcsa:

| forgatókönyv | kör | csúcs | fertőzés / 100 fő, 2. hullám |
|---|---|---|---|
| SZTE (valós) | 3798 fő | 10,0% (nov. 9.) | – |
| `baseline_szte` | központ | 3,2% | 25,9 |
| `covidCenter` / `Mild` / `Koranyi` | központ | 2,8–2,9% | 21,0–22,7 |
| `baseline_focusJEK` | JEK | 3,3% | 25,8 |
| `covidCenter_focusJEK` | JEK | 3,7% | 33,9 |

Az összevonás a JEK dolgozóinak fertőzését 31%-kal növeli, a központ egészéét és a városi járványt viszont
csökkenti (a többi kórházból eltűnnek a COVID-betegek). Az SZTE-szint harmadát sem éri el: a központ 10%-os
csúcsához a JEK-ben kb. 30%-os egyidejű kiesés kellene. Maradó magyarázatok: régióból érkező betegek, tágabb
kiesés-definíció, vagy általánosan alulbecsült kórházi HCW-fertőzés.

### Összevetés a korábbi baseline-nal (összes HCW, 10 136 fő)

`compare_baseline.py` (kikerült, lásd fent). A korábbi baseline a
`hcw_interventions/results_hci_split/baseline` (20 futás). Éves HCW-fertőzés a korábbi baseline arányában
(bootstrap 95% CI) és a kiesés 2. hullámbeli csúcsa:

| forgatókönyv | HCW-fertőzés / év | arány | kiesés csúcsa |
|---|---|---|---|
| korábbi baseline | 4273 | 1,000 (0,981–1,021) | 3,35% (nov. 26.) |
| `baseline_szte` | 4275 | 1,001 (0,977–1,024) | 3,31% |
| `covidCenter` | 3971 | 0,929 (0,909–0,950) | 2,94% |
| `covidCenterMild` | 3871 | 0,906 (0,889–0,924) | 2,98% |
| `covidCenterKoranyi` | 4083 | 0,956 (0,936–0,974) | 2,89% |

Az új baseline a korábbit visszaadja (a `--hcwFocus` csak kiír, nem változtat). Az átirányítás az összes HCW
fertőzését 4–9%-kal csökkenti, a 2. hullámban erősebben; a 3. hullámban kissé több a fertőzés (kevesebb
védett az előző hullámból).

## 2. kör: a kórházi COVID-betegek fertőzőképessége (hospInf)

**Kérdés:** közelebb kerül-e a modell az SZTE-görbéhez, ha a kórházban fekvő COVID-betegek jobban fertőznek?
A validált beállításban (`inputConfigFiles/progressions_Jun17_tune/transition_config.json`) az I5_h és I6_h
állapot fertőzőképessége 0,1, vagyis a tünetes otthoni beteg (I3, I4: 1,0) tizede. A `make_hosp_inf_configs.py`
ennek másolatait készíti 0,3 / 0,5 / 0,7 / 1,0 értékkel ugyanabba a könyvtárba
(`transition_config_hospInf03.json` stb.); a forgatókönyv `--progression` kapcsolója felülírja a validált
beállításét (az utolsó érték érvényes, mint a `--closures`-nél). C++-módosítás nincs.

| forgatókönyv (`scenarios_hospinf.yaml`) | fertőzőképesség | átirányítás | mért kör |
|---|---|---|---|
| `covidCenter_hospInf03`, `_05`, `_07`, `_10` | 0,3 / 0,5 / 0,7 / 1,0 | súlyos betegek a JEK-be | központ (6811 fő) |
| `baseline_hospInf10` | 1,0 | nincs | központ |
| `covidCenter_focusJEK_hospInf10` | 1,0 | súlyos betegek a JEK-be | JEK (1802 fő) |

Az összevetés alapja a már lefutott `baseline_szte`, `covidCenter` és `covidCenter_focusJEK` (0,1).

```bash
# a repó gyökeréből; füstteszt, a naplóban a cmd sorban a hospInf-konfigurációnak kell látszania
RESULTS_ROOT=experiments/szte_covid_center/results_smoke N_RUNS=2 WEEKS=2 \
SCENARIOS_FILE=experiments/szte_covid_center/scenarios_hospinf.yaml ./experiments/hcw_interventions/run_scenarios.sh
# teljes köteg (6 forgatókönyv, kb. 4,5 óra)
SCENARIOS=experiments/szte_covid_center/scenarios_hospinf.yaml sbatch experiments/szte_covid_center/run_szte.sbatch
```

Elemzés: `analyze_hospinf.py` (kikerült, lásd fent; kiesés az
SZTE-görbéhez képest, a 2. hullám csúcsa a fertőzőképesség függvényében, a városi COVID-halálozás
hullámonként a skálázott valós adathoz képest). A fertőzőképesség emelése a nem COVID-os kórházi betegeket is
fertőzi, így a városi járványt és a halálozást is növelheti: ha a halálozás illeszkedése romlik, azt az
eredménynél külön jelezni kell.

## 3. kör: kizárólagos COVID-centrum (exclusive)

**Kérdés:** a 2. kör szerint 1,0-s fertőzőképességnél a modell visszaadja az SZTE-kiesést, de a városi
kórházi görbe és a halálozás túllő a koronahun-adaton (`compare_all.py`). A kórház egyetlen keveredési
tér, ezért a COVID-betegek a nem COVID-os fekvőbetegeket is fertőzik, akik elbocsátás után hazaviszik a
fertőzést. A valóságban a COVID-centrum a nem COVID-os ellátást nagyrészt átadta. Ha a JEK-ben csak COVID-betegek
és dolgozók vannak, megmarad-e az SZTE-illeszkedés úgy, hogy a városi görbe nem lő túl?

**Új kapcsoló:** `--covidHospitalsExclusive 1` (csak `--covidHospitals`-szal, `include/policies/movementPolicies.h`):
- a COVID-kórházban tartózkodó nem COVID-os fekvőbeteg (`hospitalizedTimestamp ≤ t < hospitalizedUntilTimestamp`)
  a többi kórház egyikébe kerül; a célkórházak kapacitás / 150 súllyal (750 ágy: 5, 150 ágy: 1), az ágens
  sorszáma szerint, a fekvés teljes idejére ugyanoda;
- kivétel: aki fertőzött és már diagnosztizált (felvételkor teszt), az a COVID-kórházban marad;
- a dolgozókat, a súlyos (S) COVID-betegeket és az enyhe (M) COVID-betegek kórházi látogatásait nem érinti.
Alapérték 0, a korábbi futások változatlanok.

| forgatókönyv (`scenarios_exclusive.yaml`) | fertőzőképesség | mért kör |
|---|---|---|
| `covidExcl_hospInf10` | 1,0 | központ (6811 fő) |
| `covidExcl_focusJEK_hospInf10` | 1,0 | JEK (1802 fő) |
| `covidExcl` | 0,1 | központ |
| `covidExcl_hospInf03` | 0,3 | központ |

Összevetés: `covidCenter_hospInf10`, `covidCenter_focusJEK_hospInf10`, `covidCenter`, `covidCenter_hospInf03`.

```bash
# a repó gyökeréből, újrafordítás után; füstteszt: a naplóban "covidHospitalsExclusive: ... 13 other hospital(s)"
RESULTS_ROOT=experiments/szte_covid_center/results_smoke N_RUNS=2 WEEKS=2 \
SCENARIOS_FILE=experiments/szte_covid_center/scenarios_exclusive.yaml ./experiments/hcw_interventions/run_scenarios.sh
# teljes köteg (4 forgatókönyv, kb. 3 óra)
SCENARIOS=experiments/szte_covid_center/scenarios_exclusive.yaml sbatch experiments/szte_covid_center/run_szte.sbatch
```

## Korlátok

- Egy kórház egyetlen keveredési tér: a JEK minden dolgozója egyformán ki van téve a COVID-betegeknek.
- A régióból érkező betegek hiányoznak (a panSim-ben csak szegedi lakosok vannak). Következő lépés lehet egy
  vonzáskörzet-szorzó a COVID-kórház betegeinek fertőzési súlyára.
- A gyermekek nem kerülnek külön a Temesvári körúti részlegre.
- A helyszínek azonosítása a koordinátákon alapul.
