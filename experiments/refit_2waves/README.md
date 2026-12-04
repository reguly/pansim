# panSim újraillesztése: két hullám és az átfertőződés

**Cél:** egy panSim-beállítás, amely a koronahun kórházi görbéjét és halálozását hullámonként visszaadja,
az átfertőződése reális, és ellenőrzésként az SZTE-kiesést is hozza. Ez lesz az új baseline, és erre kalibráljuk
újra az ODE-t.

**Módosított célok (2026-12-04, a 3. körtől):** az SZTE-kiesés csak a 2020 őszi hullámban megbízható (később a
dolgozók gyakran betegen is dolgoztak, hogy az ellátás ne álljon le), ezért a HCW-cél csak 2021-01-31-ig számít
(csúcs, plató, RMSE). A populációs görbék a koronahunhoz a teljes megfigyelt évben (2021-09-20-ig) illeszkedjenek.
A kizárólagos COVID-centrum (JEK) marad. A `refit_eval.py` ehhez a teljes éves mutatókat (`H_r_ev`, `H_rmse_ev`,
`hal_ev_arany`) és két összesített eltérést (`pop_elteres`, `kieses_elteres`) is számol.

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

## Irodalomhoz igazított progresszió (`make_progressions.py`, "A" változat)

A validált mátrixokban (`progressions_Jun17_tune`, Röst et al. alapján) a fertőzöttek 53%-a marad tünetmentes
(s1_ref, I2 / (I2+I3+I4) személynap); d = 0,70-nél 63%. Az irodalom 19–40%-ot ad (Sah 35%, Ma 40%, Buitrago-Garcia 19%).
A `--diseaseProgressionScaling` a tünetessé válást és a kórházba kerülést is szorozza, ezért a súlyosság csökkentése
d-vel a tünetmentes arányt tovább növelné.

`make_progressions.py` új mappát ír (`inputConfigFiles/progressions_lit2026/`): a tünetmentes ág × 0,673 (cél: 37,5%
d = 0,94 mellett), a tünetesek kórházba kerülése ugyanennyivel kisebb, így a fertőzésenkénti kórházi arány, az intenzív
osztályos arány és az IFR korcsoportonként változatlan (`PARAMS.md`). A kórházi súlyosság gombja ezután a
`--hosp-scale` (mátrixban), nem d.

További irodalmi értékek (`--los-hosp 7 --los-rh 8 --inf-i2 0.32`):
- **Kórházi ápolási idő:** I5_h, I6_h 7 nap, R_h 8 nap, így kb. 8 nap felvételenként (Iuliano 2022: átlag 8,0 nap,
  2020–21 tele; most 11–14 nap az R_h-val). A delta ugyanennyi (Iuliano: 7,6 vs 8,0 nap).
- **I2 fertőzőképessége:** 0,32 (Buitrago-Garcia 2022, másodlagos fertőzési arány aránya; most 0,75).
- **Alfa** (`make_alpha_closures.py`): 2021-01-03-tól 14 napig kis napi behurcolás a 2021-02-02-i impulzus helyett
  (Róka et al. 2022: január elején jelent meg, kb. 6 hét alatt domináns).

A rövidebb ápolási idő kb. 30%-kal kevesebb bent fekvőt ad; a `progressions_lit2026_h145` (1,45-szörös kórházba
kerülés, halálozási szorzó 0,69) ezt pótolja, a kórházi halálozás ekkor kb. 13% (Iuliano: 12,9%).
A `refit_eval.py` a bent fekvőket az R_h-val együtt is számolja (`H_Rh_*`), mert az irodalmi ápolási idő a teljes
bent töltött idő.

**A 0. kör eredménye:** a tünetmentes arány 0,36, az IFR 1,06% (`r0_lit`, Levin: kb. 1,1%), de a 2. hullám 14%-ról 3%-ra
esett. Ok: a tünetes ágensek (I3, I4) napirendje szinte csak otthon töltött idő, így a közösségben főleg az I1 és az I2
terjeszt, az I2 pedig kisebb arányú és kevésbé fertőző lett (közösségi fertőző személynap 4,6 helyett 3,5, kb. −25%).
Az alfa időzítése ezért ebből a körből nem ítélhető meg. A `_h145` halálozási szorzója hibásan csak a vad típusra volt
0,69 (az alfán 1,03 maradt, így az IFR 1,45%); a 0b körtől minden variáns x 0,69.

**A 0b kör eredménye** (kórházi fertőzőképesség 0,1): f = 1,25 (vad típus 1,225) mellett a 2. hullám kórházi csúcsa
0,99–1,03, halálozása 1,03–1,06; a 3. hullám túl erős (kórházi csúcs 1,23–1,37). Az alfa febr. 7–9-én éri el az 50%-ot,
a januári behurcolás és az impulzus között a különbség a futások szórásán belül van. IFR 0,97–1,02%, tünetmentes 0,36.
A 2. hullám csúcsa kb. 15 nappal korábbi a valósnál (baseline: 6 nap); ez nyitott.
A kórházi fertőzőképesség 1,0 (a HCW-kiesés miatt) a régi progresszióval a 2. hullám csúcsát kb. 1,35-szörösére emelte,
ezért az 1b körtől 1,0-n rögzítjük, és erre illesztjük a vad típust és az alfát. A HCW-kiesés így illesztési cél, nem
független validáció (a 4. lépés helyett).

**Az 1b kör eredménye** (10 futás): vad típus 1,13 mellett a 2. hullám kórházi csúcsa 0,93–0,97, halálozása 0,96, a
HCW-kiesés csúcsa 10,2–10,6% nov. 11-én (SZTE: 10,0%, nov. 9.). A plató 4,3–4,4% (SZTE: 3,2%), kb. 35%-kal több.
A 3. hullám nagyon érzékeny az alfára: 2,10 -> 0,77, 2,30 -> 1,50 (kórházi csúcs), és a vad típussal is csökken
(nagyobb 2. hullám, kevesebb fogékony). Becsült cél: vad típus 1,14–1,15, alfa 2,15–2,17 (1c kör). A 2. hullám kórházi
csúcsa 12–18 nappal korábbi a koronahunnál, miközben a HCW-kiesés csúcsa napra egyezik az SZTE-vel (nyitott: lehet,
hogy Szeged korábban tetőzött az országnál).

**Az 1c kör eredménye** (10 futás): a vad típus 1,14 (2. hullám kórházi csúcsa 0,94–1,00, halálozása 0,95–1,00,
HCW-kiesés csúcsa 10,3–11,0% nov. 12–13-án, plató 4,2–4,6%). Az 1,16 túl nagy 2. hullámot ad (1,05–1,12), és a
kimerülés miatt a 3. hullám 0,60–0,80-ra esik. Vad típus 1,14 mellett az alfa 2,14 / 2,17 / 2,20 a 3. hullámban
0,95 / 1,08 / 1,00 (halálozás 0,87 / 0,96 / 0,95): a különbség a szóráson belül van. A 3. hullám futásonkénti
kórházi csúcsának szórása 0,21–0,41 (a referenciáké 0,11–0,13), és erősen függ attól, mikor éri el az alfa az 50%-ot
(r = −0,65 … −0,91; jan. 30. – márc. 3.). Ok: a januári behurcolás (`closure_alphaJan_hi`, napi kb. 1,5 eset, összesen
kb. 20) kevés esetből indul, így a megtelepedés ideje véletlenszerű. Az alfa átlagosan febr. 5-én éri el az 50%-ot,
kb. 10 nappal a valós előtt. Az átfertőződés 2021-06-30-ig 28–30%, a regisztrált / fertőzés arány 0,27–0,29
(a régi baseline-é 0,27).

**A 2. hullám alakja** (`plot_candidate.py`): a csúcs magassága stimmel, de a modell túl gyorsan fut fel és ürül, a
decemberi platót nem adja vissza (a kórházban lévők jan. 31-én a csúcs 24%-a, a valóságban 44%, a régi
baseline-ban 45%). A korlátozások minden futásban azonosak, így ezt az újraillesztés változtatásai okozzák:

| futás | új fertőzések napi változása decemberben | kórházi csúcs | jan. 31. / csúcs |
|---|---|---|---|
| régi baseline | −1,0%/nap | dec. 2. | 0,45 |
| régi progresszió, kizárólagos JEK (`s1_ref`) | −1,2%/nap | nov. 23. | 0,37 |
| ugyanez, kórházi fertőzőképesség 1,0 | −1,8%/nap | nov. 29. | 0,29 |
| új progresszió (`r0b_f125`) | −2,1%/nap | nov. 23. | 0,18 |
| új progresszió, kórházi fertőzőképesség 1,0 (`r1c_w114_a220`) | −2,3%/nap | nov. 20. | 0,24 |
| valós | | dec. 8. | 0,44 |

Két fő ok valószínű:
- **Rövidebb generációs idő:** a tünetesek otthon maradnak, és az I2 ritkább és kevésbé fertőző, így a terjedés
  a fertőzés első napjaira (I1) tolódik (durva becslés: kb. 5,2 helyett kb. 4,3 nap; irodalom: kb. 5 nap). Azonos
  októberi növekedéshez kisebb reprodukciós szám kell, és a novemberi lezárás jobban 1 alá viszi.
- **Rövidebb kórházi tartózkodás:** I5_h, I6_h 7 nap a régi 10 helyett, így a kórházban lévők száma szorosabban
  követi a fertőzéseket.

Kisebb hatású a kizárólagos JEK (a többi kórház fertőzési láncai, amelyekre a lezárás nem hat, eltűnnek) és a
kórházi fertőzőképesség 1,0. A 2a kör csak a kórházi tartózkodást változtatja.

**A 2a kör eredménye** (10 futás): a kórházi tartózkodás nem okozza az alakhibát. 10 nappal a 2. hullám kórházi
csúcsa 3 nappal későbbi (nov. 23.), a szintek változatlanok (0,98 / 1,04, halálozás 1,02 / 0,93, RMSE 22,1 -> 19,9),
de a jan. 31. / csúcs arány ugyanúgy 0,24, mert az új fertőzések decemberben ugyanolyan gyorsan fogynak
(−2,2%/nap). A maradék ok tehát a terjedés időbelisége (generációs idő, a tünetesek viselkedése).

**Állapothossz-korlát** (`src/tools/progressionMatrices/basicLengthAbstract.cpp`): a panSim az állapot hosszát
csonkolt geometriai eloszlásból sorsolja: k ~ Geom(p), újrasorsolás, amíg k > `maxlength`, a hossz k + 1 nap. A p-t
betöltéskor secant-módszer keresi úgy, hogy az átlag az `avgLength` legyen. `maxlength` = 20 mellett az átlag
legfeljebb kb. 11 nap lehet. Nagyobb `avgLength`-nél a secant elszáll (p kb. 1e19, NaN), a `p > 1` ellenőrzés
figyelmeztetés nélkül p = 1 / avgLength-re állítja vissza, és a csonkolás miatt a tényleges átlag jóval kisebb:

| `avgLength` (max 20) | tényleges átlag | medián | megjegyzés |
|---|---|---|---|
| 7 | 7,2 nap | 6 | rendben |
| 10 | 10,4 nap | 10 | majdnem egyenletes 1–21 nap között |
| 12 | 8,0 nap | 7 | `r2a_los12`: kórházi betegnap x 0,65, ezért esett a szint 0,60-ra |
| 14 | 8,4 nap | 7 | a validált progresszió R_h-ja (`progressions_Jun17_tune`, `progressions`) |

A secant a betöltéskor k <= max - 1-gyel számol, a sorsolás k <= max-ot enged, ezért a tényleges átlag kicsit nagyobb a
megadottnál (7 -> 7,2). Kb. 10 napnál hosszabb állapothoz a `maxlength`-et is növelni kell.
A validált progresszióban ugyanez érinti az R-t is (`avgLength` 21, `maxlength` 42: tényleges átlag kb. 15 nap).

**A 3. kör kiindulása** (a módosított célokkal újraértékelve, 20 futás, 52 hét):

| beállítás | kórház r / RMSE (év) | halálozás (év) | 2. h. kórház / halálozás | 3. h. kórház / halálozás | kiesés csúcsa | plató | kiesés RMSE (ősz) |
|---|---|---|---|---|---|---|---|
| `covidExcl_focusJEK_hospInf10` | 0,97 / 18,2 | 1,00 | 1,18 / 1,22 | 0,79 / 0,83 | 9,1% (+10 nap) | 3,3% | 1,53 |
| `baseline_focusJEK` | 0,99 / 11,2 | 1,00 | 0,99 / 1,11 | 0,86 / 0,91 | 3,3% (+20 nap) | 0,9% | 4,28 |
| `r2a_los10` (2021-06-30-ig) | 0,96 / 19,7 | 0,97 | 0,98 / 1,02 | 1,04 / 0,93 | 10,4% (+3 nap) | 4,3% | 2,07 |
| SZTE | | | | | 10,0% (nov. 9.) | 3,2% | |

Az őszi kiesést a `covidExcl_focusJEK_hospInf10` hozza a legjobban, és a teljes éves halálozása is pontos; csak a
hullámok megoszlása rossz. Az irodalmi progressziót (0–2a. kör) félretesszük: a 2. hullám alakját rontja, és a platót
kb. 35%-kal túllövi. Amit ezzel feladunk: az irodalmi tünetmentes arány (0,53 a 0,35–0,40 helyett) és IFR; az
átfertőződés (kb. 31%) kérdése nyitva marad. A 3. kör a vad típus és az alfa fertőzőképességével a hullámok
megoszlását hangolja (kevesebb 2. hullámos fertőzés -> több fogékony a 3. hullámra), és a 0,7-es kórházi
fertőzőképességet is kipróbálja.

**A 3. kör eredménye** (10 futás, 52 hét; kiesés az SZTE-hez viszonyítva):

| forgatókönyv | kórházi csúcs 2. / 3. h. | halálozás 2. / 3. h. | halálozás (év) | kórház RMSE (év) | kiesés csúcs / plató | eltérés pop. / kiesés |
|---|---|---|---|---|---|---|
| `r3_w093_a185` | 0,90 / 1,03 | 0,95 / 0,96 | 0,97 | 15,3 | 0,80 / 0,96 | 0,05 / 0,15 |
| `r3_w093_a195` | 0,94 / 1,30 | 1,03 / 1,21 | 1,14 | 28,5 | 0,79 / 0,91 | 0,14 / 0,18 |
| `r3_w095_a185` | 1,07 / 0,88 | 1,11 / 0,88 | 0,98 | 14,3 | 0,88 / 0,91 | 0,09 / 0,12 |
| `r3_w095_a195` | 0,98 / 1,20 | 1,02 / 1,15 | 1,10 | 22,7 | 0,82 / 0,96 | 0,10 / 0,13 |
| `r3_w097_a185` | 1,08 / 0,91 | 1,15 / 0,90 | 1,00 | 11,7 | 0,89 / 0,95 | 0,09 / 0,09 |
| `r3_w097_a195` | 1,15 / 1,09 | 1,17 / 1,08 | 1,12 | 15,5 | 0,88 / 0,97 | 0,12 / 0,08 |
| `r3_h07_w098_a185` | 1,11 / 0,88 | 1,20 / 0,86 | 1,00 | 14,9 | 0,82 / 0,83 | 0,12 / 0,22 |
| `r3_h07_w098_a195` | 1,09 / 1,06 | 1,17 / 1,01 | 1,08 | 12,4 | 0,78 / 0,76 | 0,08 / 0,30 |
| `baseline_focusJEK` (20 futás) | 0,99 / 0,86 | 1,11 / 0,91 | 1,00 | 11,2 | 0,33 / 0,28 | 0,08 / 2,31 |
| `covidExcl_focusJEK_hospInf10` (20 futás) | 1,18 / 0,79 | 1,22 / 0,83 | 1,00 | 18,2 | 0,91 / 1,02 | 0,17 / 0,06 |

- Először van olyan beállítás, ami a populációt (eltérés 0,05–0,09) és az őszi kiesést (0,09–0,15) egyszerre hozza.
- A vad típus a 2. hullámot állítja: a kórházi csúcs a két alfára átlagolva 0,93-nál kb. 0,92, 0,95-nél 1,03,
  0,97-nél 1,12 (az alfa a 2. hullámra nem hat, az a185 és az a195 közti különbség ott zaj). A 2. hullám halálozása
  5–7%-kal a kórházi csúcs fölött van, mint a validált baseline-ban.
- Az alfa 1,95 túl sok (3. hullám 1,1–1,3, éves halálozás 1,10–1,14), az 1,85 0,95-ös vad típusnál kicsit kevés.
- A 0,7-es kórházi fertőzőképesség kiesik: a kiesés csúcsa és platója is csökken (0,76–0,83), a 2. hullám így is nagy.
- Zaj: a hullámcsúcs futásonként 0,08–0,19 szórású, a 10 futás átlaga tehát kb. ±0,04. A legjobb jelöltek közti
  különbség ekkora, ezért a 3b kör 20 futással dönt.
- Ami marad: a 2. hullám lecsengése december–januárban gyorsabb a valósnál (jan. végén kb. a valós fele), és a
  kiesés a modellben 0-ról indul, a valóságban októberben már a plató szintjén van (a plató átlaga stimmel, az alakja
  nem). Mindkettő a validált beállítás régi tulajdonsága.

**3b kör:** vad típus 0,94 / 0,95 x alfa 1,87 / 1,90, 20 futás x 52 hét (`scenarios_round3b.yaml`). Ebből választjuk a
végső jelöltet (új `PARAM_SET`). A 2. hullám halálozásának túllövése egy vad típusra adott halálozási szorzóval
(kb. 0,94) korrigálható lenne; mivel a zajjal azonos nagyságú, most kimarad.

## Lépések

| kör | mit illesztünk | célok | fájl |
|---|---|---|---|
| 0 | irodalmi szerkezet (progresszió, ápolási idő, I2, alfa megjelenése) ellenőrzése | kórházi görbe, alfa > 50% febr. közepén, tünetmentes arány, IFR | `scenarios_round0.yaml` |
| 0b | terjedés visszaállítása: minden variáns fertőzőképessége x f (1,15 / 1,25 / 1,35), impulzus vagy januári alfa | 2. hullám fertőzése és kórházi csúcsa a baseline szintjén | `scenarios_round0b.yaml` |
| 1b | kórházi fertőzőképesség 1,0 rögzítve; vad típus 1,13 / 1,17 / 1,21 x alfa 2,10 / 2,30, januári alfa, 10 futás | mindkét hullám kórházi csúcsa és halálozása, HCW-kiesés | `scenarios_round1b.yaml` |
| 1c | finomrács: vad típus 1,14 / 1,16 x alfa 2,14 / 2,17 / 2,20, 10 futás | mint az 1b | `scenarios_round1c.yaml` |
| 2a | a 2. hullám alakja: kórházi tartózkodás (I5_h, I6_h) 10 / 12 nap a 7 helyett, azonos kórházi betegnappal és IFR-rel, az `r1c_w114_a220` alapján, 10 futás | kórházi csúcs ideje, jan. 31. / csúcs | `scenarios_round2a.yaml` |
| 3 | validált progresszió, kizárólagos JEK; vad típus 0,93 / 0,95 / 0,97 x alfa 1,85 / 1,95 (kórházi fert. 1,0), és kórházi fert. 0,7 a mostani vad típussal; 10 futás x 52 hét | teljes éves kórházi görbe és halálozás, hullámonkénti megoszlás; őszi HCW-kiesés | `scenarios_round3.yaml` |
| 3b | megerősítés: vad típus 0,94 / 0,95 x alfa 1,87 / 1,90, 20 futás x 52 hét | mint a 3. kör; a végső jelölt kiválasztása | `scenarios_round3b.yaml` |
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
scp -r "cl:~/PanSim/pansim/experiments/refit_2waves/results/r3b_*" ./experiments/refit_2waves/results/
python experiments/refit_2waves/refit_eval.py [--elotag r3b_] [--cel-arany 0.15]
python experiments/refit_2waves/plot_candidate.py [r3b_w095_a187]   # egy forgatókönyv és a valós adatok, 4 panel, teljes év
```

A kimenet `outputs/refit_eval.csv`, `.md` és `.png`, gitignored, mert az SZTE-görbe bizalmas. A két referencia
(validált baseline és `covidExcl_focusJEK_hospInf10`, 20-20 futás) mindig bekerül. A lezárt körök futásai
(`s1_*`, `r0_*`) helyben az `experiments/_archiv/refit_2waves/results/` alatt vannak; a `--elotag` és a `--csak`
ott is keres (pl. `--elotag r0_`).

## Nyitott kérdések

1. **Átfertőződési célszám** (`--cel-arany`): a regisztrált esetek és a fertőzések aránya 2021-06-30-ig, vagy
   szeroprevalencia egy adott napon. Peti / irodalom. Enélkül a súlyosság és az átfertőződés nem választható szét.
2. Témavezetői jóváhagyás az újraillesztésre és arra, hogy a kizárólagos JEK a baseline része legyen.
3. ~~Illesztési végpont~~: a 3. körtől a teljes év (2021-09-20-ig) a populációra, az SZTE-kiesésre csak 2021-01-31-ig.
