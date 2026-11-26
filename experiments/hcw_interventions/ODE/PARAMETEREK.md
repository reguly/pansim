# Az ODE paraméterei: források és csökkentett illesztés

**Kiindulás:** a témavezetői visszajelzés szerint az (A) illesztés néhány paramétere nem reális, és túl sok a
szabad paraméter. Ez a jegyzet összegyűjti a rögzítéshez elérhető forrásokat, és leírja a csökkentett illesztést
(`kalibracio_csokkentett.py`, MATLAB: `SIHDR_HCW_csokkentett.m`).

## 1. Források a repóban

**Polcz et al. 2025, „Smart epidemic control: A hybrid model blending ODEs and agent-based simulations for
optimal, real-world intervention planning”**, PLOS Comput Biol 21(5): e1013028
([cikk](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013028)). Ugyanazt a panSim-et
kalibrálja. A cikkben a paramétertábla képként szerepel; a számok a repóból valók:
`matlab/Study2/Step2_Manual_Parameter_Calibration.m` („PLOS CB cikkben levő paraméterek”) és
`matlab/Study2/The_ODE_model_and_params.pdf`. Modell (SLPIAHDR): a fertőzési tag
`β·(P + I + q_A·A + q_H·H)·S/N`.

| paraméter | jelentés | érték | a cikkben |
|---|---|---|---|
| q_A | tünetmentesek relatív fertőzőképessége | 0,75 | rögzített |
| q_H | kórházban fekvők relatív fertőzőképessége | 0,1 | rögzített |
| τ_L | lappangás | 1/1,5 nap | kalibrált |
| τ_P | tünetek előtti fertőző szakasz | 1/3,1 nap | kalibrált |
| τ_I | tünetes fertőző szakasz | 1/4 nap | rögzített (szerológia) |
| τ_A | tünetmentes fertőző szakasz | 1/4 nap | kalibrált |
| τ_H | kórházi tartózkodás | 1/12 nap | rögzített (klinikai adat) |
| p_I | tünetessé válás | 0,48 | kalibrált |
| p_H | kórházba kerülés tünetesként | 0,076 | kalibrált |
| p_D | halálozás kórházban | 0,48 | kalibrált |
| β | fertőzési ráta | a panSim kimenetéből visszaszámolva, beavatkozásonként (LUT) | – |
| ω, ν | védettségvesztés, oltás | 0, 0 | rögzített |

A q_A = 0,75 és a q_H = 0,1 a panSim beállításai is (I2, illetve I5_h/I6_h fertőzőképessége).

**A csoport panSim-re kalibrált táblája:** `matlab/Parameters/Par_HUN_2024-02-26_Agens_Wild.xlsx`. A
`Step2_Manual_Parameter_Calibration.m` ezt használja alapként, és a Water Research cikk értékeit is idézi.

| | L | P | A | I | H (nap) | p_I | p_H | p_D | β₀ |
|---|---|---|---|---|---|---|---|---|---|
| ágensalapú, vad típus | 3 | 3 | 4 | 4 | 12 | 0,6 | 0,076 | 0,205 | 0,33 |
| ágensalapú, alfa | 2,5 | 3 | 3 | 4 | 11,5 | 0,5 | 0,105 | 0,26 | 0,5 |
| Water Research cikk | 3 | 4 | 4 | 3 | 12 | 0,46 | 0,076 | 0,259 | – |

A p_D-re a két forrás eltér (cikk: 0,48; tábla: 0,205). Az eredeti (A) illesztés 0,212-t adott, ez a táblát
támasztja alá, ezért a 0,205-öt használjuk.

## 2. Átszámítás a SIHDR_HCW modellre

A SIHDR-ben nincs lappangó (L), tünetek előtti (P) és tünetmentes (A) szakasz:

| paraméter | (A), eredeti | rögzített érték | forrás |
|---|---|---|---|
| β | 1/3 | 1/3 | tábla: β₀ = 0,33 |
| τ_I | 1/8 | **1/7** | P + I = 3 + 4 nap (cikk: 3,1 + 4) |
| p_H (fertőzésenként) | 0,0467, illesztett | **0,0456** | tábla: p_I·p_H = 0,6·0,076 (cikk: 0,48·0,076 = 0,036) |
| p_D | 0,212, illesztett | **0,205** | tábla |
| τ_H | 1/10 | **1/12** (R42) vagy 1/10 (R42_LOS10) | cikk és tábla, illetve panSim I5_h/I6_h |
| ω | 1/1000 | **0** | cikk |
| β_PH | 0,00499, illesztett | **0,005** | a v3 felbontása θ·σ_w·β_p·q_H = 0,5·0,3·(1/3)·**0,1**, q_H a cikkből és a panSim-ből (a v3-ban 0,7) |
| β_HH | 0,005 | 0,005 | változatlan (v3; a fertőzések kb. 2%-a) |
| κ_work | 0 | 0 | panSim: a kórházat nem zárja munkahelyi karantén |
| c_test, P_0, e_v, τ_v | rögzített | változatlan | panSim |

**Szabad marad:** ρ_c (a HCW-k közösségi fertőződése a civilekéhez képest), κ_comm (közösségi kontaktkarantén)
és a c(t). A HCW-specifikus paraméterek egyik forrásban sincsenek benne.

## 3. A csökkentett illesztés eredménye

Ugyanazokra a panSim-görbékre illesztve, mint az (A): kórházi ápoltak, új civil fertőzések, HCE, HCI és
halálozás. Változatok:
- **R21:** rögzített paraméterek, c(t) 19 csomóponttal (csak a paraméterrögzítés hatása);
- **R42:** c(t) 6 hetente, 10 csomóponttal;
- **R42_LOS10:** mint R42, kórházi idő 10 nap.

| | (A) eredeti | R21 | R42 | R42_LOS10 | panSim |
|---|---|---|---|---|---|
| szabad paraméter + c(t)-csomópont | 5 + 19 | 2 + 19 | 2 + 10 | 2 + 10 | – |
| ρ_c | 1,47 | 1,59 | 1,57 | 1,50 | – |
| κ_comm | 2,07 | 2,80 | 2,75 | 2,59 | – |
| kumulált HCW-fertőzés | 4362 | 4299 | 4332 | 4339 | 4333 |
| HCW / civil incidencia-arány | 1,45 | 1,51 | 1,51 | 1,40 | 1,37 |
| közösségből / betegtől / kollégától | 70 / 28 / 2% | 69 / 29 / 2% | 69 / 29 / 2% | 72 / 27 / 2% | – |
| kieső-csúcs, 2. hullám | 3,8% | 4,0% | 3,8% | 3,8% | – |

Illeszkedés (korreláció, RMSE):

| cél | (A) | R21 | R42 | R42_LOS10 |
|---|---|---|---|---|
| kórházi ápoltak | 0,985; 10,7 fő | 0,978; 16,5 | 0,970; 18,6 | 0,976; 13,5 |
| új civil fertőzés | 0,987; 23 fő/nap | 0,987; 25 | 0,981; 28 | 0,982; 27 |
| HCE | 0,997; 0,87 fő/nap | 0,995; 1,01 | 0,990; 1,47 | 0,991; 1,38 |
| HCI | 0,989; 0,23 pp | 0,980; 0,31 | 0,974; 0,35 | 0,976; 0,34 |
| kumulált halálozás (vége: 554) | 553 | 497 | 502 | 539 |

**Értelmezés:**
- A paraméterek számát 24-ről 12-re csökkentve az illeszkedés alig romlik: minden korreláció 0,97 felett marad.
- A HCW-eredmények gyakorlatilag nem változnak: kumulált fertőzés 4300–4340, ugyanaz a 70/28/2%-os
  forrásmegoszlás, ugyanaz a kieső-csúcs.
- A 12 napos kórházi idő mellett a halálozás 10%-kal alacsonyabb a panSim-énél. A panSim-ben a súlyos betegek
  kórházi állapota átlagosan 10 napig tart, ezért a panSim-hez illesztéshez az **R42_LOS10** a javasolt; a
  valós adatra (B) illesztésnél a 12 nap az irodalmi érték.
- ρ_c és κ_comm kissé nő (1,5–1,6, illetve 2,6–2,8), mert a rögzített, rövidebb fertőző idő mellett a HCW-k
  közösségi kitettségét ezek veszik át.

Kimenetek (git-ignored): `kalibracio_kimenet/csokkentett/` (`parameterek_osszevetes.csv`, `illeszkedes.csv`,
`parameterek.json`, `csokkentett_illesztes.png`).
