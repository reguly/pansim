# Az ODE paraméterei: források és csökkentett illesztés

**Kiindulás:** a témavezetői visszajelzés szerint az (A) illesztés néhány paramétere nem reális, és túl sok a
szabad paraméter. Ez a jegyzet összegyűjti a rögzítéshez elérhető forrásokat, és leírja a csökkentett illesztést
(`kalibracio_csokkentett.py`, MATLAB: `SIHDR_HCW_csokkentett.m`; mindkettő kikerült a repóból, a git-előzményben
megvan: `git show 74440b1:experiments/hcw_interventions/ODE/kalibracio_csokkentett.py`).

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
| τ_H | 1/10 | **1/10** (1/12 a T42_LOS12-ben) | panSim I5_h/I6_h; cikk és tábla: 1/12 |
| ω | 1/1000 | **0** | cikk |
| β_PH | 0,00499, illesztett | **0,005** | a v3 felbontása θ·σ_w·β_p·q_H = 0,5·0,3·(1/3)·**0,1**, q_H a cikkből és a panSim-ből (a v3-ban 0,7) |
| β_HH | 0,005 | 0,005 | változatlan (v3; a fertőzések kb. 2%-a) |
| κ_work | 0 | 0 | panSim: a kórházat nem zárja munkahelyi karantén |
| c_test | 0,35 | 0,35 = p_teszt · érzékenység = 0,467 · 0,75 | panSim; az érzékenység témavezetői érték (4. pont) |
| P_0, e_v, τ_v | rögzített | változatlan | panSim |

**Szabad marad:** ρ_c (a HCW-k közösségi fertőződése a civilekéhez képest), κ_comm (közösségi kontaktkarantén)
és a c(t). A HCW-specifikus paraméterek egyik forrásban sincsenek benne.

## 3. Témavezetői visszajelzés (`SIHDR_HCW_A_kalibralt_reviewed.m`, 2026-11-26)

| paraméter | (A) | témavezetői érték / megjegyzés | hogyan került be |
|---|---|---|---|
| ω | 1/1000 | túl kicsi, **1/365** | T42 változat |
| τ_I | 1/8 | **1/6**, variánsfüggő | T42 |
| p_D | 0,212 | **0,176** | T42 |
| c_test | 0,35 | **0,75**: a teszt **érzékenysége** | szétbontva: c_test = p_teszt · érzékenység, érzékenység = 0,75 rögzítve, p_teszt = 0,467 (a kiszűrt arány a panSim-mel egyezik). Az érzékenység felső korlát: a tesztelési forgatókönyvekben és a (B) illesztésben c_test ≤ 0,75 |
| c(t) | nyáron 0,05-ig csökken | `max(c, 0.2) + 0.13` | T42: a c(t) alsó korlátja 0,2 az illesztésben |
| P_0 | 609 | „ennyi beteg Szegeden?” | nyitott: a 609 a panSim szintetikus populációjának nem COVID-os kórházi betege; a valós ágyszám forrásból kellene |
| β, ρ_c, β_PH, κ_comm | – | megjelölve | β és β_PH rögzítve, ρ_c és κ_comm szabad |
| HCI-csonkolás | `max(HCI − 0,5; 0)` | „elég csúnya” | változatlan (a panSim futásonként egészre csonkolt HCI-jéhez kell) |
| **kórházi kimenet** | `τ_H·H/Dolgozók_aránya` | **szorzás kell**: a dolgozóhiány hosszabb ápolást jelent | **javítva** minden ODE-ben (Python `kalibracio.py`, MATLAB A_kalibralt, csokkentett, v3): kimenet `τ_H·H·DA`, halálozás esélye `p_D/DA`. A v3 leírása is lassulást írt, az egyenlet ennek az ellenkezőjét adta |

Az egyenlet javítása után az (A) és (B) illesztést, a forgatókönyveket, a mortalitást és a karanténkísérletet
újrafuttattam. Az (A) alig változik (p_H 0,045, p_D 0,22, ρ_c 1,49, κ_comm 2,08; kumulált HCW-fertőzés 4361).
A (B)-ben a munkahelyi karantén (κ_work) 0,62-ről 0-ra csökken, a κ_comm 2,35-ről 3,77-re nő, a c_test az új
0,75-ös felső korláton áll; az SZTE-illeszkedés változatlan (r = 0,96). A forgatókönyvek ODE-arányai legfeljebb
0,02-vel változnak.

## 4. A csökkentett illesztés eredménye (javított egyenlettel)

Ugyanazokra a panSim-görbékre illesztve, mint az (A): kórházi ápoltak, új civil fertőzések, HCE, HCI és
halálozás. Mindegyik változatban 2 szabad paraméter (ρ_c, κ_comm) és 10 c(t)-csomópont (6 hetente):
- **R42_LOS10:** a forrásértékek (τ_I = 1/7, ω = 0, p_D = 0,205), kórházi idő 10 nap;
- **T42:** a témavezetői értékek (τ_I = 1/6, ω = 1/365, p_D = 0,176, c(t) ≥ 0,2), kórházi idő 10 nap;
- **T42_LOS12:** mint T42, kórházi idő 12 nap.

| | (A) | R42_LOS10 | T42 | T42_LOS12 | panSim |
|---|---|---|---|---|---|
| szabad paraméter + c(t)-csomópont | 5 + 19 | 2 + 10 | 2 + 10 | 2 + 10 | – |
| ρ_c | 1,49 | 1,52 | 1,30 | 1,38 | – |
| κ_comm | 2,08 | 2,63 | 3,13 | 3,34 | – |
| kumulált HCW-fertőzés | 4361 | 4339 | 4491 | 4508 | 4333 |
| HCW / civil incidencia-arány | 1,45 | 1,42 | 1,43 | 1,57 | 1,37 |
| közösségből / betegtől / kollégától | 71 / 27 / 2% | 71 / 27 / 2% | 67 / 32 / 2% | 64 / 34 / 2% | – |
| kieső-csúcs, 2. hullám | 3,8% | 3,8% | 4,1% | 4,0% | – |

Illeszkedés (korreláció; RMSE):

| cél | (A) | R42_LOS10 | T42 | T42_LOS12 |
|---|---|---|---|---|
| kórházi ápoltak | 0,985; 10,6 fő | 0,977; 13,5 | **0,987; 11,1** | 0,982; 18,7 |
| új civil fertőzés | 0,987; 23 fő/nap | 0,982; 27 | 0,980; 27 | 0,978; 29 |
| HCE | 0,997; 0,87 fő/nap | 0,991; 1,39 | 0,991; 1,47 | 0,990; 1,54 |
| HCI | 0,989; 0,23 pp | 0,976; 0,34 | 0,970; 0,38 | 0,969; 0,39 |
| kumulált halálozás (panSim: 554) | 554 | 531 | **470** | 434 |

**Értelmezés:**
- A témavezetői értékekkel (T42) a modell a panSim kórházi és fertőzési görbéit ugyanolyan jól követi, mint
  az (A), 24 helyett 12 paraméterrel. A c(t) 0,2 alatti értékei nem kellenek: nyáron a prevalencia
  így is nulla közelébe megy.
- **A halálozás 15%-kal alacsonyabb a panSim-énél.** Oka a p_D = 0,176: a panSim-ben a kórházi halálozás
  aránya ennél nagyobb (az (A) szabad illesztése 0,22-t ad, a valós adatra illesztett (B) 0,20-at). Ha a
  halálozást is követni kell, a p_D-t szabadon kell hagyni (3. szabad paraméter), vagy 0,2–0,22-re rögzíteni.
- A rövidebb fertőző idő (6 nap) mellett nagyobb a betegtől kapott fertőzés aránya (32%), és kisebb a ρ_c
  (1,30). A HCW-fertőzés összesen 4%-kal több, mint a panSim-ben.
- A 12 napos kórházi idő (T42_LOS12) a kórházi görbét túllövi és a halálozást tovább csökkenti; a panSim-hez
  a 10 nap illik.

Kimenetek (git-ignored, archiválva: `experiments/_archiv/hcw_interventions/ODE/kalibracio_kimenet/csokkentett/`): (`parameterek_osszevetes.csv`, `illeszkedes.csv`,
`parameterek.json`, `csokkentett_illesztes.png`). MATLAB: `SIHDR_HCW_csokkentett.m` (`valtozat = 'T42'` vagy
`'R42_LOS10'`), az eredmény a Pythonnal egyezik.
