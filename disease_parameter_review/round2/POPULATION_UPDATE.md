# Round 2 Population Update: EHIS 2019 Hungarian Comorbidities (`agents1.json`)

**Date:** 2026-12-09  
**Script:** [`scripts/update_agents_comorbidities.py`](../../scripts/update_agents_comorbidities.py)  
**E1 Analytic Script:** [`scripts/verify_e1_comorbidity_hr.py`](../../scripts/verify_e1_comorbidity_hr.py)  

---

## 1. Backup & Integrity Verification

Before any modification, `inputRealExample/agents1.json` was backed up verbatim:

| File | SHA-256 | Notes |
|---|---|---|
| `inputRealExample/agents1.json.bak_orig` | `12fa0844c8e99ed7f41c7852f642bf6470cd73584113130fa24b088522567985` | Original Szeged population (`184,745` agents: `178,746` residents + `5,999` tourists) |
| `inputRealExample/agents1.json` (updated, `class5`) | `eea1fcb1418cd1cac09e9108fecf3d8705b5279a5fa571ac06979f53155e1767` | EHIS 2019-calibrated `preCond` (`0..5`, explicit `5=multimorbid`); **all `184,745` agents verified identical on every non-`preCond` field** |

---

## 2. Pre-Build Audit & Settled Design Decisions (`NEXT_STEPS.md` Sec. 3 & Review Fixes)

1. **Flag definition (PanSim classes `0..5` with explicit multimorbidity)**:
   - Original `agents1.json` had `64.93%` comorbid at `60–69` (and `66.69%` at age 70), dropping abruptly to **`0.00%` for ages 71–90** — a generator age-cutoff bug combined with inflated 45–69 prevalence far above the EHIS 4-condition union (`18%–36%` at `60–69`).
   - Updated mapping aligns 1-to-1 with `inputConfigFiles/parameters_grounded.json` and EHIS 2019 (`data/hu_comorbidity_targets_pansim_age_bands.csv`), stratified by sex (`M`/`F`) and age band (`15–29, 30–44, 45–59, 60–69, 70–79, 80+`):
     - `"0"` (`healthy`)
     - `"1"` (`diabetes`): single-condition EHIS `diabetes`
     - `"2"` (`cardiovascular`): single-condition correlated union of EHIS `chronic_angina_CHD`, `heart_attack`, and `stroke` (within-CVD 1-factor Gaussian copula $\rho_{\text{cvd}} = 0.50$, yielding latent CVD prevalence `11.8%` at `60–69`, `19.6%` at `70–79`, `22.7%` at `80+`). Because this class combines CHD (`Williamson HR 1.17`) and stroke (`HR 2.16`), its target HR is set above pure CHD (`total HR ~1.31`).
     - `"3"` (`chronickidney`): single-condition EHIS `kidney_problems`
     - `"4"` (`chronicobstructivepulmonary`): single-condition EHIS `chronic_lower_resp_excl_asthma`
     - `"5"` (`multimorbid`): **any agent with $\ge 2$ latent chronic conditions** (capped combined odds HR `hosp 2.00, death 2.40` $\rightarrow$ death-weighted total HR `2.132`, in-hosp cOR `1.557`).
   - **Why `class5` replaced initial `dominant` priority**: Under single-class priority (`diabetes > COPD > CKD > CVD`), the priority order contradicted the final hazard ratios (CKD carries higher mortality risk than diabetes), and at `60+` only 34–51% of CKD/CVD/COPD agents retained their own class while 9–15% multimorbid agents were compressed onto a single-condition HR. Switching to **`class5`** preserves exact single-condition classes for everyone with one condition, gives multimorbid agents (`8.95%` at `60–69`, `12.93%` at `70–79`, `14.92%` at `80+`) their own elevated risk stratum, and restores realistic within-age-band risk stratification (`Max/Min` IFR spread `4.52×` at `60–69`, `3.80×` at `70–79`, `2.93×` at `80+`) for targeting/shielding scenarios. The optional `--multimorbid-mode dominant` fallback also now uses risk-ordered priority `3,1,4,2` (`CKD > DM > COPD > CVD`).
   - **Hypertension excluded (P2, high confidence)**: Williamson et al. (2020) shows strong age inversion (`HR 3.10` at 18–39 falling to `0.73` at 80+), so hypertension is not added as a flat HR.
   - **Under-15s (`0–14`)**: kept at `0.0%` (EHIS starts at age 15).
2. **Joint correlation structure (Ulambayar 2023 + Ladányi 2023 cross-check)**:
   - Sampled jointly via a 1-factor equicorrelated Gaussian copula across `(diabetes, CVD, CKD, COPD)` within each `(sex, age_band, care_home)` cell.
   - Solving $\rho_{\text{cross}}$ to match **Ulambayar et al. (2023)** EHIS 2019 Hungary $P(\text{CVD} \mid \text{diabetes}) = 29.4\%$ yields $\rho_{\text{cross}} = 0.4899$ (realized `29.09%`).
   - **Out-of-sample cross-check (Ladányi et al. 2023)**: that same $\rho_{\text{cross}} = 0.4899$ predicts $P(\text{CKD} \mid \text{diabetes}, 70+) = 17.53\%$, consistent with Ladányi 2023 NHIFM claims (`14.85%` in $>70\text{ y}$, where authors explicitly document CKD under-recording in claims).
   - **Diabetes age-structure cross-check (Ladányi et al. 2023)**: applying EHIS 2019 rates to Szeged's resident age pyramid gives `30.0%` of diabetics aged `60–69` and `34.0%` aged `70+` (vs Ladányi 2023 nationwide NHIFM claims `34.1%` / `36.1%`; slight shift expected because Szeged is a university city with younger adult share).
3. **Nursing-home residents (`locType == 22`)**:
   - Audit of `agents1.json` + `locations0.json` identified **440 actual nursing-home residents** (agents whose home entry `locations[].typeID == 2` points to one of the 8 `locType == 22` nursing homes: `104` aged `60–69`, `156` aged `70–79`, `180` aged `80+`), distinct from `280` staff (`typeID == 4`) and `~6,000` visitors (`typeID == 7`).
   - Applied `--care-home-mult 1.25` (midpoint of the labelled `1.0–1.5` sensitivity range) to those 440 residents only (raising care-home `80+` any-comorbidity to `42.2%` vs `36.7%` city-wide).

---

## 3. Before vs. After Comorbidity Prevalence (Residents, `typeID != 9`, `class5`)

| Age band | N | Orig Any% | **New Any%** | `c1` DM only% | `c2` CVD only% | `c3` CKD only% | `c4` COPD only% | **`c5` Multimorbid ($\ge 2$)%** | Latent Marginals (DM / CVD / CKD / COPD %) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `0–4` | 6,832 | 0.00 | **0.00** | 0.00 | 0.00 | 0.00 | 0.00 | **0.00** | 0.00 / 0.00 / 0.00 / 0.00 |
| `5–14` | 14,885 | 0.00 | **0.00** | 0.00 | 0.00 | 0.00 | 0.00 | **0.00** | 0.00 / 0.00 / 0.00 / 0.00 |
| `15–29` | 39,406 | 3.19 | **2.72** | 1.09 | 0.10 | 0.28 | 0.89 | **0.36** | 1.38 / 0.17 / 0.44 / 1.15 |
| `30–44` | 45,397 | 11.79 | **5.66** | 1.57 | 0.50 | 0.88 | 1.79 | **0.92** | 2.20 / 0.85 / 1.32 / 2.42 |
| `45–59` | 30,024 | 49.18 | **15.93** | 6.27 | 2.23 | 0.85 | 2.33 | **4.25** | 9.63 / 4.75 / 2.30 / 4.80 |
| `60–69` | 20,242 | 64.93 | **27.79** | 10.60 | 5.20 | 0.92 | 2.12 | **8.95** | 18.19 / 11.81 / 3.59 / 6.26 |
| `70–79` | 13,314 | 7.53 | **34.00** | 8.68 | 9.22 | 1.28 | 1.90 | **12.93** | 18.90 / 19.60 / 5.87 / 7.68 |
| `80+` | 8,646 | 0.00 | **36.71** | 7.76 | 10.47 | 1.71 | 1.85 | **14.92** | 19.20 / 22.72 / 7.07 / 8.65 |

---

## 4. Regenerated Transitions & Final E1 Analytic Audit (`class5` + Calibrated Sex/Comorbidity HRs)

All **42** transition matrices (`transition_illness{0..5}_{1..7}.json`) in `inputConfigFiles/progressions_grounded/` were regenerated via `scripts/generate_grounded_transitions.py --agents inputRealExample/agents1.json` (and embedded clean-clone weights updated to match byte-for-byte). Every PanSim age band hits its seroprevalence-anchored population `IHR` and `IFR` targets, with smoothly monotonic healthy baselines.

| Age band | Pop IHR | Pop IFR | M/F IFR | DM HR | CVD HR | CKD HR | COPD HR | Multimorbid HR | Within-Band `Max/Min` IFR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0–4` | 0.082% | 0.0004% | 1.650 | 2.426 | 1.652 | 2.827 | 2.237 | 4.419 | `1.65×` *(sex only)* |
| `5–14` | 0.148% | 0.0010% | 1.650 | 2.408 | 1.646 | 2.800 | 2.224 | 4.360 | `1.65×` *(sex only)* |
| `15–29` | 0.392% | 0.0058% | 1.650 | 2.339 | 1.623 | 2.697 | 2.172 | 4.140 | `6.83×` |
| `30–59` | 2.455% | 0.2387% | 1.650 | 1.961 | 1.483 | 2.159 | 1.874 | 3.069 | `5.07×` |
| `60–69` | 8.795% | 1.5570% | 1.650 | 1.843 | 1.434 | 2.007 | 1.770 | 2.740 | `4.52×` |
| `70–79` | 17.035% | 5.0365% | 1.650 | 1.662 | 1.354 | 1.775 | 1.614 | 2.300 | `3.80×` |
| `80+` | 30.346% | 15.4959% | 1.650 | 1.417 | 1.237 | 1.474 | 1.398 | 1.775 | `2.93×` |
| **Death-wt mean** | — | — | **1.650** | **1.576** | **1.311** | **1.672** | **1.537** | **2.132** | — |
| **In-hosp cOR** *(hosp-wt)* | — | — | — | **1.353** | **1.186** | **1.440** | **1.295** | **1.557** | — |

**Key E1 notes**:
- **Odds-scale attenuation**: At high baseline risk (`70–79` and `80+`, where $>80\%$ of deaths occur), odds-scale HRs naturally shrink relative to low-risk multiplicative products (`~1.6×1.2 ≈ 1.9`), so setting odds-scale `COMORB_HR_HOSP = {1:1.45, 2:1.25, 3:1.50, 4:1.45, 5:2.00}` and `COMORB_HR_DEATH = {1:1.75, 2:1.35, 3:2.00, 4:1.60, 5:2.40}` jointly matches both Williamson 2020 total death HRs and Henkens 2022 in-hospital ORs.
- **Sex ratio (`1.650`)**: Because Williamson's `1.59 (1.53–1.65)` is a population-level death HR (and women had slightly higher cumulative infection share in health/care occupations), setting per-infection M/F IFR to `1.650` (`1.24 hosp × 1.21 ICU × 1.10 death`) sits slightly above `1.59` rather than at the low end.

---

## 5. Non-Tautological Population Sensitivity Audit: Care-Home vs. Community `80+` IFR & Within-Band Risk Spread

Because `generate_grounded_transitions.py` re-solves healthy baselines to hit fixed age-band population `IHR`/`IFR`, reporting population-average IFR across comorbidity assumptions is invariant by construction. The informative quantities are **care-home vs. community `80+` IFR** (`n=180` care-home residents vs `n=8,466` community residents aged `80+`) and **within-age-band risk spread (`Max/Min` IFR)**:

| Sensitivity Arm | `80+` Care-Home Any% | `80+` Care-Home IFR | `80+` Community IFR | Care-Home / Comm IFR | `60–69` `Max/Min` | `80+` `Max/Min` |
|---|---:|---:|---:|---:|---:|---:|
| `care_home_mult = 1.00×` (no excess) | 35.0% | 15.08% | 15.51% | `0.972×` | `4.52×` | `2.93×` |
| **Baseline (`care_home_mult = 1.25×`)** | **42.2%** | **15.64%** | **15.49%** | **`1.009×`** | **`4.52×`** | **`2.93×`** |
| `care_home_mult = 1.50×` | 52.2% | 16.37% | 15.48% | `1.057×` | `4.52×` | `2.93×` |
| `care_home_mult = 2.00×` (upper stress test) | 62.8% | 17.46% | 15.45% | `1.130×` | `4.52×` | `2.93×` |

**Honest structural limitation**: Even under a `2.0×` care-home chronic-disease multiplier (`62.8%` any-comorbidity), care-home `80+` IFR is only `1.13×` community `80+` IFR (`17.46%` vs `15.45%`, and `1.009×` at `1.25×` baseline because care-home `80+` skews female!). The 4 EHIS chronic conditions alone do **not** capture nursing-home frailty/dementia excess mortality (`~2–3×` observed in long-term care cohorts). If Phase 2 requires realistic care-home outbreak fatality rates, an explicit frailty/care-home severity modifier (separate from the 4 EHIS conditions) will be needed.
