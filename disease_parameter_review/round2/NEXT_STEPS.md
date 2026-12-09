# Next steps: disease-mechanism round (population comorbidities, infectiousness, severity, durations, immunity)

Scope change from the Stage 1 report: this round is about representing the disease correctly, not reproducing the Hungarian epidemic curves. Wave sizes, timing, mobility and behaviour are recorded as Phase 2 targets (`data/phase2_targets_and_intervals.csv`) and are not tuned here.

Evidence behind every number below is in `data/literature_evidence_round2.csv` (113 rows, with read depth and caveats) and `data/references_round2.csv`. Read-depth caveat: all papers came through a fetch tool's account of the paper, not the PDF. Twohig 2021 and the Bavarian waning study were read at abstract level only. Crossref could not be reached, so DOIs come from the papers' own pages and were not independently checked.

## 1. Corrections to my earlier review of the calibration report

1. **Generation interval.** I said the BA.1 generation interval of 4.9 d looked too long against 3-4 d in the literature. That compared an emergent early-growth value with realised values. Xu 2023 gives a realised BA.1 generation time of 2.99 d (2.48-3.49) and serial interval 3.21 d, but intrinsic generation times of 5.86 d (Alpha), 5.67 d (Delta) and 6.84 d (BA.1, one study). Realised intervals shrink with susceptible depletion and behaviour. The model's 4.9 d is therefore not shown to be wrong. Compare PanSim's early-growth interval to intrinsic estimates, and its later serial interval to realised ones.
2. **Zero floor on protection against severe disease.** I suggested this could explain the Omicron overshoot and cited a plateau near 0.5 in older adults. This round found no support for that plateau in vaccine-induced protection. Wright 2022, Shrotri 2022 and the Bavarian cohort all show continued decline out to 8-15 months. Only prior-infection protection against severe disease is flat within error (Bobrovitz 2023: 82.5, 80.1, 74.6% at 3, 6, 12 months, change not significant). The current curves already match Bobrovitz to 12 months. Treat the floor as a low-priority sensitivity beyond 12-15 months.
3. **Delta vs Alpha.** I said the model ratio (2.5 / 1.5 = 1.67) looked low. The evidence read supports that: Twohig 2021 gives HR 2.26 (1.32-3.89, abstract level) and Varea-Jimenez 2023 gives an odds ratio of 1/0.57 = 1.75. The model sits at or just below the lower end.
4. **Male/female IFR.** The report's scorecard has 2.06 against a target band of 1.60-2.30. Williamson 2020 gives an adjusted male HR of 1.59 (1.53-1.65) and Henkens 2022 implies about 1.54. The band's upper half has no support in what I read.
5. **Omicron symptomatic scaling.** The earlier removal of the 0.75 scaling is defensible; the new evidence is too weak to reverse it. Yu 2022 pools 25.5% asymptomatic for Omicron against 8.4% for Delta, but with 4 Delta studies and implausible subgroup values (children 82.5%, elderly 62%).

## 2. Proposed parameter priors (for you to accept or edit before anything is changed)

| # | Parameter | Current | Evidence | Proposed central (range) | Confidence |
|---|---|---|---|---|---|
| P1 | Comorbidity effects (total death HR per condition) | OR on hosp odds: diabetes 1.60, CVD 1.30, CKD 1.35, COPD 1.55; death OR 1.20; implied total death about 1.6-1.9 | Williamson 2020; Henkens 2022 | diabetes 1.5 (1.3-1.95); CVD 1.2 (1.1-1.5); CKD 1.4-2.0 (1.3-2.5, depends on how EHIS "kidney problems" maps to eGFR); COPD 1.5 (1.3-1.65) | medium. Williamson is a total-effect HR in the unvaccinated era; Henkens is conditional on admission |
| P2 | Hypertension | not modelled | Williamson 2020: HR 3.10 at 18-39 falling to 0.73 at 80+ | do not add as a flat HR | high |
| P3 | Male/female | hosp 1.30, ICU 1.35, death 1.11 (IFR 2.06) | Williamson 2020; Henkens 2022 | combined IFR ratio 1.55-1.65 | medium-high |
| P4 | Delta / Alpha hospitalisation ratio | 1.67 | Twohig 2021; Varea-Jimenez 2023 | 2.0 (1.75-2.3) | medium. Alpha vs ancestral not re-read this round (gap) |
| P5 | BA.1 hospitalisation scalar, relative to ancestral | 1.0 (= 0.40 x Delta) | Nyberg 2022 unvaccinated HR 0.30 (0.28-0.32); Varea-Jimenez unvaccinated OR 0.28 | 0.75 (0.6-1.0) | medium. HR vs odds, early Omicron, incidental admissions |
| P6 | Variant severity by age | uniform odds scaling | Nyberg 2022 BA.1/Delta admission HR: <10 y 1.10 (0.85-1.42), 60-69 y 0.25, 80+ 0.47 | age-dependent scalar; children close to 1 relative to Delta | medium |
| P7 | Conditional severity given admission (BA.1 vs Delta) | ICU x0.65, death x0.85 (product 0.55) | Hyams 2022: ventilation/death RR 0.33 (0.21-0.50); FiO2>28% RR 0.42 | keep for now, test (E5) | low-medium |
| P8 | VEI, pre-Omicron | 0.45-0.55 | Madewell 2022 (index case fully vaccinated): Alpha 0.75 (0.70-0.80), Delta 0.22 (0.11-0.32) | variant-specific: Alpha 0.75, Delta 0.2 (0.1-0.3) | medium. Few studies; contact-tracing bias |
| P9 | VEI, Omicron | 0.20 | Madewell 2022: 0.18 (0.01-0.33); Puhach 2022: no infectious-titre drop for 2-dose, 5.3-fold lower for boosted | 2-dose 0.2 (0-0.33); booster 0.2-0.5, low confidence | low for booster |
| P10 | Ward stay, Omicron / Delta | 6.0 / 8.0 = 0.75 | Tobin 2023 ratios: 0.60 / 0.68 / 0.62 (mixed period), 0.57 / 0.51 / 0.49 (Omicron-only), ages 0-39 / 40-69 / 70+ | 0.55-0.65 | medium. Absolute LOS is Australian, so use ratios only |
| P11 | Post-ICU and ICU-survivor stays | R_h 5/8 = 0.63; I6_h survivor 5.5/10 = 0.55 | Tobin 2023: ICU-to-post-ICU ratios 0.62 / 0.60 / 0.63 | consistent; keep | medium |
| P12 | Ward age gradient | 80+ = 2.0 x 30-59; <30 = 0.6 | Tobin 2023 (Delta): 70+ is 3.4 x ages 0-39 and 2.1 x 40-69 | check implied ratios against 80+ and <30; likely broadly consistent | medium |
| P13 | WT incubation (E+I1) | 5.0 d | Xu 2023 ancestral 6.5 d (5.88-7.12), authors note early studies may underestimate | prior 5.0-6.5; Delta 4.6, BA.1 3.5, BA.2 4.1, BA.5 3.8 match the current 4.5 / 3.6 / 3.9 / 3.5 | medium. The ancestral value is the open question |
| P14 | Asymptomatic share by age | 0.60 (0-14) falling to 0.20 (80+) | Wang 2023 age curve: peak 36.2% (26.0-46.5) at 13.5 y, 8.1% (3.4-12.7) at 90.5 y | check against curve; children possibly too asymptomatic | low-medium. The pooled 44.1% disagrees with the paper's own age curve; pre-VOC data |
| P15 | Infectiousness profile | flat step across I1, I3, I4 | Puhach 2022: infectious titre declines toward day 5 after onset; Kandel 2022: RNA peaks about 3 d after onset, but RNA is not infectiousness | keep the step, add an option for decay after onset | low |
| P16 | Waning | exponential, floor 0 | Menegale 2023 half-lives: Omicron symptomatic 87 d, Omicron infection 143 d, Delta infection 540 d | no change, verify (E8) | medium-high |

## 3. Population update (the main build task)

**Why first.** `agents1.json` has 0% comorbidity at 71+ against 64.9% at 60-69, and the severity matrices were solved on that population. Every 70+ result depends on it.

**Targets.** `data/hu_comorbidity_targets_pansim_age_bands.csv` (Hungary, EHIS 2019, both sexes and by sex) maps Eurostat EHIS age bands onto PanSim bands by area weighting. Both-sexes values, % of adults:

| PanSim band | diabetes | angina/CHD | heart attack | stroke | chronic lower resp. (excl. asthma) | kidney problems | high blood pressure |
|---|---|---|---|---|---|---|---|
| 15-29 | 1.4 | 0.0 | 0.1 | 0.1 | 1.1 | 0.4 | 3.4 |
| 30-44 | 2.3 | 0.4 | 0.3 | 0.2 | 2.3 | 1.4 | 10.0 |
| 45-59 | 9.7 | 2.1 | 1.8 | 1.5 | 4.9 | 2.3 | 37.4 |
| 60-69 | 17.9 | 6.3 | 4.3 | 4.0 | 6.6 | 3.8 | 57.9 |
| 70-79 | 19.5 | 12.5 | 6.2 | 6.1 | 7.6 | 5.7 | 66.8 |
| 80+ | 19.4 | 16.2 | 7.5 | 6.7 | 8.2 | 7.1 | 70.1 |

The 80+ row reuses the EHIS 75+ band; there is no 80+ band in the cubes.

**Checks to run before building.**
1. **Definition of the comorbidity flag.** Find out what `agents1.json` counts as a precondition. The union of diabetes, CVD (angina, heart attack, stroke), chronic lower respiratory disease and kidney problems implied by EHIS is bounded between about 18% and 36% at 60-69, and between 19% and 50% at 80+ (maximum of the four vs independence). The file's 64.9% at 60-69 is well above that, so it probably includes hypertension or other conditions.
2. **Multimorbidity.** The matrices are indexed by 5 precondition classes (0-4), which suggests one class per agent. Decide between (a) a dominant-condition rule or (b) adding a multimorbid class with a capped combined HR. I have not seen `generate_grounded_transitions.py`, so check how classes are defined.
3. **Care homes.** EHIS covers community-dwelling adults, while PanSim models nursing homes (`locType 22`). Prevalence in 80+ care-home residents will be higher than EHIS. No source was collected this round; use a labelled sensitivity (for example x1.0-1.5) until one is found.
4. **Under-15s.** EHIS starts at 15. No source collected; assume none of the four conditions in children and flag it.
5. **Undiagnosed diabetes.** EHIS 2019 diabetes (8.9%, self-report) is below the modelled NCD-RisC 2019 estimate of 15.4% for men (UI 7.1-26.8). Treat undiagnosed prevalence as a sensitivity (x1.0-1.7), not a correction.
6. **Joint structure.** Ulambayar 2023 reports 29.4% CVD among diabetics in 2019, so conditions are positively correlated. Sample jointly (for example a Gaussian copula fitted to that pair) rather than independently.
7. **Cross-check.** Compare the age structure of EHIS diabetes with the NHIFM claims age structure in Ladanyi 2023 (36.1% aged 70+, 34.1% aged 60-69 among treated T2D, pooled 2016-2020). The Hungarian population by age is needed for this and was not collected.

**Then.** Regenerate transitions with `scripts/generate_grounded_transitions.py --agents <new_agents.json>`, which re-solves the healthy baselines against the seroprevalence-anchored IHR/IFR targets, and rerun the 47-check emergent scorecard.

## 4. Verification experiments (small seeded cohorts, no Hungarian curves)

| ID | What | Target and source | Where it can fail |
|---|---|---|---|
| E1 | Analytic: implied IHR, IFR and total death HR per condition and sex, by age, from the regenerated matrices | Williamson 2020 and Henkens 2022 values in `comorbidity_hr_model_vs_literature.csv` | P1, P3 |
| E2 | Early-growth generation interval and later serial interval by variant | intrinsic 5.7-6.8 d; realised serial interval Delta 3.9, BA.1 3.3, BA.2 2.9, BA.5 2.3 (Xu 2023; Madewell 2023) | transmissibility, infectiousness profile |
| E3 | Incubation by variant, with WT at 5.0 and 6.5 | Xu 2023 | P13 |
| E4 | Household secondary attack rate with vaccinated vs unvaccinated index cases | VEI Alpha 0.75, Delta 0.22 (0.11-0.32), Omicron 0.18 (0.01-0.33); household SAR Omicron 42.7%, Alpha 36.4%, Delta 29.7% (Madewell 2022) | P8, P9 |
| E5 | BA.1 vs Delta admission ratio by age, with vaccination and prior infection matched | Nyberg 2022: <10 y 1.10, 60-69 y 0.25, 80+ 0.47; unvaccinated 0.30 | P5, P6, P7 |
| E6 | Ward, ICU and post-ICU stay ratios Omicron/Delta by age | Tobin 2023 | P10-P12 |
| E7 | Asymptomatic share by age | Wang 2023 curve | P14 |
| E8 | VE and waning curves vs half-lives and severe-disease estimates at 1, 3, 6, 9, 12, 15 months | Menegale 2023; Wright 2022; Shrotri 2022; Bavarian cohort; Bobrovitz 2023 | P16 |

Acceptance: report each against the interval in the evidence table. Do not tune to Hungarian wave curves in this round.

## 5. Sequence

1. Settle the three decisions in section 3 (flag definition, multimorbidity rule, care-home treatment).
2. Build the new population and regenerate matrices (E1 runs here, analytically).
3. Run E2-E8 on the new population with the current parameters, as a baseline.
4. Apply the priors you accept from section 2 in one commit per parameter group (comorbidity, variant severity, durations, VEI), rerunning the affected experiments each time.
5. Rerun the global sensitivity analysis on disease parameters only, using these experiment outputs as the response variables rather than deaths and hospital peaks. Log the Hungarian curves for reference.
6. Hand the Phase 2 table to the behaviour and calibration round.

## 6. Evidence gaps (not collected this round)

- Alpha vs ancestral severity (needed to split P4 correctly).
- Infectiousness of asymptomatic and presymptomatic cases, and offspring dispersion, which the first review covered but this round did not revisit.
- Age-stratified comorbidity hazard ratios beyond hypertension (only the hypertension interaction was on the page read).
- Hungarian care-home prevalence, child chronic-condition prevalence, and Hungarian population by age.
- VE by vaccine product and age (HUN-VE) beyond what is already in the calibration report.
- Reading the full PDFs: Twohig 2021 and the Bavarian study at least.
