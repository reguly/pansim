# Severity track: age, variant and comorbidity parameters for PanSim

PanSim's ancestral-strain severity is close to the literature for healthy agents aged 30–79, but three structural features distort population severity. First, the comorbidity multipliers are 3–8 times stronger than adjusted estimates and saturate in older agents. Second, P(ICU-type | hospital) does not vary with age. Third, the variant scaling for Delta (and, by implication, later Omicron) runs opposite to the evidence. The tables behind these statements are `severity_parameters.csv` (207 rows, 50 verified sources), `severity_pansim_implied.csv`, `severity_pansim_vs_literature.csv`, `severity_recommended_parameters_ages.csv`, `severity_variant_cumulative.csv` and `severity_pansim_comorbidity_ratios.csv`.

## Age-specific IHR, ICU and IFR

### What the literature says

Seroprevalence-anchored meta-analyses agree on a log-linear rise in IFR with age. They differ mainly at 80+, where the gap comes from whether care-home deaths are included. [Levin 2020](https://doi.org/10.1007/s10654-020-00698-1) report 0.75% at 55–64, 2.5% at 65–74, 8.5% at 75–84 and 28.3% at 85+ (log10 IFR% = −3.27 + 0.0524·age). [COVID-19 Forecasting Team 2022](https://doi.org/10.1016/S0140-6736%2821%2902867-1) estimate 1.00% at age 60 and 12.97% at 85. Two estimates are lower at the top of the age range: [O'Driscoll 2021](https://doi.org/10.1038/s41586-020-2918-0) give 8.29% (7.11–9.59) for 80+ with nursing-home deaths separated, and [Brazeau 2022](https://doi.org/10.1038/s43856-022-00106-7) give 5.41% at 80–84 once seroreversion is accounted for. Severity short of death rises less steeply with age than death does. [Herrera-Esposito 2022](https://doi.org/10.1186/s12879-022-07262-0) fit logistic age slopes of 0.076/yr for severe disease (hospitalisation or out-of-hospital death), 0.099/yr for critical disease and 0.133/yr for death. Their 80+ estimates are ISR 30.3% (16.4–47.7) and ICR 19.4% (9.2–34.7). Country estimates fall inside this envelope: France ([Salje 2020](https://doi.org/10.1126/science.abc3517), IHR 2.9%, ICU|hospital 19.0%, death|hospital 18.1%), community-dwelling Spain ([Pastor-Barriuso 2020](https://doi.org/10.1136/bmj.m4509), IFR 0.83%, men 80+ 11.6%) and England ([Knock 2021](https://doi.org/10.1126/scitranslmed.abg4262), IFR falling from 1.00% to 0.79% during 2020).

Hungary has three usable anchors. The H-UNCOVER survey ([Merkely 2020](https://doi.org/10.1007/s11357-020-00226-9)) found 0.68% seroprevalence (0.50–0.86%) in May 2020. Dividing the 350 deaths registered among private-household residents by the estimated 56,439 seropositive gives a crude IFR of about 0.62%. That value is derived here, not reported by the authors, and is unadjusted for test sensitivity or death lags, so it is provisional. The IHME Hungary row gives an all-age IFR of 0.835% on 15 April 2020 and 0.540% on 1 January 2021. Hospital outcomes from a Budapest centre ([Nagy 2023](https://doi.org/10.3390/tropicalmed8030153)) show in-hospital mortality of 29.3%, 25.0%, 26.4% and 27.5% in waves I–IV. Only 4.7–14.4% of inpatients reached ICU, and ICU mortality was 41.7–72.7%. Most COVID deaths therefore happened outside ICU.

### Comparison with PanSim

PanSim's `parameters_ages` come directly from [Röst 2020](https://doi.org/10.3390/v12070708) Table 3: h from Moss et al., ICU share and ICU death from ICNARC. The implied values (`severity_pansim_implied.csv`) were compared with literature curves averaged over each PanSim band (`severity_pansim_vs_literature.csv`; the 80+ band uses ages 80–89).

| band | lit IHR | PanSim IHR healthy / comorbid | lit IFR (range) | PanSim IFR healthy / comorbid | lit P(I6_h\|hosp) | PanSim healthy / comorbid max | lit P(D\|I6_h) | PanSim healthy / comorbid max |
|---|---|---|---|---|---|---|---|---|
| 30–59 | 2.5% | 2.1% / 4.9–6.1% | 0.24% (0.18–0.34) | 0.18% / 1.1–2.1% | 0.25 | 0.29 / 0.49 | 0.30 | 0.29 / 0.69 |
| 60–69 | 8.8% | 6.7% / 14.1–15.6% | 1.55% (1.45–1.69) | 1.07% / 6.1–7.8% | 0.36 | 0.28 / 0.50 | 0.48 | 0.56 / 1.00 |
| 70–79 | 17.0% | 18.0% / 31.8–34.9% | 5.0% (4.8–5.4) | 3.4% / 14.1–18.1% | 0.47 | 0.29 / 0.52 | 0.68 | 0.65 / 1.00 |
| 80+ | 30.4% | 38.0% / 56.3–60.6% | 15.5% (12.8–17.5) | 7.2% / 26.0–33.3% | 0.62 | 0.28 / 0.55 | 0.93 | 0.66 / 1.00 |

For healthy agents aged 30–79, PanSim's IHR and IFR are 0.7–1.1× and 0.67–0.74× the population-average literature curves. That is plausible, because a population average includes comorbid people. Comorbid agents, however, have IFRs 1.7–4.7× the population average. PanSim reproduces the literature population IFR only if the precondition share is about 4.5% at 30–59, 8% at 60–69, 13% at 70–79 and 37% at 80+ (break-even column). Diabetes, cardiovascular disease, CKD and COPD are far more prevalent than that among older Hungarians. Unless the synthetic population's precondition shares are this low, PanSim's population IFR for the ancestral strain at 60+ is **too high**, probably by 1.5–3×. This should be checked against the synthetic-population prevalence before calibration.

Three further discrepancies follow from the table:

1. P(I6_h | hospital) is flat at about 0.29, whereas the literature rises from about 0.13 at 15–29 to 0.62 at 80+. The literature value here is ICR/ISR, i.e. critical illness including deaths outside ICU, which matches PanSim's single death route through I6_h. PanSim is therefore too high in the young and **too low** in the old.
2. P(D | I6_h) for healthy 80+ agents is 0.66 against about 0.93 in the literature, so it is **too low**. For comorbid agents aged 60+ it saturates at 1.0, which is **too high** next to the 42–73% ICU mortality observed in Hungary.
3. Children: the asymptomatic fraction of 0.95 at 0–4 combined with h = 0.00045 gives an IHR about 40× below Herrera-Esposito's estimate. This matters for paediatric hospital load, not for deaths.

### Asymptomatic fraction and durations

The asymptomatic fraction (`parameters_ages` col1) agrees for adolescents and the elderly but is too high for 0–4. The best summary estimates of persistently asymptomatic infection are 35.1% overall, 46.7% in children and 19.7% in the elderly ([Sah 2021](https://doi.org/10.1073/pnas.2109229118)); contact studies give 19% ([Buitrago-Garcia 2022](https://doi.org/10.1371/journal.pmed.1003987)). The modelled clinical fraction is 21% at 10–19 and 69% at 70+ ([Davies 2020](https://doi.org/10.1038/s41591-020-0962-9)). Asymptomatic index cases transmit with a relative secondary attack rate of 0.32 (0.16–0.64) ([Buitrago-Garcia 2022](https://doi.org/10.1371/journal.pmed.1003987)), which suggests PanSim's I2 infectiousness of 0.75 is **high** (Röst used 0.5).

Durations: the Hungarian mean ward stay is 11.5 days and the mean ICU stay 10.4 days ([Nagy 2023](https://doi.org/10.3390/tropicalmed8030153)). The Delta-wave ICU stay (10.3 days) does not support PanSim's shortening to 8 days for Delta. Onset-to-death is 17.8 days ([Verity 2020](https://doi.org/10.1016/S1473-3099%2820%2930243-7)) against PanSim's implied 4 + 10 = 14 days.

### Recommended values and priors

`severity_recommended_parameters_ages.csv` gives population-average targets by band:

| parameter | 0–4 | 5–14 | 15–29 | 30–59 | 60–69 | 70–79 | 80+ |
|---|---|---|---|---|---|---|---|
| IHR | 0.0008 | 0.0015 | 0.0039 | 0.025 | 0.088 | 0.170 | 0.30 |
| IFR | 0.00002 | 0.00002 | 0.00012 | 0.0024 | 0.0155 | 0.050 | 0.155 |
| P(I6_h \| hosp) | 0.08 | 0.10 | 0.13 | 0.25 | 0.36 | 0.47 | 0.62 |
| P(D \| I6_h) | 0.05 | 0.07 | 0.11 | 0.30 | 0.48 | 0.68 | 0.93 |

Suggested priors are logit-normal, centred on these values, with σ taken from the Herrera-Esposito credible intervals (IHR roughly ×0.55 to ×1.7). The IFR is better treated as a calibration target than as a free parameter.

Set the healthy baseline so that the age-band population average matches the target: b = target / ((1 − p) + p·HR), where p is the band's precondition prevalence in the synthetic population and HR the comorbidity multiplier from step 3.

Two structural gaps remain. PanSim has no calendar-time improvement in survival: the global median IFR fell 33% during 2020 ([COVID-19 Forecasting Team 2022](https://doi.org/10.1016/S0140-6736%2821%2902867-1)). It also has no separate care-home severity.

## Variant intrinsic severity ratios

### What the literature says

The relative-severity studies form a consistent chain from Alpha through BA.1. After BA.1, estimates are close to 1 and are measured in highly immune populations.

- **Alpha vs WT:** hospitalisation HRs of 1.42–1.52 ([Nyberg 2021](https://doi.org/10.1136/bmj.n1412), [Bager 2021](https://doi.org/10.1016/S1473-3099%2821%2900290-5), [Fisman 2021](https://doi.org/10.1503/cmaj.211248)) and death HRs of 1.51–1.64 ([Challen 2021](https://doi.org/10.1136/bmj.n579), [Davies 2021](https://doi.org/10.1038/s41586-021-03426-1)).
- **Delta vs Alpha:** hospitalisation risk roughly doubled, HR 2.32 (1.29–4.16) in unvaccinated people ([Twohig 2022](https://doi.org/10.1016/S1473-3099%2821%2900475-8)) and 1.85 ([Sheikh 2021](https://doi.org/10.1016/S0140-6736%2821%2901358-1)). Delta vs WT directly: OR 2.08 for hospitalisation, 3.35 for ICU and 2.33 for death ([Fisman 2021](https://doi.org/10.1503/cmaj.211248)).
- **BA.1 vs Delta:** the six-country WHO/ECDC protocol gives HR 0.41 for hospital admission, 0.12 for ICU and 0.31 for death ([Nyberg 2023](https://doi.org/10.2807/1560-7917.ES.2023.28.36.2300048)). English national data agree: 0.41 and 0.31 ([Nyberg 2022](https://doi.org/10.1016/S0140-6736%2822%2900462-7)). Among unvaccinated people the reduction is larger: 0.40 for hospitalisation and 0.14 for death ([Lewnard 2022](https://doi.org/10.1038/s41591-022-01887-z)); RR 0.57 ([Bager 2022](https://doi.org/10.1016/S1473-3099%2822%2900154-2)).
- **BA.2 vs BA.1:** similar or slightly lower, HR 0.88 for hospitalisation and 0.80 for death ([Webster 2022](https://doi.org/10.1038/s41467-022-33740-9)).
- **BA.5 vs BA.2:** modestly higher, aHR 1.21 ([Robertson 2023](https://doi.org/10.1016/j.lanepe.2023.100638)), aOR 1.69 ([Hansen 2023](https://doi.org/10.1016/S1473-3099%2822%2900595-3)); BA.4/5 vs BA.1 aOR 1.24 ([Wolter 2022c](https://doi.org/10.1038/s41467-022-33614-0)).
- **XBB.1.5 vs BQ.1:** OR 0.88 for admission ([Kirsebom 2023](https://doi.org/10.1016/j.lanepe.2023.100755)).
- **JN.1:** OR 1.07 vs other variants for hospitalisation ([Moustsen-Helms 2024](https://doi.org/10.1016/S1473-3099%2824%2900220-2)); ICU-or-death among hospitalised OR 0.58 vs XBB ([Quinot 2024](https://doi.org/10.1016/j.lanepe.2024.100975)) and ICU aOR 0.80 ([Ma 2024](https://doi.org/10.1093/cid/ciae405)).

Hungarian evidence is limited to hospital cohorts. In-hospital mortality was flat across the WT, Alpha and Delta waves (25–29%), while ICU mortality peaked in the Alpha wave at 72.7% ([Nagy 2023](https://doi.org/10.3390/tropicalmed8030153)). A booster lowered in-hospital mortality during the Delta wave (OR 0.31, 0.13–0.72) ([Horvath 2024](https://doi.org/10.1007/s11357-023-00931-1)).

### Cumulative severity relative to WT (`severity_variant_cumulative.csv`)

Chaining geometric means of the step ratios gives hospitalisation severity relative to WT of:

- Alpha 1.49;
- Delta 3.08 by the chain or 2.08 by the direct estimate;
- BA.1 1.26 or 0.85;
- BA.2 1.16 or 0.78;
- BA.5 1.65 or 1.12;
- XBB 1.58 or 1.06;
- JN.1 1.66 or 1.12.

PanSim's study `diseaseProgressionScaling` relative to WT is 1.10 (Alpha), 0.87 (Delta), 0.77 (BA.1), 0.61 (BA.2), 0.49 (BA.5) and 0.48 (later Omicron).

Alpha is close but **too low**. Delta is **too low by 2.4–3.6×** and is below WT, contradicting every Delta study retrieved. The Omicron slots are lower than the intrinsic chain by 1.1–1.6× (BA.1), 1.3–1.9× (BA.2), 2.3–3.3× (BA.5) and 2.2–3.5× (later Omicron). That is only defensible if the scaling is meant to absorb effects PanSim does not otherwise model: immunity acting on severity (VE stops at hospitalisation), antivirals, and changes in case and admission definitions.

If the scaling multiplies k separate bad transitions rather than one, the per-step target is ratio^(1/k). A Delta value below 1 remains inconsistent either way.

For `diseaseProgressionDeathScaling` the comparison is the death-only multiplier, i.e. the death ratio divided by the hospitalisation ratio: 1.07 for Alpha, 1.12 for Delta and 0.39–0.85 for BA.1. The default values of 1.03 (Alpha) and 0.6 (BA.1/BA.2) **agree**; Delta at 1.3 is **slightly high**.

ICU severity changes are **structurally missing**: BA.1 vs Delta ICU HR 0.12 against hospitalisation HR 0.41 implies P(ICU | hosp) about 0.3× that of Delta. The asymptomatic fraction should also vary by variant: Omicron 32.4% ([Shang 2022](https://doi.org/10.3390/vaccines10071049)) vs Delta 8.4% ([Yu 2022](https://doi.org/10.1002/jmv.28066)).

### Recommended priors

These are lognormal priors relative to WT for a single-step interpretation of the scaling:

| strain | median | 95% range |
|---|---|---|
| Alpha | 1.5 | 1.35–1.65 |
| Delta | 2.5 | 2.0–3.2 |
| BA.1 | 1.0 | 0.7–1.4 |
| BA.2 | 0.92 × BA.1 | — |
| BA.5 | 1.25 × BA.2 | 1.0–1.7× |
| XBB/JN.1 | 1.0 × BA.5 | 0.85–1.2× |

Death-only multiplier: Alpha 1.07, Delta 1.12, BA.1/BA.2 0.6 (0.4–0.85).

If PanSim keeps the calibrated "effective" values instead, document them as effective rather than intrinsic, and add explicit immunity effects on progression after hospitalisation.

### Caveats

Even "unvaccinated" comparisons in 2021–22 include people with prior infection, so the intrinsic Omicron ratios are probably biased downward. Multiplying ratios along the chain compounds error, which is why the chain and direct Delta estimates differ by 1.5×. Results based on SGTF and calendar-time proxies (South Africa) carry misclassification. No Hungary-specific variant hazard ratios were found.

## Comorbidity, sex and frailty modifiers

### What the literature says

After adjustment for age and other conditions, the relative risks of the four PanSim preconditions are modest:

- **Diabetes:** HR 1.31–1.95 for COVID death in the population, depending on HbA1c ([Williamson 2020](https://doi.org/10.1038/s41586-020-2521-4)); 1.64 for hospitalisation and 1.75 for in-hospital death ([Semenzato 2021](https://doi.org/10.1016/j.lanepe.2021.100158)).
- **Cardiovascular disease:** chronic heart disease HR 1.17; heart failure 1.44 for hospitalisation and 1.54 for death; coronary disease about 1.15.
- **CKD:** eGFR 30–60 HR 1.33 and eGFR < 30 HR 2.52, but dialysis 4.65 and kidney transplant 7.09.
- **Chronic respiratory disease:** HR 1.48–1.63.

Among people already hospitalised, comorbidities add little. Death aRRs are 1.14–1.26 and ICU aRRs 1.03–1.16 ([Kompaniyets 2021](https://doi.org/10.5888/pcd18.210123)); pooled in-hospital death ORs are 1.52–1.83 ([Dessie 2021](https://doi.org/10.1186/s12879-021-06536-3)).

Male sex roughly doubles in-hospital death in the population: HR 2.08 ([Semenzato 2021](https://doi.org/10.1016/j.lanepe.2021.100158)), 1.59 for population death ([Williamson 2020](https://doi.org/10.1038/s41586-020-2521-4)). Among hospitalised patients, men have RR 1.61 for ICU and 1.47 for death ([Salje 2020](https://doi.org/10.1126/science.abc3517)); for ICU among confirmed cases, OR 2.84 ([Peckham 2020](https://doi.org/10.1038/s41467-020-19741-6)).

Several larger risk factors fall outside PanSim's four classes:

- obesity class III (HR 1.92), plus a linear BMI effect on ICU admission (HR 1.10 per kg/m²; [Gao 2021](https://doi.org/10.1016/S2213-8587%2821%2900089-9));
- haematological cancer (2.80), organ transplant (3.53), other immunosuppression (2.21) and stroke/dementia (2.16);
- care-home residence: IFR 23.3% vs 7.9% for community-dwelling elderly ([Knock 2021](https://doi.org/10.1126/scitranslmed.abg4262)); HR 4.1 after vaccination ([Hippisley-Cox 2021](https://doi.org/10.1136/bmj.n2244));
- multimorbidity: death aRR 3.82 for more than 10 conditions ([Kompaniyets 2021](https://doi.org/10.5888/pcd18.210123)).

### Assessment of the PanSim approach

PanSim takes the cube root of crude CFR ratios (0.0412, 0.0637, 0.0784 and 0.0862 against 0.0064 for healthy agents). This gives per-step multipliers of 1.86, 2.15, 2.31 and 2.38, applied at three steps: I1→symptomatic, I3→I6_h and I6_h→D1. The implied comorbid/healthy IFR ratio is 6.4–13.5 at ages below 60 and falls to 3.6–4.6 at 80+ only because probabilities saturate (`severity_pansim_comorbidity_ratios.csv`).

The crude CFR ratios are confounded by age, so the effect is **3–8× too strong** compared with adjusted HRs of 1.2–2.5. Saturation adds two implausible features: every comorbid agent aged 60+ is symptomatic, and every comorbid ICU-type agent aged 60+ dies. Asymptomatic infection still occurs in comorbid people, though less often ([Sah 2021](https://doi.org/10.1073/pnas.2109229118)), and Hungarian ICU mortality was 42–73%.

### Proposed parameterisation

1. Apply age-adjusted HRs once, on the odds scale, to the hospitalisation step (I3→I5_h + I6_h):

   | condition | HR (hospitalisation) | prior range |
   |---|---|---|
   | diabetes | 1.6 | 1.3–2.0 |
   | cardiovascular | 1.3 | 1.14–1.5 |
   | CKD without dialysis | 1.35 | 1.2–1.6 |
   | COPD/chronic respiratory | 1.55 | 1.4–1.7 |

   Use lognormal priors. Odds-scale application, p' = HR·p / (1 − p + HR·p), avoids saturation.
2. Apply a small multiplier to death given hospitalisation, 1.2 (1.1–1.5), at either I3→I6_h or I6_h→D1, not both.
3. Leave P(symptomatic) unchanged, or apply at most ×1.1.
4. Re-derive the healthy baseline so that the age-band average matches the step 1 targets.
5. Activate the existing sex scaling in `parameters.json`, which is currently neutral at 1: male ×1.3 for hospitalisation, ×1.5 for ICU or death given hospitalisation.
6. Gaps to fill: an obesity/BMI covariate, an immunosuppression class (which also lowers VE), dialysis/transplant as distinct from CKD, care-home residence and dementia/frailty, and multimorbidity counts.

### Caveats

Population HRs (Williamson, Semenzato) combine exposure with severity. Shielding during the first wave lowered exposure for high-risk groups, so these HRs may understate per-infection severity. Mutual adjustment between correlated comorbidities shrinks each individual HR. The hospitalised-cohort estimates (Kompaniyets, Dessie) are conditioned on admission and carry collider bias. The post-vaccination HRs ([Hippisley-Cox 2021](https://doi.org/10.1136/bmj.n2244)) suggest the relative effects persist after vaccination.
