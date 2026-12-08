# COVID-19 disease and infection parameters across variants: literature review mapped to PanSim

AURORAI WP4 (PPKE). Prepared December 2026.

## Summary

This review collects literature estimates for the disease, transmission, severity and immunity parameters an agent-based COVID-19 model needs. It covers the ancestral (WT) strain through Alpha, Delta, Omicron BA.1/BA.2/BA.5, XBB and JN.1. Each estimate is mapped onto the parameters PanSim (github.com/reguly/pansim) currently uses, and parameters PanSim lacks are listed as gaps. The harmonised library has 761 rows from 214 CrossRef-verified references ([covid_parameter_library.csv](data/covid_parameter_library.csv), [covid_parameter_references.csv](data/covid_parameter_references.csv)). The PanSim-ready recommendations are in [pansim_parameter_recommendations.csv](data/pansim_parameter_recommendations.csv): 100 rows, each with the current value, the recommended central value and range, a suggested prior, and a verdict.

Main findings:

1. **Timing.** PanSim's single set of durations fits WT and Alpha but not Omicron. Incubation (E+I1 = 5 d) is about 1.4 d too long for BA.1 (literature 3.6 d). Ward stay (10 d) is too long for Omicron (about 5.5-6 d). Durations do not vary with age, although ward stay roughly doubles from middle age to 80+. The 20-day maximum stay removes the long-stay tail that drives bed occupancy.
2. **Asymptomatic infection.** Asymptomatic agents are too infectious: the I2 weight is 0.75, while the pooled relative attack rate is 0.32 (0.16-0.64). The asymptomatic share in young children is too high (0.95 at 0-4, against about 0.47 in children overall).
3. **Variant transmissibility.** PanSim's Hungarian multipliers match intrinsic estimates up to Delta. For BA.2 and BA.5 they are 1.8-2.3× the intrinsic literature values (4.41 and 6.94 vs WT, against 2.5 and 3.0). These fitted values are most likely absorbing immune escape that PanSim cannot represent, because all Omicron lineages share one antigenic class.
4. **Variant severity.** Delta's progression scaling is set below WT (0.87× WT). This contradicts every Delta study retrieved, which put hospitalisation risk at about 2-2.5× WT. The Omicron slots sit below the intrinsic severity chain, which is defensible only if the scaling is documented as an effective parameter that absorbs unmodelled immunity effects.
5. **Age severity.** For healthy agents aged 30-79, the age-severity matrices reproduce seroprevalence-anchored IHR and IFR well. In children, IHR is 17-39× too low.
6. **Comorbidity.** Comorbidity effects are 3-8× too strong. They are cube roots of crude, age-confounded CFR ratios applied at three steps, and they saturate, so every comorbid agent aged 60+ is symptomatic and every comorbid ICU-type agent aged 60+ dies. Comorbid agents' IFR reaches up to 8.6× the population average.
7. **Initial immunity.** Initial vaccine and infection protection levels mostly agree with the literature for mRNA vaccines. Hungary's Sinopharm and Janssen recipients and its 65+ population had markedly lower protection, which a single vaccine vector cannot represent.
8. **Waning.** Waning of vaccine protection against symptomatic Omicron matches. For prior infection against Omicron, waning is too slow for reinfection and too fast for severe disease. The linear form drives protection to zero instead of to the plateau seen for severe outcomes.
9. **Missing mechanisms.** Five mechanisms have consistent empirical support and are absent from PanSim:
   - reduced infectiousness of breakthrough and reinfection cases;
   - age-dependent susceptibility;
   - individual-level overdispersion;
   - graded cross-protection among Omicron lineages;
   - vaccine protection acting beyond hospitalisation (death given admission).

## Scope, method and limits

Four literature tracks ran in parallel: natural history, transmission, severity and immunity. Each followed a common protocol. Systematic reviews, large European cohorts and Hungarian studies were preferred. Every value had to come from a paper actually retrieved in the session, with its location in the paper recorded, and every DOI was checked against CrossRef. Each track has its own notes file with the full argument:

- [natural_history_notes.md](track_notes/natural_history_notes.md)
- [transmission_notes.md](track_notes/transmission_notes.md)
- [severity_notes.md](track_notes/severity_notes.md)
- [immunity_notes.md](track_notes/immunity_notes.md)

The PanSim side comes from reading the repository: [pansim_disease_parameter_inventory.csv](data/pansim_disease_parameter_inventory.csv) and [pansim_transition_matrices_long.csv](data/pansim_transition_matrices_long.csv).

Limits that apply throughout:

- **Abstract-only sources.** Of the 214 references, 138 were read at abstract level only, because no open full text was available. Their values are abstract-reported numbers.
- **Preprints.** 40 rows come from preprint versions of papers later published elsewhere, and are flagged `provisional_flag = preprint`.
- **Derived values.** 47 rows were derived in this review rather than reported by the authors: chained variant ratios, linear waning rates from interval midpoints, crude Hungarian IFR, and band averages. They are flagged `derived`. Chained ratios cross populations and are bounds, not confidence intervals. Waning rates whose last interval is open-ended are upper bounds.
- **Missing PanSim source.** The public PanSim repository ships headers only. The `src/*.cpp` files that implement the duration distribution (`LengthOfState::calculateModifiedP`) and the use of `diseaseProgressionScaling` are absent, so two points were not verified against source: the exact duration distribution (described as truncated geometric) and how many transitions the variant severity scaling multiplies.
- **Missing extractions.** Several items were not extracted:
  - HUN-VE 2 and 3 infection VE by time interval (reported only in figures or supplements);
  - Davies 2020 clinical fraction for the intermediate age bands;
  - QCovid and Salje supplementary tables;
  - incubation and serial intervals for XBB and JN.1 (none published that we found).
- **No Hungarian transmission parameters.** No Hungary-specific estimates of R0, variant advantage, asymptomatic fraction or overdispersion were found.

## 1. Natural history and timing

The literature is consistent on direction: every interval shortened from WT to Omicron. The best European anchors are listed below.

- **Incubation.** French single-exposure (ComCor) means are 4.6 (historical), 5.0 (Alpha), 4.4 (Delta) and 3.6 d (BA.1). Pooled means are 6.5, 4.9, 4.6, 3.5, 4.1 (BA.2) and 3.8 d (BA.5).
- **Serial interval.** German household gamma fits give 4.80 (WT), 4.50 (Alpha), 4.19 (Delta) and 3.61 d (Omicron), with shape about 2.
- **Ward stay.** Pre-Omicron means are 8-12 d, including a Hungarian mean of 12.3 d (median 9 d). Omicron stays are 5-8 d. Age ratios relative to middle age are about 0.6 (young adults), 1.5 (60-69) and 2.0 (80+).
- **ICU stay.** Pre-Omicron medians were 7 d (outside China) to 13 d (England). Omicron stays were 5-5.7 d.
- **Admission to death.** The distribution is gamma with shape 1.0-1.5 and a mean of about 10 d. It is shorter in the very old and at peak bed pressure.

| PanSim state | Current | Recommended (by strain) | Verdict |
|---|---|---|---|
| E+I1 (incubation) | 2+3 = 5 d | WT/Alpha 5.0; Delta 4.5; BA.1 3.6; BA.2 3.9; BA.5 and later 3.5 | too long from Delta onward |
| I1 (presymptomatic) | 3 d | 2.5 pre-Omicron; 2.0 Omicron | slightly long; calibrate to presymptomatic transmission share 0.45-0.55 |
| I2 (asymptomatic) | 4 d | 3.5 d | agree |
| I3/I4 | 4 d, max 13 | 4.5-5 d, max about 9-10 | agree; one duration serves as both infectious period and onset-to-admission |
| I5_h (ward) | 10 d (Delta 8), max 20 | 9 WT/Alpha; 8 Delta; 6 BA.1/BA.2; 5.5 BA.5+; age multiplier 0.6/1/1.5/1.8/2.0; max ≥ 60 | too long for Omicron; truncation too tight; age gradient missing |
| I6_h | 10 d, shared by death and survival | death 10 d; survivor ICU 11 d (Omicron 5.5) | separate the two pathways |
| R_h | 14 d | about 8 d (so that I6_h + R_h ≈ 16-25 d) | plausible, weakly constrained |

The Delta ward stay is disputed between tracks. The natural-history track accepts PanSim's 8 d, while the Hungarian Delta-wave ICU stay of 10.3 d (Nagy 2023) does not support shortening it.

Shape matters as much as the mean. Incubation is lognormal-like, with an interior mode near 3-4 d and a CV of 0.37-0.49. The sum of two truncated geometric durations has its mode at the minimum. A discrete gamma (Erlang-chain) latent period with shape 2-3 would fit better. Serial and generation intervals observed under isolation are emergent outputs in PanSim, so they should be calibration targets, not inputs.

## 2. Transmission

![Variant transmissibility and severity multipliers in PanSim's Hungarian runs against literature priors (median and 95% range, relative to WT). Literature priors come from the transmission and severity tracks. The BA.2 and BA.5 severity ranges are propagated in this review from the per-step ratios (BA.2 = 0.92 × BA.1; BA.5 = 1.25 × BA.2, step range 1.0-1.7).](figures/fig_variant_multipliers_pansim_vs_literature.png)

- **R0 (WT).** European pre-lockdown R0 was 2.2 (1.9-2.6) across 15 countries, and global pooled values are 2.8-3.3. Calibrate `infectionCoefficient` so that the emergent naive R0 without NPIs has median 2.5 (2.0-3.3). Keep `infectiousnessMultiplier[WT]` at about 1.
- **Variant multipliers.** Intrinsic priors relative to WT are Alpha 1.5 (1.3-1.9), Delta 1.9 (1.5-2.2), BA.1 2.0 (1.7-2.3), BA.2 2.5 (2.2-3.1) and BA.5 3.0 (2.6-4.2). Danish household data separate the components most cleanly: unvaccinated contacts were only 1.10× as likely to be infected by Omicron as by Delta, against odds ratios of 2.38 and 3.20 for vaccinated and boosted contacts. PanSim's multipliers of 4.41 (BA.2) and 6.94 (BA.5) are therefore effective values. Lower them only together with splitting the Omicron antigenic class and making durations strain-specific.
- **Asymptomatic share** (`parameters_ages` col1; Beta priors, mean and 95% range):

  | Age band | Prior mean (95% range) | Current PanSim |
  |---|---|---|
  | 0-4, 5-14 | 0.6 (0.4-0.8) | 0.95, 0.8 |
  | 15-29 | 0.5 (0.3-0.7) | 0.7 |
  | 30-59 | 0.4 (0.25-0.6) | 0.5 |
  | 60-69 | 0.3 (0.15-0.45) | 0.4 |
  | 70-79 | 0.25 (0.12-0.4) | 0.3 |
  | 80+ | 0.2 (0.1-0.35) | 0.2 |

  Omicron raises the share: 32% asymptomatic against 8% for Delta. That requires a per-strain branch probability, which PanSim lacks.
- **State infectiousness weights.** For I2 we recommend 0.45 (0.2-0.75). This reconciles the natural-history track's 0.4 and the transmission track's 0.5 against the pooled 0.32. Keep I1 at 1.0 and the hospitalised states (I5_h, I6_h) at 0.1. Infectiousness peaks around symptom onset and falls by days 5-7. Splitting I3/I4 into early (1.0) and late (about 0.3) sub-states would capture this.
- **Age susceptibility (gap).** Susceptibility ×0.5 (0.35-0.75) for ages 0-14 relative to adults (Viner, Dattner, Davies). Children's infectiousness ×0.8 (0.5-1.0), or about 1 if the I2 weight is lowered.
- **Overdispersion (gap).** Negative-binomial k is below 1 in 93% of 28 studies. We recommend a per-agent gamma-distributed infectiousness multiplier with mean 1 and shape k ≈ 0.3 (0.1-0.6).
- **Seasonality.** We evaluated PanSim's `seasonalityMultiplier` from source ([pansim_seasonality_curve.csv](data/pansim_seasonality_curve.csv)). With c0 = 3.08 the cosine is so steep that the truncation floor of 0.5 sets the amplitude. In 2021 the multiplier was 1 from late September to mid-March, reached the 0.5 floor on 4 May, stayed there until 3 August, and returned to 1 on 21 September. The June-August mean is 0.569. The literature estimate for Europe is a 42% (24.7-53.4%) winter-to-summer reduction, i.e. a summer/winter ratio of 0.58 (0.47-0.75). PanSim's 0.5 is therefore at the upper end of the range but acceptable. The literature form is a smooth sinusoid peaking near 1 January, whereas PanSim uses a flat winter plateau.

## 3. Severity

![Age-specific infection-hospitalisation and infection-fatality ratios implied by PanSim's ancestral-strain matrices (healthy agents; range across the four preconditions) against seroprevalence-anchored literature targets with ranges. Literature targets: Levin 2020, O'Driscoll 2021, Brazeau 2022, Herrera-Esposito 2022 and the COVID-19 Forecasting Team 2022, averaged over single years within each band (80+ uses ages 80-89). PanSim values are computed from the transition probabilities before any variant scaling.](figures/fig_severity_by_age_pansim_vs_literature.png)

- **Age.** For healthy agents aged 30-79, PanSim's implied IHR is 0.77-1.06× the literature and its IFR 0.67-0.74× ([pansim_implied_severity.csv](data/pansim_implied_severity.csv)). That is the expected relationship, because a population average also includes comorbid people.

  | Age band | IHR target | IFR target |
  |---|---|---|
  | 0-4 | 0.0008 | 0.00002 |
  | 5-14 | 0.0015 | 0.00002 |
  | 15-29 | 0.0039 | 0.00012 |
  | 30-59 | 0.025 | 0.0024 |
  | 60-69 | 0.088 | 0.0155 |
  | 70-79 | 0.170 | 0.050 |
  | 80+ | 0.30 | 0.155 |

  Two further mismatches:
  - P(ICU-type | hospital) is flat in PanSim at about 0.29. In the literature it rises from 0.08 at 0-4 to 0.62 at 80+.
  - P(death | ICU-type) for healthy agents aged 80+ is 0.66 against about 0.93 in the literature.

  Hungarian anchors: a crude IFR of about 0.62% from H-UNCOVER (derived), IHME Hungary IFR 0.835% (April 2020) and 0.540% (January 2021), and Budapest in-hospital mortality of 25-29% across waves I-IV with most deaths outside ICU.
- **Healthy-agent baseline.** Set the healthy baseline so the band average hits the target: b = target / ((1 − p) + p·HR), where p is the precondition prevalence in the synthetic population. The literature population IFR is reproduced only if the comorbid share is about 4.5% (30-59), 8% (60-69), 13% (70-79) and 37% (80+). Real Hungarian prevalences are higher, so PanSim's population IFR at 60+ is probably too high by 1.5-3×. Check this against the synthetic population before calibrating.
- **Comorbidity.** Replace the cube-root scheme with age-adjusted hazard ratios, applied once on the odds scale at the hospitalisation step, p′ = HR·p / (1 − p + HR·p). Recommended HRs: diabetes 1.6 (1.3-2.0), cardiovascular disease 1.3 (1.14-1.5), CKD without dialysis 1.35 (1.2-1.6), COPD 1.55 (1.4-1.7). Add death given hospitalisation ×1.2 (1.1-1.5) at one step only. Activate the existing neutral sex scaling: male ×1.3 for hospitalisation and ×1.5 for ICU or death given hospitalisation. Candidate new classes: obesity class III (HR 1.92), haematological cancer 2.80, transplant 3.53, immunosuppression 2.21, dementia, care-home residence (IFR 23% vs 8%), and dialysis as a class separate from CKD (HR 4.65).
- **Variants.** Hospitalisation severity priors relative to WT, single-step interpretation:

  | Strain | Prior |
  |---|---|
  | Alpha | 1.5 (1.35-1.65) |
  | Delta | 2.5 (2.0-3.2) |
  | BA.1 | 1.0 (0.7-1.4) |
  | BA.2 | 0.92 × BA.1 |
  | BA.5 | 1.25 × BA.2 |
  | XBB/JN.1 | 1.0 × BA.5 |

  Death-only multipliers: Alpha 1.07, Delta 1.12, BA.1/BA.2 0.6. PanSim's defaults of 1.03 for Alpha and 0.6 for BA.1/BA.2 agree; its 1.3 for Delta is slightly high. Omicron also reduced ICU use relative to hospital admission: the ICU hazard ratio was 0.12 against 0.41 for admission, i.e. about 0.3× P(ICU | hospital). PanSim has no parameter for this.

## 4. Immunity

![Waning against Omicron: PanSim's linear defaults against literature points. (a) Vaccine protection against symptomatic BA.1 (Andrews 2022, BNT162b2; open markers are open-ended intervals plotted at their lower bound). (b) Protection from prior infection against Omicron reinfection and severe disease (Bobrovitz 2023 meta-regression, 3 and 12 months; the 3-month values are from the preprint version).](figures/fig_waning_omicron_pansim_vs_literature.png)

- **Initial VE** (2-4 weeks after the last dose). PanSim's `protection*` defaults mostly agree. Recommended values:
  - 2 doses, same antigenic class: infection 0.80 (0.65-0.90), symptomatic 0.85, hospitalisation 0.92.
  - 2 doses, different class: infection 0.40, symptomatic 0.65, hospitalisation 0.80. PanSim's 0.90 for hospitalisation is slightly high.
  - 3 doses, different class: infection 0.65, symptomatic 0.68, hospitalisation 0.90.

  Hungarian evidence by product from HUN-VE 1 (Alpha period), 2-dose VE against infection: BNT162b2 0.833, mRNA-1273 0.887, Sputnik V 0.857, ChAdOx1 0.715, Sinopharm 0.687 (dose-weighted mix 0.797, derived). In the Delta period, VE against hospitalisation in people aged 65+ was 0.457 for Sinopharm and 0.264 for Janssen. HUN-VE 2 (Omicron): risk of death RR 0.60 after the primary series and 0.18 after a booster.
- **Waning** (absolute VE lost per week, linear form).

  | Endpoint | Pre-Omicron | Omicron | Source |
  |---|---|---|---|
  | Infection | 0.0097 | 0.0123 | Feikin 2022; Higdon 2022 |
  | Symptomatic disease | 0.0115 | 0.0219 | Feikin 2022; Higdon 2022 |
  | Severe disease | 0.0046 | 0.0005 | Feikin 2022; Higdon 2022 |

  Exponential half-lives against symptomatic disease are 87 d for Omicron and 316 d for Delta (Menegale 2023). Changes to PanSim's defaults:
  - Raise Omicron-class infection waning after prior infection from 0.006 to about 0.010/wk; after inf + 2 doses to 0.007; after inf + 3 doses to 0.012.
  - Lower severe-disease waning after prior infection (different class) to about 0.002/wk; after 2 doses (different class) to about 0.002/wk.
  - Raise 3-dose hospitalisation waning (different class) to about 0.006/wk.

  Severe-disease protection plateaus at about 0.5 in people aged 65+, so the form should be VE(t) = floor + (VE0 − floor)·exp(−k·t). At minimum, clamp the linear form at a floor.
- **Infection and hybrid immunity.** Prior infection protects 0.80-0.86 against pre-Omicron reinfection, and 0.65 at 3 months falling to 0.25 at 12 months against Omicron. Severe-disease protection is 0.83 at 3 months and 0.75 at 12 months. Hybrid immunity gives 0.69 at 3 months and 0.42 at 12 months against Omicron reinfection, and 0.95-0.97 against hospitalisation. Cross-protection within Omicron is graded (empirical reinfection protection levels; note that in PanSim's `--crossProtectionMatrix`, entries act as antigenic similarity interpolation weights in `[0, 1]` between each tier's `different` and `similar` endpoints, calibrated in `grounded_disease_args.json` to reproduce these empirical levels):
  - BA.1 → BA.2: 0.94;
  - BA.1/BA.2 → BA.4/5: 0.80;
  - pre-Omicron → BA.4/5: 0.28;
  - JN.1 era, any prior infection: 0.02 overall, 0.82 only within 3-6 months.

  PanSim's hard-coded constant 0.95 same-strain protection and its single Omicron class cannot reproduce the BA.5, XBB and JN.1 waves.
- **Breakthrough infectiousness (gap).** Multiply an infected agent's infectiousness by (1 − VEI). Recommended VEI: pre-Omicron vaccine 0.45-0.5 (0.2-0.75); Omicron after vaccination or prior infection 0.20 (0.05-0.35); Omicron hybrid 0.40 (0.20-0.55). Let VEI wane on the timescale of protection against infection. No estimate exists for Sinopharm or Sputnik V breakthroughs.

## 5. Structural changes, in suggested priority

1. **Comorbidity effects.** Replace the cube-root scheme with adjusted HRs applied once on the odds scale. This removes the saturation, and the healthy baseline must then be re-derived against population-average targets. It changes IFR at 60+ by about 1.5-3× and is a data-only change to the `generate_transition.m` inputs.
2. **Breakthrough infectiousness.** Add the (1 − VEI) factor in `immunization.h`/`dynamicPPState`, the same place susceptibility is set.
3. **Omicron antigenic classes.** Split the Omicron class into BA.1/BA.2 | BA.4/5-BQ.1 | XBB/JN.1, or use a cross-protection matrix. Make same-strain protection wane. Refit the Omicron `infectiousnessMultiplier` toward the intrinsic priors.
4. **Strain- and age-specific durations.** The `avgLength` vectors already have per-strain slots, but only 5 are filled while the Hungarian runs use 7 strains, which should be checked. Add age-specific ward stay via the per-age transition files. Raise `maxlength` for hospital states to 60 or more.
5. **Age susceptibility and per-strain asymptomatic share.** Add age-dependent susceptibility and a per-strain asymptomatic branch probability.
6. **Immunity details.** Make VE product-specific (at least mRNA / vector / inactivated / Janssen), and add a VE effect on death given hospitalisation (Hungarian RRR 0.50). Waning should go to a floor, not to zero. Add a renewable seasonal-dose state.
7. **Overdispersion.** Draw a per-agent infectiousness multiplier from a gamma distribution, and check the offspring-distribution k.
8. **Hospital pathways.** Separate ICU survivor and death durations, add a hospital-to-ICU delay of about 2 d, and represent the Omicron-era drop in P(ICU | hospital).

## 6. Fix or fit: guidance for Bayesian calibration

- **Fix from the literature, with narrow priors:** incubation, latent and presymptomatic durations per strain; length of stay per strain and age; asymptomatic share by age; age susceptibility; initial VE and waning rates; comorbidity HRs. These are measured directly with good precision.
- **Fit, with the priors above:** `infectionCoefficient` (via R0), the variant transmissibility and severity multipliers (intrinsic priors, so that the posterior shows how much escape they absorb), the I2 infectiousness weight, the seasonal floor, VEI, and the effective severity scaling for Omicron.
- **Use as emergent calibration targets, not inputs:**
  - serial intervals (German household gamma means);
  - household secondary attack rates by variant (pre-VOC 0.155, Alpha 0.364, Delta 0.297, Omicron 0.427);
  - the presymptomatic share of transmission (0.45-0.55);
  - population IHR and IFR by age;
  - the Hungarian hospital and ventilated-patient series.

## Deliverables

- [covid_parameter_library.csv](data/covid_parameter_library.csv): harmonised long table, 761 rows, 28 columns (shared 26-column schema plus `also_in_track` and `provisional_flag`).
- [pansim_parameter_recommendations.csv](data/pansim_parameter_recommendations.csv): PanSim parameter, location, strain or stratum, current value, recommendation, range, prior, verdict, evidence basis.
- [covid_parameter_references.csv](data/covid_parameter_references.csv): 214 verified references, with the tracks using each and its row count.
- [pansim_implied_severity.csv](data/pansim_implied_severity.csv) and [pansim_seasonality_curve.csv](data/pansim_seasonality_curve.csv): quantities computed from PanSim's own files and code.
- Track tables:
  - [natural_history_parameters.csv](data/natural_history_parameters.csv)
  - [transmission_parameters.csv](data/transmission_parameters.csv)
  - [severity_parameters.csv](data/severity_parameters.csv)
  - [immunity_parameters.csv](data/immunity_parameters.csv)
- Severity working tables:
  - [severity_pansim_vs_literature.csv](data/severity_pansim_vs_literature.csv)
  - [severity_recommended_parameters_ages.csv](data/severity_recommended_parameters_ages.csv)
  - [severity_variant_cumulative.csv](data/severity_variant_cumulative.csv)
  - [severity_pansim_comorbidity_ratios.csv](data/severity_pansim_comorbidity_ratios.csv)

Questions for the PanSim authors:

1. Confirm the duration distribution and how `diseaseProgressionScaling` and `diseaseProgressionDeathScaling` are applied (the `.cpp` sources are not public).
2. Confirm whether R's `avgLength` of 21 d (the generator script says 365) is intended.
3. Confirm how the 5-slot `avgLength` vectors map to the 7 strains in the Hungarian runs.
