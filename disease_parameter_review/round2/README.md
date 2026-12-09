# COVID disease-mechanism round 2: evidence and next steps

Start with `NEXT_STEPS.md`.

| File | Content |
|---|---|
| `NEXT_STEPS.md` | corrections to the earlier review, proposed parameter priors, population update spec, verification experiments, sequence, gaps |
| `data/literature_evidence_round2.csv` | 113 evidence rows: parameter, variant, stratum, value and interval, source key, read depth, caveat, current PanSim value, suggested action |
| `data/references_round2.csv` | 23 sources with DOIs and read depth |
| `data/comorbidity_hr_model_vs_literature.csv` | model vs Williamson 2020 and Henkens 2022, with proposed priors |
| `data/hu_ehis_chronic_prevalence_by_age_sex.csv` | Hungary EHIS 2014 and 2019, native age bands, by sex, from the project's `health_harmonized_long.csv.gz` |
| `data/hu_comorbidity_targets_pansim_age_bands.csv` | same data mapped to PanSim age bands (area-weighted; method in each row) |
| `data/phase2_targets_and_intervals.csv` | wave, mortality, -k, seasonality and vaccine-mix targets deferred to Phase 2, with the ranges quoted in the calibration report |

Caveats: EHIS is self-reported and covers community-dwelling adults only. DOIs come from the papers' own pages; Crossref could not be reached, so title/author match and retraction status were not independently checked.
