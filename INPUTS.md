# Inputs And Configuration

## Overview

PanSim takes input from three layers:

1. command-line options
2. structured JSON input files
3. a few plain-text schedule files referenced by options

At startup, [DataProvider](include/IO/dataProviders/dataProvider.h) reads the configured files and optionally synthesizes random agents, locations, or states in [dataProvider.cpp](src/IO/dataProviders/dataProvider.cpp#L184).

## Startup Loading Order

The startup path is:

1. parse CLI options in [programOptions.cpp](src/runtime/programOptions.cpp#L7)
2. add simulation/policy/module-specific options from:
   - [simulation.h](include/simulation.h#L98)
   - [movementPolicies.h](include/policies/movementPolicies.h#L1395)
   - [testingPolicies.h](include/policies/testingPolicies.h#L318)
   - [infectionPolicies.h](include/policies/infectionPolicies.h#L89)
   - [closurePolicies.h](include/policies/closurePolicies.h#L73)
   - [agentsList.h](include/agentsList.h#L96)
   - [immunization.h](include/immunization.h#L91)
3. construct `DataProvider`
4. load parameters, progression config, closure rules, location types, agent types, locations, and agents
5. if requested, randomize locations, agents, or states

The loader behavior matters:

- `--numlocs != -1` generates random locations instead of reading the locations JSON
- `--numagents != -1` generates random agents instead of reading the agents JSON
- `--randomStates` keeps the loaded agents but replaces their disease states from `configRandom.json`

## Command-Line Options

## Core Files And Execution

| Option | Default | Meaning |
|---|---:|---|
| `-w`, `--weeks` | `12` | Simulation length in weeks. |
| `--endDate` | `""` | Last simulated day, `YYYY-MM-DD`, in place of `--weeks`; needs a date as `--startDate`. If both are given they must agree. |
| `--dateColumn` | `0` | `1`: the daily output has a last column `DATE`; needs a date as `--startDate`. |
| `-t`, `--deltat` | `10` | Timestep length in minutes. |
| `-n`, `--numagents` | `-1` | If `-1`, read agents from file. Otherwise generate this many random agents. |
| `-N`, `--numlocs` | `-1` | If `-1`, read locations from file. Otherwise generate this many random locations. |
| `-P`, `--progression` | `inputConfigFiles/progressions_grounded/transition_config.json` | Progression directory/config file. |
| `-a`, `--agents` | `inputRealExample/agents.json` | Agents JSON file. |
| `-A`, `--agentTypes` | `inputConfigFiles/agentTypes.json` | Agent-type/schedule JSON file. |
| `-l`, `--locations` | `inputRealExample/locations.json` | Locations JSON file. |
| `--savePopulation` | `""` | If non-empty, write the agents and locations that were read to this binary file. The simulation then runs as usual. |
| `--population` | `""` | Binary population file from `--savePopulation`, read in place of `-a` and `-l`. It has checksums; a damaged file is refused, as is one whose ages, sexes, states, conditions or place indices are out of range. |
| `-L`, `--locationTypes` | `inputConfigFiles/locationTypes.json` | Location-types JSON file. |
| `-p`, `--parameters` | `inputConfigFiles/parameters_grounded.json` | General parameter JSON file. |
| `-c`, `--configRandom` | `inputConfigFiles/configRandom.json` | Random generation and state-randomization config. |
| `--closures` | `inputConfigFiles/closureRules.json` | Closure/intervention rule JSON file. |
| `--regions` | none | Regions of locations for intervention rules with a `scope`: CSV lines `locationID,code[;code...]` ([docs/INTERVENTIONS.md](docs/INTERVENTIONS.md), section 5). |
| `-r`, `--randomStates` | disabled | Replace loaded agent states from `configRandom.stateDistribution`. |
| `--outAgentStat` | `""` | If non-empty, write per-agent stats JSON to this file. `worstState` of a person who has been infected is the worst state of the (last) infection; `otherDeathTime` is the time step of a death from another cause, `null` if there is none. For a person never infected, a death from another cause is also the `worstState` (`D2`). |
| `--seed` | unset | Base RNG seed. Required for repeatable deterministic runs. |
| `--threads` | unset | Override OpenMP thread count before setup. |
| `--diags` | `0` | Diagnostic verbosity level. |
| `-h`, `--help` | n/a | Print usage. |
| `--version` | n/a | Print build version. |

## Simulation-Wide Epidemiology And Calendar

| Option | Default | Meaning |
|---|---:|---|
| `--otherDisease` | `1` | Hospital stays for causes other than COVID: `1` on, `0` off. |
| `--covidHospitalType` | `0` | Entry of a person's place list with the ward for COVID patients (state `S`). `0`: they go to the ordinary `hospital` (12). People without such an entry also go there. |
| `--otherDiseaseRates` | `inputConfigFiles/otherHospitalStays_HU2019.json` | Chances, lengths and deaths of these stays (see "Other Hospital Stays"). Needed with `--otherDisease 1`; the run stops if the file is missing or incomplete. |
| `--infectiousnessMultiplier` | `1.0,1.5,1.9,2.0,2.5,3.0,3.0` | Per-strain infectiousness multipliers (`WT, Alpha, Delta, BA.1, BA.2, BA.5, XBB/JN.1`). First value is baseline strain. |
| `--diseaseProgressionScaling` | `1.0,1.48,2.50,0.65,0.60,0.72,0.72` | Per-strain hospitalization scaling applied once at `I3/I4 -> I5_h/I6_h` (no longer squared at `I1`; to reproduce legacy squared scaling pass the same vector to `--diseaseProgressionSymptScaling`). |
| `--variantHospAgeScaling` | grounded `7×9` (see code) | Row-major `numVariants × 9` multipliers on hospitalization scaling across age bands `[0-4, 5-14, 15-29, 30-39, 40-49, 50-59, 60-69, 70-79, 80+]` (default enables Nyberg 2022 Omicron age-dependent admission scaling `[3.8,2.2,1.2,1.0,1.0,1.0,0.9,0.95,1.0]`; pass `none` or `""` for uniform `1.0`). Lists with 7 values per variant, from before `30-59` was split, are rejected: repeat the `30-59` value for the three new bands. |
| `--diseaseProgressionSymptScaling` | `1.0,1.0,1.0,1.0,1.0,1.0,1.0` | Per-strain symptomatic probability scaling applied at `I1 -> I3/I4`. |
| `--diseaseProgressionICUScaling` | `1.0,1.0,1.0,0.80,0.76,0.80,0.80` | Per-strain conditional ICU/critical share scaling `P(I6_h | hosp)` preserving total hospitalization probability. |
| `--diseaseProgressionDeathScaling` | `1.0,1.07,1.12,1.0,1.0,1.0,1.0` | Per-strain death scaling applied at `I6_h -> D1` (preserves immunity and age/sex modifiers). |
| `--variantSeverityMode` | `odds` | How variant severity multipliers scale baseline probabilities: `odds` (`(v*p)/(1-p+v*p)`, default, prevents 80+ saturation) or `linear` (probability scale, legacy). |
| `--postOnsetInfectiousDecay` | `0.0` | Optional daily exponential decay rate (`per day`) applied to outpatient symptomatic (`I3/I4`) infectiousness as `exp(-rate * daysSinceOnset)` (Puhach 2022); `0.0` keeps the flat step default. |
| `--startDate` | `267` | First day of the simulation: a date `YYYY-MM-DD` (see "Dates"), or a day of the year counted from **0** for January 1. |
| `--startDay` | `2` | Day of the week of the first day, Monday is `0`. Only needed when `--startDate` is a number; with a date it follows from the date, and a different value is an error. |
| `--totalHospitalizations` | `inputConfigFiles/dailyHospitalizationTargets.txt` | People in hospital on every day, with and without COVID, in the reference population of `--otherDiseaseRates` (see "Daily Hospitalization Targets"). |
| `--dueWithCOVID` | `0` | Whether total hospitalization target includes unrelated + due-to-COVID (`0`) or unrelated + with-COVID (`1`). |

### Dates

Everything that counts days of the run can be written with dates (`YYYY-MM-DD`) when `--startDate` is a date. The dates are turned into days when the inputs are read, so a run with dates gives exactly the result of the same run with days.

| Input | With days | With dates |
|---|---|---|
| Start and length | `--startDay 1 --startDate 244 -w 22` | `--startDate 2020-09-01 -w 22` or `--endDate 2021-02-01` |
| Rules (`--closures`) | `"startDay": 71, "durationDays": 43` | `"from": "2020-11-11", "to": "2020-12-23"`; both days included, without `to` until the end of the run |
| `dateFactors` of `--otherDiseaseRates` | `"fromDay": 71` | `"from": "2020-11-11"` |
| `--totalHospitalizations` | `300,310` | `2020-09-01:300,2020-09-02:310` |
| `--immunizationStart`, `--boosterStart` | `117`; `200,315` | `2020-12-27`; `2021-03-20,2021-07-13` |
| `--immunizationsPerWeek`, `--boostersPerWeek` files | `70,105` | `2020-12-27:70,2021-01-03:105`, the first day of each week. The start options are then not needed; if given, they must agree |

- One file has either days or dates; mixing them is an error. Dates in any input with a number as `--startDate` are an error too.
- What lies before the start of the run: a rule or date factor in force on the first day applies from the first day, for the rest of its time; hospital totals of earlier days are left out; **doses before the start are an error**, because PanSim cannot give them.
- Not dates but lengths, and always numbers of days: `--quarantineLength`, `--testingRepeatDelay`, `onAfterDays`, `offAfterDays`, waning and the time between doses.
- `tools/days_to_dates.py --day0 YYYY-MM-DD` turns a file with days into one with dates.
- **Traps of the numbers.** `--startDate` counts from 0, so 1 September is 243, and 244 in a leap year. `--startDate` and `--startDay` are not compared: the defaults (267 and Wednesday) do not fit each other in 2020, where day 267 is Thursday, 24 September. They are kept so that old runs do not change. A date avoids both.

## Movement And Quarantine

Defined by the configured movement policy in [movementPolicies.h](include/policies/movementPolicies.h#L1395).

| Option | Default | Meaning |
|---|---:|---|
| `--trace` | `max unsigned` | Track a single agent id for diagnostic movement/event prints. |
| `--quarantinePolicy` | `3` | `0` none, `1` agent only, `2` agent + household, `3` + classroom/work, `4` + school, once more than one of its classrooms is quarantined. Somebody who is found ill while already in quarantine as a contact starts a new quarantine from the day of the test, with the household; the classroom and the contacts at work are not counted again. |
| `--quarantineLength` | `10` | Quarantine length in days. |
| `--workQuarantine` | `contacts` | What a case does to a workplace. `contacts`: from level 3 the contacts of the case at work are quarantined, the site stays open (see "Contacts at work"). In care homes, prisons and other places where people live and others work, a diagnosed resident confines the residents (level 2 and above), and the staff go on working. `site`: as before December 2026, from level 3 everybody who works at a workplace of type 4 with a case is sent home, a diagnosed resident sends all staff home, and the other residents are not confined at any level. |
| `--workContacts` | `5` | Close contacts at work per case (K). |
| `--workContactsTraced` | `1` | Share of them who are traced and stay at home (r), 0 to 1. |
| `--workContactsDays` | `10` | Length of their quarantine in days. |
| `--workContactsEverywhere` | `0` | `1`: also at workplaces of other types: shops, shift work, GPs, hospitals, wards. Not in schools, which have the rule for classrooms, and not where people live (care homes, prisons). |
| `--dumpLocationAgentList` | `""` | If non-empty, dump per-location agent lists each iteration. |
| `--dumpLoctypeStat` | `""` | If non-empty, append per-location-type occupancy snapshots. |

### Contacts at work

With `--workQuarantine contacts` and quarantine level 3 or 4, for a site of n workers with c new cases among them since the last midnight, every other worker goes into quarantine at midnight with probability `1 - (1 - min(1, K r / (n - 1)))^c`. So one case sends K r people home on average, and everybody at a site with at most K r other workers.

- Who it is comes from a hash of (agent, site, day), the same on CPU and GPU. No other random draw moves.
- The site stays open, essential or not. Everybody counts at their main workplace.
- A case counts if it was not in quarantine already and the site was open.
- As in a household, people with an earlier diagnosis and vaccinated people are exempt, unless `quarantineImmune` is in force.
- A rule `workContacts` in the closure rules file sets the values for a period ([docs/INTERVENTIONS.md](docs/INTERVENTIONS.md)); otherwise the options hold.

## Testing

Defined by [testingPolicies.h](include/policies/testingPolicies.h#L318).

| Option | Default | Meaning |
|---|---:|---|
| `--testingProbabilities` | `0.00005,0.01,0.0005,0.0005,0.005,0.05` | Random/home/work/school/hospital/nursery-home testing probabilities. The last one is for the staff of care homes. (Before December 2026 it had no effect.) |
| `--testingRepeatDelay` | `5` | Minimum days between tests. |
| `--testingMethod` | `PCR` | `PCR` or `antigen`. Uses accuracy values from progression state metadata. |
| `--staffReturnTests` | `""` | Days of quarantine, for example `4,6,10`: staff of care homes, hospitals and wards who are in quarantine as contacts are tested on the first two and go back to work the same day after two negative results. On the third day (it can be left out) they are tested once more, back at work or not. Always PCR, with the accuracy of the progression settings; those in this repository have a PCR test that finds every infected person, so nobody infected is missed. A new case at home starts a new quarantine, also for somebody who is in quarantine as a contact at work: the days of the tests, and `quarantinedTime` in `--outAgentStat`, then count from that case. So does a case at home that is still ill when its own quarantine ends (then the whole household is quarantined again, as without this option). Empty: no tests for this purpose. Without this option nobody returns early: a negative test of another kind does not end a quarantine. (Before December 2026 one negative routine test did, if the home was not in quarantine.) |

## Infection

Defined by [infectionPolicies.h](include/policies/infectionPolicies.h#L89).

| Option | Default | Meaning |
|---|---:|---|
| `-k`, `--infectionCoefficient` | `0.000347` | Base infectiousness coefficient. |
| `--dumpLocationInfections` | `0` | Dump per-location infection statistics every N timesteps. |
| `--dumpLocationInfectiousList` | `""` | If non-empty, dump per-location infectious lists. |
| `--seasonality` | `legacy` | `legacy`: the old curve, see "Season". `date`: a curve that depends only on the date; needs the three options below and a date as `--startDate`. |
| `--seasonPeak` | none | `date`: day of the year with the highest transmission, `MM-DD`. |
| `--seasonStrength` | none | `date`: fall from the peak to half a year away, as a share of the peak (`0`: no season). |
| `--seasonLowest` | none | `date`: the factor never falls below this value. |
| `--d_offset` | `-5` | `legacy`: day offset. |
| `--d_peak_offset` | `0` | `legacy`: peak-day offset. |
| `--trunc` | `0.58` | `legacy`: lowest value after day 600 of the run. |
| `--c0` | `3.08` | `legacy`: seasonality coefficient. |
| `--sheddingShape` | `0.3` | Per-episode mean-1 Gamma infectiousness dispersion shape (`0` disables; `0.3` default reproduces empirical SARS-CoV-2 overdispersion). |
| `--traitShape` | `0.0` | Persistent agent-level infectiousness dispersion shape (`0` disables). |
| `--traitDist` | `gamma` | Distribution family for `--traitShape`: `gamma` or `lognormal`. |
| `--traitSusceptibilityExp` | `0.0` | Coupling exponent from agent infectiousness trait to susceptibility (`0` disables). |
| `--homeGuestWeight` | none | Weight of the contact between two people at a home of whom at least one is a guest: present at a home that is on the agent's list under `--homeGuestRole` and under no other role. For these pairs it replaces the infectiousness of the home with its `masks` rules. Not given: guests are treated like the people who live there. |
| `--homeGuestRole` | `23` | The location type under which agents list the homes they visit. |
| `--homeNightWeight` | none | Weight of the contact between people at a home during `--homeNight`, in place of the infectiousness of the home with its `masks` rules. Guests keep `--homeGuestWeight` if that is given. |
| `--homeNight` | `22:00-07:00` | Hours of `--homeNightWeight`, the first included, the second not; may run over midnight. |
| `--infectionTrace` | `""` | Write per-infected-agent TSV summary (side-effect-free hash-based infector attribution; includes `variant`, `variantMask`, timestamps, age/sex/preCond). `worstState` and its two times belong to the (last) COVID infection, also when the person later dies of another cause; the last column `otherDeathTimestamp` has the time step of that death, `none` if there is none. |
| `--episodeTrace` | `""` | Write per-infection-episode TSV stream (side-effect-free). |

### Season

Transmission is multiplied by a factor that depends on the day.

- `--seasonality legacy` was made for one calibration that began on 23 September 2020. It has special cases by **day of the run** (days 251-449 and after day 600), so with another first day the same calendar date gets another factor. Do not use it for runs with another start.
- `--seasonality date` depends on the date alone: `max(seasonLowest, 1 - seasonStrength * (1 - cos(2*pi*(date - peak)/365.25)) / 2)`, with `date - peak` the distance in days to the nearest peak. There are no default values: calibration chooses them.

## Closures And Interventions

Defined by [closurePolicies.h](include/policies/closurePolicies.h#L73).

| Option | Default | Meaning |
|---|---:|---|
| `--enableClosures` | `1` | Enable or disable closure rules from `closureRules.json`. |

## Agents

Defined by [agentsList.h](include/agentsList.h#L96).

| Option | Default | Meaning |
|---|---:|---|
| `--disableTourists` | `1` | Skip agents with `typeID == 9` during initialization. |

## Immunization And Boosters

Defined by [immunization.h](include/immunization.h#L91).

| Option | Default | Meaning |
|---|---:|---|
| `--immunizationStart` | `96` | First day of vaccination: day of the run or date. |
| `--boosterStart` | `315` | First day of each booster round, comma-separated: days of the run or dates. |
| `--immunizationsPerWeek` | `inputConfigFiles/vaccPerWeek.txt` | Either a number or a file with comma-separated weekly values. |
| `--boostersPerWeek` | `inputConfigFiles/boosterPerWeek.txt` | Either a number or a file describing booster rounds. |
| `--immunizationOrder` | `1,2,3,4,5,6,0,0,7,8` | Priority ordering of 10 vaccination categories. `0` disables a category. |
| `--vaccinationGroupLevel` | `0.9,0.85,0.9,0.82,0.8,0.75,0.8,0.67,0.4,0.2` | Acceptance/coverage level for each vaccination category, in the order of the categories in `--immunizationOrder`. |
| `--protectionInfection` | see code | Infection protection values for prior infection / doses / combinations. |
| `--protectionInfectionWaning` | see code | Weekly waning rates corresponding to `protectionInfection`. |
| `--protectionSymptomatic` | see code | Symptomatic-disease protection values. |
| `--protectionSymptomaticWaning` | see code | Weekly waning rates for symptomatic protection. |
| `--protectionHospitalization` | see code | Hospitalization protection values. |
| `--protectionHospitalizationWaning` | see code | Weekly waning rates for hospitalization protection. |
| `--variantSimilarity` | `0,0,0,1,1,2,3` | Integer similarity class for each variant. |
| `--variantSimilarMultiplier` | `0.0,0.0,0.0,0.0,0.0,0.0,0.0` | Modifier for similar-strain immune escape. |
| `--waningMode` | `exponential` | Immunity waning functional form: `exponential` (`floor + (ve0 - floor) * exp(-rate * weeks)`, default) or `linear` (legacy, clamped at floor). |
| `--protectionInfectionFloor` | `0.0` | Minimum asymptotic floor for infection protection. |
| `--protectionSymptomaticFloor` | `0.0` | Minimum asymptotic floor for symptomatic protection. |
| `--protectionHospitalizationFloor` | `0.0` | Minimum asymptotic floor for hospitalization protection. |
| `--sameStrainProtection` | `0.95` | Initial protection against exact same prior-infection variant (evaluated via `max(sameStrainCurve, tierCurve)`). |
| `--sameStrainWaning` | `0.015` | Weekly waning rate for exact same-strain protection (`< 0` reuses the tier's similar waning rate). |
| `--protectionTransmission` | grounded (see code) | Initial breakthrough infectiousness reduction (`VEI`) across the 5 tiers × `{similar, different}` (`0.65,0.25,0.88,0.25,0.88,0.38,0.88,0.44,0.88,0.50`). |
| `--protectionTransmissionWaning` | grounded (see code) | Weekly waning rates for breakthrough `VEI` (`0.010,0.030,0.010,0.035,0.010,0.035,0.010,0.025,0.010,0.025`). |
| `--variantTransScaling` | `1.0,1.0,0.35,1.0,1.0,1.0,1.0` | Per-variant multiplier on initial breakthrough `VEI` (default enables distinct Madewell 2022 Alpha/Delta/Omicron VEI; pass `none` or `""` for uniform `1.0`). |
| `--protectionDeathGivenHosp` | grounded (see code) | Initial immunity reduction on in-hospital death `P(D1 | I6_h)` across the 10 slots (`0.0,0.0,0.50,0.15,0.54,0.30,0.50,0.15,0.54,0.30`; wanes at hospitalization rate with floor `0.0`). |
| `--crossProtectionMatrix` | grounded `7×7` (see code) | `numVariants × numVariants` row-major antigenic similarity **interpolation weights** in `[0, 1]` between each tier's `different` (`0`) and `similar` (`1`) endpoints (pass `none` or `""` to fall back to `variantSimilarity`). |
| `--veAge65Multiplier` | `1.0` | Optional VE multiplier applied to agents aged `>= 65`. |
| `--vaccineProductShares` | `1.0` | Comma-separated population shares for up to 8 vaccine products. |
| `--vaccineProductRelVE` | `1.0` | Comma-separated relative VE multipliers for each vaccine product (partially restored to `0.5 + 0.5*rel` after booster). |

For the long default vectors, the authoritative defaults are in [include/immunization.h](include/immunization.h#L91).

## Input File Set

The default configuration expects these files:

- `parameters.json`
- `progressions/transition_config.json`
- one progression matrix JSON per `(age range, precondition)` referenced from the progression config
- `locationTypes.json`
- `agentTypes.json`
- `locations.json`
- `agents.json`
- `closureRules.json`
- optionally `configRandom.json`
- optionally plain-text hospitalization / vaccination / booster schedule files

## JSON Input Structures

The schemas below are the actual decoded structures from `include/IO/inputFormats/*.h`.

## 1. Parameters JSON

Header: [parametersFormat.h](include/IO/inputFormats/parametersFormat.h#L6)

```json
{
  "sex": [
    { "name": "M", "symptoms": 1.0, "hospitalization": 1.13, "icu": 1.15, "death": 1.05 }
  ],
  "age": [
    { "from": 0, "to": 15, "symptoms": 1.0, "transmission": 1.0, "susceptibility": 0.5 }
  ],
  "preCondition": [
    { "ID": "0", "condition": "None", "symptoms": 1.0 }
  ]
}
```

Notes:

- `preCondition[].ID` is used later by progression configuration and by agents.
- `populationProvenance` is optional and written by `scripts/generate_grounded_transitions.py`. It records the population the healthy baselines were solved against, including the expected IHR/IFR per comorbidity class and sex. When a real population is loaded, PanSim works out that population's expected deaths per infection from these cells and warns if any age band differs from the record by more than 2%; a config without the record gets a note that the match cannot be checked.
- `age` ranges drive metadata-derived symptom, transmission, and optional `susceptibility` (default `1.0`) scaling.
- `sex[].hospitalization`, `sex[].icu`, and `sex[].death` are optional stage-specific multipliers (when omitted, `hospitalization` and `death` fall back to `symptoms`, and `icu` defaults to `1.0`).

## 2. Progression Directory JSON

Header: [progressionConfigFormat.h](include/IO/inputFormats/progressionConfigFormat.h#L6)

```json
{
  "stateInformation": {
    "stateNames": ["S", "E", "I1"],
    "firstInfectedState": "E",
    "nonCOVIDDeadState": "D2",
    "susceptibleStates": ["S"],
    "infectedStates": ["E", "I1"]
  },
  "transitionMatrices": [
    {
      "fileName": "matrix_age0_9_none.json",
      "age": [0, 10],
      "preCond": "none"
    }
  ],
  "populationProvenance": {
    "source": "agents1.json",
    "sha256": "...",
    "residents": 178746,
    "bands": [
      {
        "band": "60-69",
        "age": [60, 69],
        "residents": 20242,
        "maleShare": 0.502371,
        "classShares": [0.72, 0.106, 0.052, 0.009, 0.021, 0.09],
        "expectedIhr": 0.087829,
        "expectedIfr": 0.015475,
        "cellIhrM": [], "cellIhrF": [], "cellIfrM": [], "cellIfrF": []
      }
    ]
  },
  "states": [
    {
      "stateName": "I1",
      "WB": "I",
      "infectious": 1.0,
      "accuracyPCR": 0.95,
      "accuracyAntigen": 0.8
    }
  ]
}
```

Notes:

- `transitionMatrices[].fileName` is resolved relative to the progression config file directory in [dataProvider.cpp](src/IO/dataProviders/dataProvider.cpp#L11).
- Each `(age range, preCond)` entry must map to a matrix file.

## 3. Progression Matrix JSON

Header: [progressionMatrixFormat.h](include/IO/inputFormats/progressionMatrixFormat.h#L6)

```json
{
  "states": [
    {
      "stateName": "I6_h",
      "avgLength": [11.0, 11.0, 10.0, 5.5, 5.5, 5.5, 5.5],
      "maxlength": [60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0],
      "shape": [1.3, 1.3, 1.3, 1.3, 1.3, 1.3, 1.3],
      "deathAvgLength": [10.0, 10.0, 10.0, 7.0, 7.0, 7.0, 7.0],
      "deathMaxLength": [60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0],
      "progressions": [
        { "name": "R_h", "chance": 0.7, "isBadProgression": false },
        { "name": "D1", "chance": 0.3, "isBadProgression": true }
      ]
    }
  ]
}
```

Notes:

- `avgLength` and `maxlength` are per-strain vectors (up to `MAX_STRAINS = 7`; shorter vectors pad by repeating the final entry).
- Optional `shape` (per-strain vector, default `1.0`): values `<= 1.0` use a mean-calibrated truncated geometric distribution on `{1..maxlength}` (emitting a startup warning if `avgLength > (maxlength+1)/2`); values `> 1.0` use a mean-calibrated discrete truncated gamma distribution on `{1..maxlength}`.
- Optional `deathAvgLength` and `deathMaxLength` (per-strain vectors): when present on a state such as `I6_h`, outcomes are pre-sampled upon state entry so fatal (`isBadProgression: true`) and survivor trajectories draw from their respective duration distributions.
- `progressions[].name` must refer to known state names from the progression directory.

## 4. Location Types JSON

Header: [locationTypesFormat.h](include/IO/inputFormats/locationTypesFormat.h#L6)

```json
{
  "publicSpace": 1,
  "home": 2,
  "hospital": 12,
  "doctor": 14,
  "school": 3,
  "classroom": 33,
  "work": 4,
  "nurseryhome": 22,
  "types": [
    { "ID": 2, "name": "home" }
  ]
}
```

Notes:

- The named ids above are used directly by movement, testing, and immunization logic.
- `types[]` is also used to build the runtime id-to-name table.

## 5. Locations JSON

Header: [locationsFormat.h](include/IO/inputFormats/locationsFormat.h#L6)

```json
{
  "places": [
    {
      "ID": "home_0001",
      "type": 2,
      "essential": 0,
      "coordinates": [0.0, 0.0],
      "infectious": 1.0,
      "area": 100,
      "state": "ON",
      "capacity": 4,
      "ageInter": [0, 100]
    }
  ]
}
```

Notes:

- `state` must be `ON`/`OPEN` or `OFF`/`CLOSED` (case-insensitive); validation happens in [locationListRuntime.cpp](src/runtime/locationListRuntime.cpp#L81).
- Integer numeric JSON IDs (e.g. `1234567`) are decoded with exact integer precision in string fields and are equal to their quoted string form (`"1234567"`).
- Classroom ids are expected to follow `class_school` naming so they can be linked back to schools in [locationListRuntime.cpp](src/runtime/locationListRuntime.cpp#L101).

## 6. Agent Types JSON

Header: [agentTypesFormat.h](include/IO/inputFormats/agentTypesFormat.h#L6)

```json
{
  "types": [
    {
      "name": "worker",
      "ID": 4,
      "schedulesUnique": [
        {
          "WB": "W",
          "dayType": "weekday",
          "schedule": [
            {
              "type": 4,
              "chance": 1.0,
              "start": 8.0,
              "end": 16.0,
              "duration": 8.0
            }
          ]
        }
      ]
    }
  ]
}
```

Notes:

- `WB` and `dayType` are interpreted by `states::parseWBState` and `Timehandler::parseDays`.
- Overlapping schedules covering the same `(agent type, WB state, day)` slot (for example both `WEEKDAYS` and `MONDAY` for the same type and WB state) are rejected at load time.
- Event `start`, `end`, and `duration` use `h.mm` notation (for example `0.3` is 30 minutes and `9.5` is 9:50); unless `-1`, the fractional minute part must be below `60` (`0..59`) or loading fails.
- Every schedule event `type` contributes to the required location-type set for agents of that type in [dataProvider.cpp](src/IO/dataProviders/dataProvider.cpp#L57).

## 7. Agents JSON

Header: [agentsFormat.h](include/IO/inputFormats/agentsFormat.h#L6)

```json
{
  "people": [
    {
      "age": 42,
      "sex": "M",
      "preCond": "none",
      "state": "S",
      "typeID": 4,
      "locations": [
        { "typeID": 2, "locID": "home_0001" },
        { "typeID": 4, "locID": "work_0102" }
      ]
    }
  ]
}
```

Notes:

- `typeID` must exist in `agentTypes.json`.
- every `locations[].locID` must exist in `locations.json`
- a person can have several workplaces: several entries of the work type (4). The first is the main one, which testing, quarantine and vaccination look at. For each time at work one of them is chosen at random
- every agent must provide a location for each location type its `typeID` implies, including the public space (type 1), home, hospital and doctor, even when its schedule never names them: the movement code sends agents to their public place for short gaps between activities. Initialization stops with a missing-location-type error in [agentsListRuntime.cpp](src/runtime/agentsListRuntime.cpp#L145); before PanSim v2.0.0 this was only printed and the run then crashed part-way through
- the current formal decoded schema does not declare a JSON `diagnosed` field even though runtime agent initialization uses `person.diagnosed`; if you rely on diagnosed-at-start behavior, verify against your current input files and runtime expectations

## 8. Closure Rules JSON

Read by [closureRulesReader.cpp](src/IO/dataProviders/closureRulesReader.cpp) into one `npi::InterventionSpec` per rule ([interventionSpec.h](include/IO/inputFormats/interventionSpec.h)); applied by [closurePolicies.h](include/policies/closurePolicies.h). Full reference: [docs/INTERVENTIONS.md](docs/INTERVENTIONS.md); examples of every intervention type: `inputConfigFiles/interventions/`.

```json
{
  "rules": [
    {
      "type": "closeLocations",
      "name": "venues closed",
      "trigger": { "type": "dateRange", "startDay": 49, "durationDays": 400 },
      "locationTypes": [5, 6, 22, 44]
    },
    {
      "type": "curfew",
      "trigger": { "type": "dateRange", "startDay": 49, "durationDays": 148 },
      "from": "20:00",
      "until": "05:00"
    },
    {
      "name": "SchoolAgeRestriction",
      "conditionType": "afterDays",
      "threshold": 49,
      "threshold2": 49,
      "parameter": 14,
      "closeAfter": -1,
      "openAfter": 400,
      "locationTypesToClose": []
    }
  ]
}
```

Notes:

- a rule with a `type` member is a typed rule: named, typed members, validated when the file is read (unknown members are errors, members starting with `_` are ignored). Types: `closeLocations`, `curfew`, `holidayMode`, `quarantinePolicy`, `quarantineImmune`, `lockdownNonImmune`, `schoolAgeLimit`, `seedVariant`, `reduceMovement`, `testingProbabilities`, `masksLegacy`, `masks`, `teleworking`, `stayHome`, `accessCertificate`, `capacityLimit`, `openingHours`, `workContacts`. Many take a regional `scope` (with `--regions`) and an `adherence` share
- a rule without `type` is a legacy rule (the third rule above): its `name` selects the intervention, and any name other than the ten special ones (`Masks`, `Curfew`, `HolidayMode`, `QuarantineImmune`, `LockdownNonvacc`, `QuarantinePolicy`, `SchoolAgeRestriction`, `ExposeToMutation`, `ReduceMovement`, `TestingProb`) closes `locationTypesToClose`. Named legacy rules ignore `locationTypesToClose` (legacy `Masks` acts on every non-home location). Legacy `Curfew` requires `parameter` in strict `HHMM-HHMM` format (9 characters, digits with `-` at index 4, hours `< 24`, minutes `< 60`; empty or malformed values are rejected). For other legacy rules, `threshold2`, `parameter` and `locationTypesToClose` may be omitted; an integer numeric `parameter` is converted to its exact decimal string, while floating-point values use 6 significant digits
- a `dateRange` trigger can have dates: `{ "type": "dateRange", "from": "2020-11-11", "to": "2020-12-23" }` (see "Dates")
- all rules of one kind must use the same format; different kinds can be mixed
- `tools/closure_rules_upgrade.py` converts legacy rules to typed rules that give identical results ([docs/CLOSURE_RULES_MIGRATION.md](docs/CLOSURE_RULES_MIGRATION.md))

## 9. Random Config JSON

Header: [configRandomFormat.h](include/IO/inputFormats/configRandomFormat.h#L6)

Used only when:

- random locations are requested
- random agents are requested
- `--randomStates` is used

```json
{
  "irregularLocationChance": {
    "generalChance": 0.1,
    "detailsOfChances": [
      {
        "value": "4",
        "chanceForType": 0.2,
        "chanceFromAllIrregular": 0.3,
        "switchedToWhat": [
          { "value": "7", "chance": 1.0 }
        ]
      }
    ]
  },
  "locationTypeDistribution": [
    { "value": "2", "chance": 0.5 }
  ],
  "preCondDistribution": [
    { "value": "none", "chance": 0.8 }
  ],
  "stateDistribution": [
    {
      "ageStart": 0,
      "ageEnd": 100,
      "distribution": [
        { "value": "S", "chance": 0.99, "diagnosedChance": 0.0 }
      ]
    }
  ],
  "agentTypeDistribution": [
    { "value": "4", "chance": 1.0 }
  ]
}
```

Notes:

- `locationTypeDistribution`, `preCondDistribution`, `stateDistribution`, and `agentTypeDistribution` drive random generation in [dataProvider.cpp](src/IO/dataProviders/dataProvider.cpp#L97)
- classroom random generation has special handling for school pairing

## Plain-Text Schedule Files

## Daily Hospitalization Targets

Used by `--totalHospitalizations` together with `--otherDisease 1`.

- comma-separated integers, one per day, on one line or on several; empty lines and lines beginning with `#` are ignored
- or `YYYY-MM-DD:number` for every day, without gaps (see "Dates"). Before the first and after the last date the ordinary rates apply
- each number is the number of people in hospital on that day for any reason; every patient counts once, also with COVID
- the number is scaled by the size of the population against `referencePopulation` of the rates file
- admissions of the day are chosen so that the target is reached. Patients are never sent home early, so the number falls no faster than stays end
- after the last day of the file the ordinary rates apply

Loader: `setupHospitalizations` in [simulationOrchestration.cpp](src/runtime/simulationOrchestration.cpp)

## Other Hospital Stays

Used by `--otherDiseaseRates`. Format: [hospitalStaysFormat.h](include/IO/inputFormats/hospitalStaysFormat.h), checks: [hospitalStays.h](include/hospitalStays.h).

```json
{
  "referencePopulation": 9603634,
  "ageFrom": [0, 15, 60],
  "kinds": [
    { "name": "short", "locationType": 12,
      "admissionsPerDay": { "M": [0.0002, 0.0002, 0.0008], "F": [0.0002, 0.0004, 0.0008] },
      "meanStayDays":     { "M": [4.0, 4.5, 6.0],          "F": [4.0, 4.3, 7.0] },
      "deathAtEnd":       { "M": [0.002, 0.02, 0.08],      "F": [0.002, 0.01, 0.07] } },
    { "name": "long", "locationType": 37, "admissionsPerDay": {}, "meanStayDays": {}, "deathAtEnd": {} }
  ],
  "preCondFactors": [1, 1, 1, 1, 1, 1],
  "dateFactors": [ { "fromDay": 0, "factor": 1.0 } ]
}
```

(The second kind is shortened here; it needs the same three members.)

- **One or two kinds of stay.** `locationType` is the entry of a person's place list with the ward for this kind. People without such an entry go to their `hospital` (12). COVID patients (state `S`) go to 12, or to the entry named by `--covidHospitalType`.
- `admissionsPerDay`: chance per day of a person who is not in hospital. Lengths are whole days from 1 (geometric) with the given mean. `deathAtEnd`: chance to die at the end of the stay (state `D2`).
- `preCondFactors`: factor on admissions by position in `parameters.preCondition[]`.
- `dateFactors`: factor on admissions from a day of the simulation (`fromDay`) or a date (`from`) on; for example fewer planned admissions during an epidemic.
- **Hospitals are full from the first day:** at the start everybody is a patient with the chance that they would be on an average day.
- **A patient keeps the same ward for the whole stay,** also when the list has several places of that type.
- `otherHospitalStays_HU2019.json` holds Hungarian stays of 2019 (Eurostat, NEAK, KSH; made by HUPOP-S10B in `population_generator`).

## Vaccinations Per Week

Used by `--immunizationsPerWeek` when the value is not a plain integer.

Format:

- empty lines and lines beginning with `#` are skipped; both LF and CRLF line endings are accepted
- only the first non-comment, non-empty line is parsed as comma-separated floats
- or `YYYY-MM-DD:number` for every week, with the first day of the week and no gaps (see "Dates")
- the number of the last week goes on until the end of the run; end the file with `0` to stop
- missing or empty files fail initialization with an error

Loader: `readWeeklyRatesFile` in [smallTools.cpp](src/tools/smallTools.cpp) (called from [immunizationRuntime.cpp](src/runtime/immunizationRuntime.cpp))

## Boosters Per Week

Used by `--boostersPerWeek` when the value is not a plain integer.

Format:

- lines beginning with `#` or empty lines are ignored; both LF and CRLF line endings are accepted
- expected as pairs of lines per booster round:
  - line 1: comma-separated weekly booster counts, or `YYYY-MM-DD:number` as for the first doses
  - line 2: comma-separated age-group percentages (10 entries)
- missing files or round-count mismatches fail initialization with an error

The number of rounds must match `--boosterStart`. With dates the file itself gives the rounds and their first days.

Loader: `readBoosterScheduleFile` in [smallTools.cpp](src/tools/smallTools.cpp) (called from [immunizationRuntime.cpp](src/runtime/immunizationRuntime.cpp))

## File Relationships And Consistency Rules

These are the main cross-file constraints:

- every `agents.typeID` must exist in `agentTypes.types[].ID`
- every `agents.locations[].locID` must exist in `locations.places[].ID`
- every `agents.locations[].typeID` should satisfy the required location types implied by the agent type schedule
- limits of the reader: age at most 255, agent type at most 65535, location type at most 255, at most 65535 locations and 64 MB of text per agent; beyond them loading stops with a message. `--savePopulation` applies the same limits, so it never writes a binary file that `--population` would refuse
- every progression config entry `(age range, preCond)` should match an actual precondition id from `parameters.preCondition[].ID`
- every progression config matrix entry should point to an existing matrix file
- school/classroom location ids must be compatible with the classroom-to-school pairing logic

## Deterministic And Randomized Setups

For deterministic CPU setup:

```bash
./panSim --seed 1234 --threads 1 ...
```

For generated/randomized populations:

```bash
./panSim -n 10000 -N 2000 -c inputConfigFiles/configRandom.json
```

For file-based agents with randomized disease states:

```bash
./panSim -a inputRealExample/agents.json -r -c inputConfigFiles/configRandom.json
```

## Recommended Documentation Maintenance

When adding a new option or input field:

1. add the parsing/option definition in code
2. update this document
3. if it changes deterministic CPU behavior, update the reference tests and note the new expectation

This file should be treated as the user-facing map of the simulator’s configuration surface, while [ARCHITECTURE.md](ARCHITECTURE.md#L1) describes the internal design.
