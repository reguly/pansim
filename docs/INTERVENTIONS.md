# Interventions (closure rules): reference

A closure-rule file (`--closures`, default `inputConfigFiles/closureRules.json`) lists the interventions of a run. It has the form `{"rules": [ ... ]}`. Each rule is either:

- a **typed rule**, which has a `type` member. This is the format described here. Its members are named and typed, it is validated when the file is read, and it gives access to every intervention; or
- a **legacy rule**, which has no `type` member and is read exactly as before (section 8). Existing files keep working unchanged.

The two formats can be mixed in one file, except that all rules of one kind must use the same format. `tools/closure_rules_upgrade.py` converts a legacy file to typed rules (`docs/CLOSURE_RULES_MIGRATION.md`).

Example files, one per type: `inputConfigFiles/interventions/`. Implementation: `src/IO/dataProviders/closureRulesReader.cpp` (reading and validation), `include/policies/closurePolicies.h` (switching rules on and off, combining them), `include/policies/movementPolicies.h` and `include/policies/npiMovement.h` (effect on movement).

## 1. A typed rule

```json
{
  "type": "closeLocations",
  "name": "restaurants and venues closed",
  "trigger": { "type": "dateRange", "startDay": 49, "durationDays": 400 },
  "locationTypes": [5, 6, 22, 44]
}
```

| Member | Required | Meaning |
|---|---|---|
| `type` | yes | The intervention (section 3). An unknown type is an error that lists the known ones. |
| `name` | no | A label for messages (`--diags 1`). It never changes behaviour. Default: the type. |
| `trigger` | yes | When the rule is active (section 2). |
| `scope` | no | `{"regions": ["code", ...]}`: the rule acts only in these regions (section 5). For `closeLocations`, `masks`, `accessCertificate`, `capacityLimit`, `openingHours`, `stayHome`, `teleworking`, `curfew`. |
| `adherence` | no | Share of targeted agents who comply, in [0, 1], default 1 (section 5). For `stayHome`, `curfew`, `accessCertificate`. |
| type-specific members | per type | See section 3. Unknown members are errors (a typo cannot be silently ignored); members whose name starts with `_` (e.g. `_comment`) are ignored. |

Numbers are JSON numbers, times are `"HH:MM"` strings, lists of location types are arrays of type ids (0-63; ids in `locationTypes.json`). Every check happens when the file is read, before the simulation starts. An error names the file, the rule's position and `name`, and the member.

## 2. Triggers

Rules are evaluated every midnight. Day 0 is the first simulated day.

| `trigger.type` | Members | Active |
|---|---|---|
| `dateRange` | `startDay` (integer >= 0), `durationDays` (integer >= 1) | on days `startDay` ... `startDay + durationDays - 1` |
| `dateRange` with dates | `from`, `to` (`"YYYY-MM-DD"`); `to` may be missing | from the day `from` to the day `to`, both included; without `to` until the end of the run. Needs a date as `--startDate`. A rule that began before the run is in force from day 0. All `dateRange` rules of a file must be written in the same way: days or dates |
| `always` | none | for the whole run |
| `hospitalizedFraction` | `on`, `onAfterDays`, `off`, `offAfterDays` | switches on when the share of agents in a hospital state (`_h` columns) has been above `on` for `onAfterDays` days; switches off when it has been at or below `off` for `offAfterDays` days. `off` must not be above `on`. |
| `newDeadFraction` | as above | as above, for the share of agents who died that day |

## 3. Intervention types

Rules of one kind that are active on the same day are combined; the "Combination" column says how. A rule's effect starts on the day it becomes active, at midnight.

| `type` | Members | What it does | Combination |
|---|---|---|---|
| `closeLocations` | `locationTypes`; `enforceForWorkers` (default `true`) | Closes every non-essential location of the listed types: agents who would go there go to another activity of the same time slot if they have one, otherwise home. Essential locations (`essential: 1` in the locations file) stay open. With `enforceForWorkers`, workers whose work location is of a listed type, in scope, and closed also stay home (regardless of whether that location is type 4, a shop, university, etc.); with `enforceForWorkers: false`, workers keep going to closed locations (as with legacy rules, L8). Closing type 1 also stops agents from waiting there between activities (L19). A warning is printed if a rule closes type 4 with `enforceForWorkers` and no workplace is essential, since then every worker stays home. | A location is closed while any active rule that applies to it (type and scope) closes it; workers stay home while any active rule applying to their closed workplace has `enforceForWorkers: true`. |
| `curfew` | `from`, `until` (`"HH:MM"`); `exemptAgentTypes` (default `[7]`) | Agents go home at `from`, and until `until` every trip they would begin is replaced by staying at home. A window may run over midnight (`20:00`-`05:00`) or lie inside one day (`00:00`-`05:00`). Agents in hospital (COVID or not) and the dead are not affected. Agents of the exempt agent types (IDs in `agentTypes.json`; 7 is the afternoon-shift worker) may stay at or go to their open workplace during the curfew, but nowhere else (exempt agents with no workplace stay home). They keep their ordinary night and morning, and with several workplaces each of them counts. Times are rounded down to the `--deltat` time step (default 10 minutes), and `from` and `until` must fall in different time steps. Every day begins at midnight with a new choice, as without a curfew, so nobody's morning changes. An evening curfew switches on at midnight, so it acts in the night before its first evening too (L18). With `scope`, it applies to agents whose home is in the regions. | Per agent: the active curfew listed last whose scope contains the agent's home, so curfews in different regions apply side by side (a warning is printed when two `dateRange` curfews that can apply to the same agents overlap). |
| `holidayMode` | none | Every day follows the Sunday schedule. | Any active rule. |
| `quarantinePolicy` | `level` 0-4; `revertOnEnd` (default `true`) | Sets the quarantine policy: 0 none, 1 the diagnosed agent, 2 + household, 3 + classroom and contacts at work, 4 + school. When no rule is active any more, the level returns to `--quarantinePolicy` (with `revertOnEnd: false`, the last level stays). | Highest level. |
| `quarantineImmune` | none | Agents immune through vaccination or an earlier diagnosis are quarantined like everybody else. | Any active rule. |
| `lockdownNonImmune` | none | Agents never vaccinated skip every scheduled activity outside home, work included. Hospital stays are not affected, and (as in the legacy rule) short waits in public space between activities are not checked. | Any active rule. |
| `schoolAgeLimit` | `minAgeExcluded` (0-255) | Agents of this age and older do not attend school or classroom. If one of them is under 14, an adult of the household (27-64) stays away from work, as when the school is closed; nobody does for pupils of 14 and over (L21). | Lowest limit. |
| `seedVariant` | `fraction` (0-1), `variant` (index) | Every day while active, each agent susceptible to the variant is infected with it with probability `fraction` x its susceptibility. `variant` must be below the number of `--infectiousnessMultiplier` values. | Each rule seeds on its own. |
| `reduceMovement` | `fraction` (0 to below 1) | In every time slot of every schedule, the chance of each non-home activity is multiplied by `1 - fraction` and the difference moves to staying home. | Largest fraction. |
| `testingProbabilities` | `random`, `home`, `work`, `school`, `hospital`, `nursingHome` (0-1); `revertOnEnd` (default `true`) | Replaces the six testing probabilities. When no rule is active any more they return to `--testingProbabilities` (with `revertOnEnd: false`, the last values stay). | The active rule listed last (warning on overlap). |
| `masksLegacy` | `multiplier` (> 0) | The legacy `Masks` rule: multiplies the infectiousness of every non-home location while active and divides it back afterwards. Kept to reproduce calibrated runs. The Hungarian files use 1.25 from 7 March 2022, i.e. they model mask *removal* against a baseline calibrated with masks. | Each rule multiplies on its own. |
| `masks` | `multiplier` in (0, 1]; `locationTypes` | Multiplies the infectiousness of the listed location types by `multiplier` while active. The baseline is unmasked, so a calibration that absorbed the effect of masks has to be redone before this type is used (the Hungarian calibration is such a case). Infectiousness is recomputed from the values saved when the first `masks` rule switched on, so it returns exactly to them. Cannot be combined with `masksLegacy` or legacy `Masks` rules, or with the `MA*` control flags, which rescale the same values in place. | Lowest multiplier among the rules that apply to the location. |
| `teleworking` | `share` (0-1); `includeEssential` (default `false`) | That share of workers do not go to work. Who they are is fixed per agent by a hash of the agent index, so the same agents stay home every day, and the teleworkers of a smaller share are among those of a larger share. Workers of essential workplaces are exempt unless `includeEssential`. | Largest share. |
| `stayHome` | `target`: any of `ageMin`, `ageMax` (inclusive, 0-255), `preconditions` (ids 0-31, `parameters.json`), `agentTypes` (IDs), `vaccinated` (bool); `allowLocationTypes` (default none) | Targeted agents (all given selectors must match) only go to the allowed location types and home. A trip anywhere else, including a wait in public space between activities, becomes a stay at home. Hospital stays (COVID and non-COVID) are not affected. Selector `vaccinated`: `false` targets agents never vaccinated, `true` agents vaccinated at least once. Examples: `{"ageMin": 65}` with `allowLocationTypes: [12, 14]` (TR, older people); `{"ageMax": 19}` (TR, young people); `{"preconditions": [1, 2, 3, 4]}` (risk groups); `{"vaccinated": false}` (lockdown of the unvaccinated; unlike `lockdownNonImmune` it also covers waits in public space, and it takes `scope` and `adherence`). With `scope`, it applies to agents whose home is in the regions. | Each rule acts on its own targets; an agent targeted by several rules may only go where all of them allow. |
| `accessCertificate` | `locationTypes`; `requires`: `"vaccinated"` (default) or `"vaccinatedOrRecovered"`; `includeEssential` (default `false`) | Only agents vaccinated at least once (or, with `vaccinatedOrRecovered`, also those who have recovered) may enter the listed location types. Others go to another activity or home. Essential locations are exempt unless `includeEssential`. Certificates do not expire, and access by negative test is not modelled (rejected, see section 4). | Most restrictive: each active rule applying to the location checks the visitor; recovery is accepted only when every applicable rule accepts recovery. |
| `capacityLimit` | `locationTypes`; `share` in (0, 1]; `includeEssential` (default `false`) | Each visit to a non-essential location of the listed types is admitted with probability `share`, decided by a hash of (agent, location, day): one agent gets the same answer for one location all day. A refused visit goes to another activity or home, as for a closed location. Measured in the behaviour tests, `share` 0.5 gives about 0.54 of normal occupancy, since refused agents sometimes reach another listed location instead. | Lowest share among the rules that apply to the location. |
| `openingHours` | `locationTypes`; `closedFrom`, `closedUntil` (`"HH:MM"`); `includeEssential` (default `false`) | Locations of the listed actual types are closed every day from `closedFrom` to `closedUntil` (the window may run over midnight, e.g. `23:00`-`06:00`; `closedFrom` and `closedUntil` must fall in different `--deltat` time steps). Nobody arrives during the window (including workers whose workplace has that type); non-quarantined, non-hospitalized agents who are there (and not at their home) when it starts go home and choose their next activity at the next step (preserving any active curfew hold). Essential locations are exempt unless `includeEssential`. Example: HU restaurants closed 23:00-06:00 from 21 September 2020. | Closed while any applicable rule's window is on. |
| `workContacts` | `contactsPerCase` (0 or more); `tracedShare` (0-1, default 1); `days` (default 10); `otherWorkplaces` (default `false`) | How many contacts at work of a case go into quarantine, and for how long, while the quarantine level is 3 or 4 and `--workQuarantine` is `contacts`. On average `contactsPerCase` x `tracedShare` people per case, chosen by a hash. `otherWorkplaces`: also in shops, shift work, GPs, hospitals and wards. See "Contacts at work" in `INPUTS.md`. When no rule is active, `--workContacts` and the options beside it hold. | The active rule listed last (warning on overlap). |

**Essential locations.** `closeLocations`, `teleworking`, `accessCertificate` and `capacityLimit` leave locations with `essential: 1` alone, unless the rule says `includeEssential: true` (`closeLocations` has no such option, as before).

**Random numbers.** `teleworking`, `capacityLimit` and `workContacts` use a counter-based hash (`npi::unitHash`), not the simulator's random-number streams. Adding, removing or changing such a rule therefore does not shift any other random draw. While no typed movement intervention is active, the movement code takes exactly the path it took before these types existed: the golden tests check that rules which are active but have no effect give byte-identical output.

## 4. Rejected types and members

These are refused when the file is read, with a message that gives the reason.

| Rule | Why |
|---|---|
| `homeVisits` | PanSim has no household-to-household visit event; visits are sampled as generic activity types. |
| `publicTransport` | PanSim has no transport location type and no commute leg. |
| `capacityLimit` with `maxPersons` or `m2PerPerson` | An absolute cap needs a deterministic per-location occupancy count inside the parallel movement kernel. Use `share`. |
| `accessCertificate` with any other `requires` (e.g. a negative test) | Testing on entry is not modelled. |

## 5. Regional scope and adherence

**Regions file.** `--regions FILE` gives the regions of locations, one location per line: `locationID,code[;code...]`. Lines starting with `#` are comments, and the first other line may be a header `locationID,...`. A location may belong to several codes, so a hierarchy is written out in full, e.g. `L1234,HU110;HU11;HU1;HU` for a location in NUTS3 HU110. Codes are matched exactly, never by prefix. Locations missing from the file belong to no region. A location ID that is not in the locations file is reported once as a warning and ignored. Example: `inputConfigFiles/interventions/regions_example.csv` with `regional.json`.

**Scope.** `"scope": {"regions": ["HU110", "ES511"]}` restricts a rule to those regions:

- `closeLocations`, `masks`, `accessCertificate`, `capacityLimit`, `openingHours` act on locations in the regions;
- `stayHome`, `teleworking`, `curfew` act on agents whose home is in the regions, wherever they go.

A rule file may use at most 64 distinct codes. Using `scope` without `--regions`, or a code that no location has, is an error. Other types reject `scope`: their state is global in PanSim (holiday mode, school age limit, quarantine policy, testing probabilities, reduced movement). A regional school closure can be written as `closeLocations` of types 3 and 33 with a scope.

**Adherence.** `"adherence": a` makes a rule apply to a share `a` of the agents it targets. Which agents comply is fixed per agent and rule (a hash of the agent index and the rule's position in the file), so the same agents comply every day, and two rules have independent sets of compliers. For `stayHome` and `curfew`, non-compliers behave as without the rule. For `accessCertificate`, non-compliers without a certificate enter anyway (incomplete enforcement). Other types reject `adherence`: a mask mandate's compliance is part of its multiplier, and a teleworking share already is a share.

There is no limit on the number of rules: the active rules of each kind are kept in device memory. The only limit is the 64 distinct region codes per file.

## 6. Interaction with other options

- `--enableClosures 0` disables `closeLocations` rules (and legacy generic closures) only; all other rules still run.
- The control flags of the MATLAB/Python interface (`runForDay` with `TP*`, `PL*`, `CF*`, `SO*`, `QU*`, `MA*`) set the same states as the rules, between midnights. A rule only changes a state when its own result changes, so a flag stays in force until a rule switches that state. `masks` rules and `MA*` flags must not be combined.
- `quarantinePolicy` and `testingProbabilities` rules return to the command-line values (`--quarantinePolicy`, `--testingProbabilities`) when they end, unless `revertOnEnd: false`.

## 7. Determinism and tests

Runs are reproducible bit for bit on CPU (for a fixed number of threads) and on GPU builds with `GPU_ATOMICS=OFF`. Tests (`test/npi/README.md`):

- `npi_reader`: reading and validation of both formats (165 checks).
- `npi_golden_cpu`, `npi_golden_cpu_typed`, `npi_golden_gpu`: 34 scenarios against stored outputs, with legacy rules and with the same files converted to typed rules; inert typed rules against the run without rules.
- `npi_behaviour`: tests of agent positions, step by step, on a fixture population with known attributes, each compared with a run without rules, on CPU and GPU.
- `npi_examples`: every example file runs.
- `dates_unit`, `dates_equal_days`: inputs with dates give the same output as with days, measures stay on their dates when the start moves, unsuitable inputs are refused.

## 8. Legacy rules

A rule without `type` has the eight members `name`, `conditionType`, `threshold`, `threshold2`, `parameter`, `closeAfter`, `openAfter`, `locationTypesToClose`. Other members are ignored, as before, except `scope` and `adherence`: a legacy rule cannot apply them, so they are an error rather than silently national and fully followed. Its `name` selects the intervention: `Masks`, `Curfew`, `HolidayMode`, `QuarantineImmune`, `LockdownNonvacc`, `QuarantinePolicy`, `SchoolAgeRestriction`, `ExposeToMutation`, `ReduceMovement`, `TestingProb`. **Any other name is a generic closure** of `locationTypesToClose` (at most 9 types). This list is frozen: new interventions exist only as typed rules, so that no existing file changes meaning.

| Legacy member | Meaning | Typed equivalent |
|---|---|---|
| `conditionType` | `afterDays`, `hospitalizedFraction`, `newDeadFraction` | `trigger.type` (`dateRange` for `afterDays`) |
| `threshold` | start day / switch-on level | `startDay` / `on` |
| `threshold2` | switch-off level; for `ExposeToMutation` the variant index; unused otherwise. May be missing (read as 0, with a warning). | `off`; `variant` |
| `openAfter` | duration in days / days below `threshold2` before switching off | `durationDays` / `offAfterDays` |
| `closeAfter` | must be -1 for `afterDays` / days above `threshold` before switching on | `onAfterDays` |
| `parameter` | a string read per rule (multiplier, `"HHMM-HHMM"`, age, level, fraction, comma list). A JSON number is converted with 6 significant digits. May be missing (read as `""`). | named members |
| `locationTypesToClose` | generic closure only; ignored by named rules. May be missing (read as `[]`). | `locationTypes` |

Behaviour of legacy rules that typed rules do differently (kept for legacy rules so that calibrated runs are unchanged):

| # | Legacy behaviour | Typed rules |
|---|---|---|
| L1 | Any unknown name is a generic closure. | Unknown `type` is an error. |
| L2 | Rules switch a global state on their own start and end: with two overlapping rules of one kind, the last switch wins, and the end of one rule resets the state even while the other is active. | Combined from all active rules every midnight (section 3). |
| L3 | `QuarantinePolicy` and `TestingProb` never revert when they end. | `revertOnEnd` (default `true`). |
| L5 | A `Curfew` starting at 00:00 confines agents for the whole day. | Windows inside one day are honoured. |
| L7 | The afternoon-shift exemption is hard-coded to agent type 7. | `exemptAgentTypes`. |
| L8 | Closing the work location type does not keep workers home. | `enforceForWorkers` (default `true`). |
| L9 | `Masks` rescales every non-home location; 1.25 in the Hungarian files models mask removal. | `masks` with chosen location types. |
| L11 | `ReduceMovement` rules compose multiplicatively when they overlap. | Largest fraction. |
| L12 | `LockdownNonvacc` blocks every destination, including work. | Same (`lockdownNonImmune`); unchanged. |
| L13 | `--enableClosures 0` disables generic closures only. | Same for `closeLocations`. |
| L14 | Generic closures never close essential locations. | Same. |
| L15 | A numeric `parameter` keeps 6 significant digits. | Numbers are read at full precision. |
| L17 | Until December 2026 the midnight hold of an evening curfew also held agents whose non-COVID hospital stay starts at midnight, until the curfew ended. There is no midnight hold any more (L20). | Same. |
| L20 | Until December 2026 an evening curfew held everybody from midnight to its end, and their day was chosen anew then. With schedules that cover the whole day from midnight this lost much of the morning: in the Hungarian pilot population 6 % of the hours at work (exempt workers, curfew 20:00-05:00), and about 70 % of the visits to food shops between 6:00 and 8:00 (under the Hungarian measures of November 2020, with the same curfew). Now nobody is held: the day begins at midnight as without a curfew, and trips that begin during the curfew are refused where the destination is chosen. | Same. |
| L18 | An evening curfew switches on at midnight. Until December 2026 agents who were out at that midnight were held where they were until the curfew ended; now they go home. The night before the first evening is therefore under the curfew. | Same. |
| L21 | Until December 2026 an adult also stayed away from work for a child of 14 who was quarantined or did not go to school, although the rule was meant for children under 14. With `schoolAgeLimit` 14 (teaching online from year 9 on) this kept one adult of every household with a 14-year-old at home, on all days: in the Hungarian pilot population 1.3 % of all workers. | Same. |
| L22 | Until December 2026 an exempt worker with several workplaces was sent home at the start of a curfew, and held there, if the workplace listed first was closed, even when another one was open. Now one open workplace is enough. | Same. |

Fixed for all rules, legacy included (decision D1 in `docs/NPI_EXTENSION_PLAN.md`; the measured effect on the regression scenarios is in `docs/CLOSURE_RULES_MIGRATION.md`):

- L6: after a curfew ended, every agent was still held at its location until the old curfew end each morning.
- L10: when a school trip was refused by the school age limit and the agent drew an alternative activity, the alternative was always treated as closed.
- L16: a missing member was undefined behaviour (the generic JSON decoder dereferenced an end iterator). Now `threshold2`, `parameter` and `locationTypesToClose` have defaults, and any other missing or wrongly typed member is an error.
- L19: an agent with 30 to 60 minutes before its next activity window waits at its public space (type 1), and that move did not check closures, so closing type 1 never kept anyone from waiting there. Now the agent waits at home while its public space is closed. With the stock agent types such waits are rare, because activity windows follow each other without gaps.
