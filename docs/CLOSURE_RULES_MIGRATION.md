# Closure rules: what changed, and moving to typed rules

This note is for anyone with existing closure-rule files or calibrated runs. Reference: `docs/INTERVENTIONS.md`. Plan and decisions: `docs/NPI_EXTENSION_PLAN.md`.

## 1. Do existing files still work?

Yes. A rule without a `type` member is a legacy rule and is read and applied as before. The list of special legacy names is frozen, so a file that uses a name of a new intervention (e.g. `Capacity`) as the label of a closure still closes locations. All 104 closure-rule files on the development machine (1,970 rules, tracked and untracked) are read without error by the new reader (`npiReaderTests <files>`).

Differences you may see:

| Change | Who is affected | Commit |
|---|---|---|
| A rule without `threshold2` reads it as 0 and prints one warning per file. Before, this was undefined behaviour; the old binary also read 0 in a test. | 590 rules in older files. | `41f3aea` |
| A missing member other than `threshold2`, `parameter` or `locationTypesToClose`, or a value of the wrong JSON type (e.g. `"threshold": "49"`), is now an error that names the rule and member. Before, it was undefined behaviour or silently 0. | No known file. | `41f3aea` |
| A legacy rule with a `scope` or `adherence` member is an error (these exist only for typed rules; a legacy rule would ignore them). | No known file. | phase 3 |
| After a curfew ends, agents are no longer held at their location until the old curfew end every morning (L6). | Runs in which a `Curfew` rule ends. | `cebbaa1` |
| When the school age limit refuses a school trip and the agent draws another activity, that activity is checked on its own; before, it was always treated as closed (L10). | Runs with `SchoolAgeRestriction` (both Hungarian files). | `d0fb5fc` |
| An agent with 30 to 60 minutes before its next activity waits at home instead of at its public space (type 1) while that public space is closed; before, closing type 1 had no effect on waiting agents (L19). | Runs with a rule closing type 1. None of the Hungarian files closes it. | `d9aad89` |
| CPU runs with more than one thread: the agent lists of the first locations were read from the previous step when location 0 was empty. | Multi-threaded CPU runs. | `7a0cee4` |
| GPU builds with `GPU_ATOMICS=OFF` exit with status 0 instead of aborting at exit. | Scripts checking the exit status. | `3484343` |
| Runs are reproducible again on GPU (`GPU_ATOMICS=OFF`) and with several CPU threads. Within one step, agents now read location quarantine flags as they were at the start of the step, so an agent no longer sees a quarantine set earlier in the same step by a lower-numbered agent (it is quarantined at its next movement decision). Over 10 seeds no outcome changed significantly (cumulative infections, peak, quarantine-days, deaths; commit message has the intervals). | All runs, by trajectory; not by outcome. | `97ebfab` |
| An error found while the simulation is set up (e.g. an invalid rule) exits with status 1; it exited with 0. | Scripts checking the exit status. | `b564511` |
| Fewer `--variantSimilarity`, `--variantSimilarMultiplier`, `--diseaseProgressionScaling` or `--diseaseProgressionDeathScaling` values than variants is an error; the missing entries used to be uninitialised memory. `scripts/runtest*.sh` passed 6 values for 7 variants. | Command lines with short lists. | `da8e0dd` |

### Measured effect of the behaviour fixes

On the regression scenarios (20,000 random agents, 30 weeks, seed 1234, one CPU thread), each changed scenario is identical to the old binary until the fix first acts, and diverges afterwards. The end-of-run figures come from a single seed: they combine the effect of the fix with ordinary divergence of two stochastic runs, and are not effect sizes.

| Fix | Scenario | First differing row of the daily table | Cumulative infections, old -> new |
|---|---|---|---|
| L6 curfew hold | `curfew_evening` (20:00-05:00, days 20-79) | 81 | 12,946 -> 12,291 (-5.1%) |
| | `curfew_midnight` (00:00-05:00, days 20-39) | 41 | 12,974 -> 11,680 (-10.0%) |
| | `curfew_chain` (three windows, days 20-79) | 81 | 13,030 -> 13,017 (-0.1%) |
| L10 school fallback | `school_age` (limit 14 from day 20) | 21 | 12,202 -> 12,775 (+4.7%) |
| | `school_age_overlap` | 21 | 12,466 -> 12,658 (+1.5%) |
| | `hu_default` (`closureRules.json`) | 50 | 11,313 -> 11,707 (+3.5%) |
| | `hu_default_noclosures` | 50 | 11,657 -> 11,898 (+2.1%) |
| | `missing_threshold2` | 50 | 10,579 -> 10,586 (+0.1%) |
| | `hu_jun6` (`closureJun6_...earlier8.json`) | 50 | 11,450 -> 11,396 (-0.5%) |
| L19 public space | `close_nine_types` (types 1, 5-10, 22, 44 from day 20) | 41 | 11,181 -> 10,877 (-2.7%) |

Rows are counted from 0, one per simulated day (`test/npi/tools/compare_stdout.py`). For L6 and L10 the first difference is the row after the fix first acts. For L19 it comes 21 days after the closure starts: with the stock agent types, activity windows mostly follow each other without gaps, so few agents ever wait at a public space, and moving them home first changes the daily table on day 41 (on GPU, day 79: 10,825 -> 10,811). The behaviour test `t_close_public` shows the fix acting from the first day, with agent types that have such a gap.

All other scenarios are byte-identical (for L19, on CPU and GPU). **Calibrations made with the Hungarian files should be re-checked.** Both files use `SchoolAgeRestriction`, so the L10 fix changes their results. The 28-rule file's last curfew ends on day 219, so the L6 fix also changes runs longer than 219 days.

## 2. Converting a legacy file

```
python3 tools/closure_rules_upgrade.py old.json new.json [--strict] [--work-type 4]
```

The converter writes the typed rules that reproduce each legacy rule exactly:

- the `parameter` string is converted to numbers as PanSim converts it (6 significant digits, then `std::stod` / `std::stoi`);
- closures that list the work type get `"enforceForWorkers": false`, since legacy closures never kept workers home;
- `quarantinePolicy` and `testingProbabilities` get `"revertOnEnd": false`, since legacy rules never reverted.

It lists on stderr every case where the typed file can behave differently; `--strict` then refuses to write it (exit status 3):

- two rules of one kind active on the same day, or one ending on the day another starts while listed after it. Typed rules combine them (most restrictive wins); legacy rules let the last switch win, so the result depends on file order;
- two rules of one kind triggered by epidemic state, which cannot be checked in advance;
- a curfew whose window lies inside one day, which legacy rules turn into an all-day confinement.

Both Hungarian files convert without such a case, and the converted files give byte-identical output: `inputConfigFiles/interventions/closureRules_typed.json` and `..._earlier8_typed.json`. The test `npi_golden_cpu_typed` converts every regression scenario and checks this. The only comparison not made byte for byte is the `--diags` line `Changing testing rates to ...`: typed rules print the numbers with `%g`.

## 3. Field mapping

| Legacy | Typed |
|---|---|
| `name` (special names) | `type`: `Masks` -> `masksLegacy`, `Curfew` -> `curfew`, `HolidayMode` -> `holidayMode`, `QuarantineImmune` -> `quarantineImmune`, `LockdownNonvacc` -> `lockdownNonImmune`, `QuarantinePolicy` -> `quarantinePolicy`, `SchoolAgeRestriction` -> `schoolAgeLimit`, `ExposeToMutation` -> `seedVariant`, `ReduceMovement` -> `reduceMovement`, `TestingProb` -> `testingProbabilities`; any other name -> `closeLocations` with `name` kept as the label |
| `conditionType: afterDays`, `threshold`, `openAfter`, `closeAfter: -1` | `trigger: {type: dateRange, startDay, durationDays}` |
| `conditionType: hospitalizedFraction` / `newDeadFraction`, `threshold`, `closeAfter`, `threshold2`, `openAfter` | `trigger: {type, on, onAfterDays, off, offAfterDays}` |
| `parameter` | `multiplier`; `from` / `until` (`"HHMM-HHMM"` -> `"HH:MM"`); `level`; `minAgeExcluded`; `fraction`; the six named testing probabilities |
| `threshold2` of `ExposeToMutation` | `variant` |
| `locationTypesToClose` | `locationTypes` (no limit of 9) |

## 4. Interventions that exist only as typed rules

`masks` (setting-scoped), `teleworking`, `stayHome`, `accessCertificate`, `capacityLimit`, `openingHours`, and the typed options `enforceForWorkers`, curfew windows inside one day, `exemptAgentTypes`, `revertOnEnd`, `includeEssential`, a regional `scope` (with `--regions`) and `adherence`. See `docs/INTERVENTIONS.md` sections 3 and 5.

`masks` has an unmasked baseline. A calibration that absorbed the effect of masks (the Hungarian one: its `Masks` rule 1.25 from 7 March 2022 models mask removal) must be redone before `masks` replaces `masksLegacy`.

## 5. Relation to the AURORAI toolkit patch

`AURORAI_NPI_Toolkit/pansim_patch/pansim_npi_extension.patch` is superseded and should not be applied. Its rules map as follows:

| Patch rule (by name) | Typed rule |
|---|---|
| `WorkplaceClosureSemantics` | `closeLocations` with `enforceForWorkers` (default) |
| `Curfew` 00:00-05:00 fix | `curfew` |
| `MasksSetting` | `masks` |
| `Teleworking` | `teleworking` (essential workplaces now exempt) |
| `StayHomeAge`, `StayHomeRiskGroup` (threw) | `stayHome` with `target` (risk groups: `preconditions`) and `allowLocationTypes` |
| `AccessCertificate` `"immune"` | `accessCertificate` `"vaccinated"`; `immunizationTimestamp` is set by vaccination only, so the patch's "immune" meant vaccinated. `"vaccinatedOrRecovered"` also admits recovered agents, as the Hungarian certificate did. |
| `Capacity` share / `m2:` / max persons | `capacityLimit` `share`; `maxPersons` / `m2PerPerson` rejected |
| `HomeVisits`, `PublicTransport` | rejected with the reason |
