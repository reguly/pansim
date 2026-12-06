# Closure-rule (intervention) regression tests

## Golden-output regression (`run_golden.sh`)

Runs every scenario in `scenarios.tsv` with a fixed seed and compares the result with the references in `reference/<backend>/`:

- stdout, byte for byte, after removing the profiling timer lines (`... seconds`), which change from run to run. Runs use `--diags 1`, so stdout also records every rule switching on and off.
- the SHA-256 of the `--outAgentStat` JSON (12 MB per run, too large to store).

Base arguments: `--seed 1234 -w 30 -n 20000 -N 4000 --diags 1`, plus `--threads 1` on CPU. The population is the random one built from `inputConfigFiles/configRandom.json`, so no input files outside the repository are needed.

```
test/npi/run_golden.sh build/cpu/panSim cpu                 # about 1 minute with 12 jobs
test/npi/run_golden.sh build/cpu/panSim cpu --convert-v2    # the same scenarios, rule files converted to typed rules
test/npi/run_golden.sh build/cpu/panSim cpu --only 'curfew_.*' --keep /tmp/golden
```

Through CTest (build with `-DENABLE_TESTING=ON`; `ctest -L npi` runs all of them):

| Test | What | Back end |
|---|---|---|
| `npi_reader` | `readerTests.cpp`: 131 checks of reading and validating both rule formats. `npiReaderTests FILE...` instead checks that rule files can be read. | any |
| `npi_golden_cpu` | `run_golden.sh ... cpu`: 34 scenarios against stored outputs, byte for byte. | CPU |
| `npi_golden_cpu_typed` | `run_golden.sh ... cpu --convert-v2`: the same scenarios with the rule files converted to typed rules. | CPU |
| `npi_examples` | `run_examples.sh`: every file in `inputConfigFiles/interventions/` runs for a week. | any |
| `npi_behaviour` | `behaviour/run_behaviour.py`: 12 tests of agent positions on a fixture population. | CPU; GPU with `--gpu` |

**Only the CPU back end can be compared byte for byte.** GPU runs of the same binary, seed and input differ from run to run, even with `GPU_ATOMICS=OFF`. This was measured on `origin/main` `ccc3d03`: two runs of each of the 27 scenarios on an RTX 4050 all differed, first by one agent in the `H` and `HOM` columns within the first three weeks, and the trajectories then drift apart. A likely cause (not verified) is that the movement kernel lets several agents write the state of one location in the same step (e.g. `quarantineAgent` sets `locationQuarantineUntilPtr[home]`); on one CPU thread those writes are ordered, on the GPU they race. The script still supports `gpu` (separate references, and it accepts the exit-time `cudaErrorCudartUnloading` abort of GPU binaries before commit `3484343`), but GPU changes are checked statistically, not with this script.

### Scenarios

| Scenario | What it covers |
|---|---|
| `norules`, `emptyrules` | No rule / one rule that never fires. |
| `hu_default`, `hu_default_noclosures` | `inputConfigFiles/closureRules.json`, with and without `--enableClosures 0` (which disables generic closures only). |
| `hu_jun6` | The 28-rule Hungarian file with the arguments of `scripts/runtest.sh`, except that `--variantSimilarity` and `--variantSimilarMultiplier` get 7 values instead of 6. With 6 values for 7 variants, `immunization.h:204-207` leaves the 7th entry of a local array uninitialised, and the 7th `IMM` column changes from run to run even with `--threads 1`. |
| `masks`, `masks_removal` | Legacy `Masks` with 0.8 and 1.25. |
| `curfew_evening`, `curfew_midnight`, `curfew_chain` | `Curfew` 20:00-05:00; 00:00-05:00 (confines agents all day in legacy PanSim); three consecutive windows. |
| `holiday`, `quarantine_immune`, `lockdown_nonvacc`, `quarantine_policy` | The corresponding named rules. |
| `school_age`, `school_age_overlap` | `SchoolAgeRestriction`, alone and two overlapping rules. |
| `expose_mutation` | `ExposeToMutation` to variant 1. |
| `reduce_movement`, `reduce_movement_overlap` | `ReduceMovement`, alone and overlapping. |
| `testing_prob` | `TestingProb`. |
| `close_venues`, `close_nine_types`, `close_work`, `close_school_types` | Generic closures: venues; the maximum of 9 types; the work type (no effect on workers in legacy PanSim); schools and classrooms. |
| `trigger_hospitalized`, `trigger_newdead` | Closures switched by the two epidemic-state triggers. |
| `missing_threshold2` | `closureRules.json` with `threshold2` removed from every rule, as in files written before that member existed. |
| `inert_*` (7) | Typed rules that are active but have no effect (teleworking share 0, capacity share 1, masks multiplier 1, stay-home with no target or with every type allowed, certificate or closure on an unused type). Compared with the `norules` reference (fourth column of `scenarios.tsv`), ignoring the rules' own switch messages: the new movement code must change nothing when it has nothing to do. |

Every scenario was checked to switch its rule on and off within the 30 weeks and to differ from `norules` (except `emptyrules`).

Scenarios whose fourth column names another scenario are compared with that scenario's reference and are never updated themselves.

### Updating references

References may only change in a commit whose purpose is a behaviour change. Regenerate with `--update` and list in the commit message which scenarios changed and why:

```
test/npi/run_golden.sh build/cpu/panSim cpu --update --only 'scenario_a|scenario_b'
```

The references were first produced by the unmodified `origin/main` binary at commit `ccc3d03` (g++ 12.4, OpenMP, `--threads 1`). Commits that changed them on purpose: `cebbaa1` (curfew morning hold: curfew_evening, curfew_midnight, curfew_chain) and `d0fb5fc` (school fallback: school_age, school_age_overlap, hu_default, hu_default_noclosures, missing_threshold2, hu_jun6).

`tools/compare_stdout.py OLD.stdout NEW.stdout` summarises how two statistics tables differ (first differing day, cumulative infections, peak).

## Behaviour tests (`behaviour/`)

`make_population.py` builds a 3,000-agent population with known attributes: ages by agent type (agents 65 and over exist), preconditions, households, workplaces of which 30% are essential, schools with classrooms. It writes `agents.json`, `locations.json` and `meta.json`. `run_behaviour.py PANSIM [--gpu]` runs PanSim on it for two weeks with `--dumpLocationAgentList`, rules active on days 3-9, vaccination off. It checks agent positions step by step against a run without rules from the same seed:

| Test | Main assertion |
|---|---|
| curfew 00:00-05:00 | nobody away from home (or hospital) 00:00-05:00; share at home at 10:00 as without rules |
| curfew 20:00-05:00, `exemptAgentTypes` default / `[]` | only afternoon-shift workers out after 21:00, and with `[]` nobody |
| `closeLocations` [4] | with `enforceForWorkers` nobody at non-essential workplaces, essential ones still staffed; without it workers still go |
| `teleworking` 0.3 | the hashed 30% never at work; non-essential attendance about 0.7, essential about 1 |
| `stayHome` 65+ | no agent 65+ outside home, hospital, doctor; under-65s unaffected |
| `stayHome` age and preconditions | only agents matching both selectors stay home |
| `accessCertificate` | nobody unvaccinated enters; with `vaccinatedOrRecovered`, only recovered agents enter |
| `capacityLimit` 0.5 | occupancy 0.40-0.65 of normal; essential locations exempt |
| `masks` 0.2 | fewer infections than without rules for 3 of 3 seeds |
| overlapping typed closures / school limits | combined as most restrictive, also after one rule ends |

Most tests also check that positions are identical to the run without rules before day 3 (skipped with `--gpu`, since GPU runs are not reproducible). Days 3-4 and 10-11 are a weekend with the default start day, so the school tests use other days. The GPU run of these tests found the hospital-admission problem of midnight curfews fixed in `68c8fa4`.

## Examples (`run_examples.sh`)

Runs each file in `inputConfigFiles/interventions/` for a week on 2,000 random agents and requires the daily statistics table. The exit status alone is not enough: an error found while the simulation is set up (e.g. an unknown agent type in a rule) prints a message, skips the run and exits with status 0. That has been so since before this work.
