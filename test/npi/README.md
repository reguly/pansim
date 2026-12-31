# Closure-rule (intervention) regression tests

## Golden-output regression (`run_golden.sh`)

Runs every scenario in `scenarios.tsv` with a fixed seed (and `--workQuarantine site`, the behaviour at the time of the references) and compares the result with the references in `reference/<backend>/`:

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
| `npi_reader` | `readerTests.cpp`: 152 checks of reading and validating both rule formats. `npiReaderTests FILE...` instead checks that rule files can be read. | any |
| `npi_golden_cpu` | `run_golden.sh ... cpu`: 34 scenarios against stored outputs, byte for byte. | CPU |
| `npi_repro_gpu` | `run_golden.sh ... gpu --repro --only "norules\|hu_default\|hu_jun6"`: portable GPU bit-reproducibility check (runs each scenario twice and compares stdout and agent stats JSON). | GPU, `GPU_ATOMICS=OFF` |
| `npi_golden_gpu` | `run_golden.sh ... gpu`: 34 scenarios against stored `sm_89`/CUDA 12.0 GPU references (labels `gpu_ref;slow`, about 15 minutes). | GPU, `GPU_ATOMICS=OFF` |
| `npi_golden_cpu_typed` | `run_golden.sh ... cpu --convert-v2`: the same scenarios with the rule files converted to typed rules. | CPU |
| `npi_examples` | `run_examples.sh`: every file in `inputConfigFiles/interventions/` runs for a week. | any |
| `npi_behaviour` | `behaviour/run_behaviour.py`: 43 tests of agent positions on a fixture population (one uses its own agent types, with a gap between two activities, so that agents wait at a public space). | CPU and GPU (`--gpu` only for `GPU_ATOMICS=ON` builds) |

**Back ends.** CPU runs with `--threads 1` and GPU runs built with `GPU_ATOMICS=OFF` are reproducible bit for bit, and each has its own references (`reference/cpu`, `reference/gpu`; they draw random numbers differently). Until commit `97ebfab` neither GPU runs nor multi-threaded CPU runs were reproducible: two of three concurrent GPU runs of the same seed differed within the first week. The causes were races on location quarantine flags inside the movement step, a timing-dependent float summation order in the non-atomic per-location reduction (which also scattered stale values into location 0), and a non-atomic stay-home-with-children selection on CPU threads. Multi-threaded CPU runs are reproducible for a fixed number of threads (each thread has its own random stream). GPU builds with `GPU_ATOMICS=ON` remain non-reproducible by design. Pass `--allow-cudart-unloading` to `run_golden.sh` only when comparing pre-`3484343` GPU binaries that aborted at exit. Stored GPU references depend on the GPU architecture and CUDA toolkit (`sm_89`, CUDA 12.0), so `npi_repro_gpu` tests GPU reproducibility portably on any GPU while `npi_golden_gpu` checks the stored references explicitly.

### Scenarios

| Scenario | What it covers |
|---|---|
| `norules`, `emptyrules` | No rule / one rule that never fires. |
| `hu_default`, `hu_default_noclosures` | `inputConfigFiles/closureRules.json`, with and without `--enableClosures 0` (which disables generic closures only). |
| `hu_jun6` | The 28-rule Hungarian file with the arguments of `scripts/runtest.sh`. (`--variantSimilarity` and `--variantSimilarMultiplier` get 7 values; the script passed 6 for 7 variants, which left an array entry uninitialised and is now an error, commit `da8e0dd`.) |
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

The `.json.sha256` files in `reference/gpu` are older than the member `otherDeathTime` of `--outAgentStat` (December 2026) and need a card of the type `sm_89` to be written again; since the correction of tests and quarantine of December 2026 its stdout files are out of date too, so `npi_golden_gpu` fails until they are written again. The `reference/cpu` ones are up to date.

Every scenario was checked to switch its rule on and off within the 30 weeks and to differ from `norules` (except `emptyrules`).

Scenarios whose fourth column names another scenario are compared with that scenario's reference and are never updated themselves.

### Updating references

References may only change in a commit whose purpose is a behaviour change. Regenerate with `--update` and list in the commit message which scenarios changed and why:

```
test/npi/run_golden.sh build/cpu/panSim cpu --update --only 'scenario_a|scenario_b'
```

The CPU references were first produced by the unmodified `origin/main` binary at commit `ccc3d03` (g++ 12.4, OpenMP, `--threads 1`). Commits that changed them on purpose: `cebbaa1` (curfew morning hold: curfew_evening, curfew_midnight, curfew_chain), `d0fb5fc` (school fallback: school_age, school_age_overlap, hu_default, hu_default_noclosures, missing_threshold2, hu_jun6) `97ebfab` (quarantine flags read as at the start of the step: all scenarios), `66b83a3` (pupils tested only for a case at their school or in their class: all scenarios), `63f7923` (vaccination levels in the documented order: all scenarios) and `d8ab049` (contacts of cases found by a test are tested: expose_mutation, hu_default, missing_threshold2, testing_prob on CPU, 19 of 27 references on GPU). The correction of three old faults of tests and quarantine (care-home staff is tested, a negative test does not end a quarantine, a case found in quarantine puts the household into quarantine; December 2026) changed all CPU references. After it the curfew scenarios changed again (exempt workers are no longer held from midnight): curfew_evening, curfew_midnight, curfew_chain, hu_default, hu_default_noclosures, missing_threshold2, hu_jun6; and the same ones once more when nobody was held from midnight any longer. The GPU references were first produced after `97ebfab` (CUDA 12.0, sm_89, `GPU_ATOMICS=OFF`), changed with the last three commits above, and reproduced by a second run. The CPU references changed again with `38933d3` (an adult stays home only for children under 14, no longer for those of 14: all scenarios; in 19 of the 27 stored outputs only the column `HOM` changes). The split of the age band 30-59 into decades (matrices, December 2026) changed all stored outputs except hu_jun6, which has its own matrices; the program itself gives the old outputs with the old matrices.

`tools/compare_stdout.py OLD.stdout NEW.stdout` summarises how two statistics tables differ (first differing day, cumulative infections, peak).

## Behaviour tests (`behaviour/`)

`make_population.py` builds a 3,000-agent population with known attributes: ages by agent type (agents 65 and over exist), preconditions, households, workplaces of which 30% are essential, schools with classrooms. It writes `agents.json`, `locations.json` and `meta.json`. `run_behaviour.py PANSIM [--gpu]` runs PanSim on it for two weeks with `--dumpLocationAgentList`, rules active on days 3-9, vaccination off. It checks agent positions step by step against a run without rules from the same seed. Tests with a regional scope write a regions file in which even-numbered locations are in region A, odd-numbered ones in B, and all in AB:

| Test | Main assertion |
|---|---|
| curfew 00:00-05:00 | nobody away from home (or hospital) 00:00-05:00; share at home at 10:00 as without rules |
| curfew 20:00-05:00, `exemptAgentTypes` default / `[]` | only afternoon-shift workers out after 21:00, and with `[]` nobody |
| curfew 20:00-05:00, exempt workers with one and with three workplaces | they work as many hours as without the curfew, in the morning, in the evening and in the whole day |
| curfew 20:00-05:00, nobody exempt, agents whose schedule covers the day from midnight | they are out as long as without the curfew 5:00-7:00 and 7:00-10:00; nobody out 20:00-05:00, the first night included |
| the same curfew and closed shops, exempt workers with an open and a closed workplace | they work as many hours in the open one as without the curfew, whichever of the two is listed first |
| `closeLocations` [4] | with `enforceForWorkers` nobody at non-essential workplaces, essential ones still staffed; without it workers still go |
| `teleworking` 0.3 | the hashed 30% never at work; non-essential attendance about 0.7, essential about 1 |
| `stayHome` 65+ | no agent 65+ outside home, hospital, doctor; under-65s unaffected |
| `stayHome` age and preconditions | only agents matching both selectors stay home |
| `accessCertificate` | nobody unvaccinated enters; with `vaccinatedOrRecovered`, only recovered agents enter |
| `capacityLimit` 0.5 | occupancy 0.40-0.65 of normal; essential locations exempt |
| `masks` 0.2 | fewer infections than without rules for 3 of 3 seeds |
| overlapping typed closures / school limits | combined as most restrictive, also after one rule ends |
| `schoolAgeLimit` 14 with pupils of 14, 13 with pupils of 13 | with pupils of 14 the adults of the household work as without the rule; with pupils of 13 one of them stays at home |
| `openingHours` [5, 6] 22:00-06:00 | nobody there in the window; occupancy before 21:00 as without rules |
| `closeLocations` with `scope` | closed in region A, open in B; a location with several codes is in the scope of each |
| `stayHome` 65+ with `scope` and `adherence` 0.5 | complying agents living in A stay home; non-compliers and agents living in B go out; about half comply |
| `curfew` with `scope` and `adherence` 0.7 | complying agents living in A home 21:00-05:00, the first night included; others not held |
| two curfews at once, 20:00 in A and 22:00 in B | agents living in A home from 20:00, agents living in B out until 22:00, everybody home after 22:00 |
| `stayHome` `vaccinated: false`, vaccination on | never-vaccinated agents stay home; vaccinated agents go out |
| `--testingProbabilities` with a school value only | no tests while nobody was diagnosed; after a first case all other members of the class are tested, nobody else |
| `--immunizationOrder` / `--vaccinationGroupLevel`, one of the ten groups at a time | exactly the members of that group are vaccinated |
| `--immunizationsPerWeek`, 15 weeks | first doses go on every day until the end, also when doses are planned for day 90 of the run |
| `--quarantinePolicy` 2 and 3, one case at 14 kinds of place, with `--workQuarantine` `site` and `contacts` | who stays away: care homes, prisons, hospitals, wards, GPs, shops, shift work, ordinary and essential workplaces; a case among staff, residents or patients |
| `--workContacts` and rule `workContacts`, sites of 5, 50 and 1,000 workers with 0 to 3 cases | the number of others in quarantine is K r per case within 3 standard errors; exactly the people the hash gives; also essential sites; shops only with `otherWorkplaces`; after the rule the options hold; `--workQuarantine site`: everybody |
| `--staffReturnTests` 4,6,10, staff who live with a case, a PCR test that misses half of the infected | in care homes, hospitals and wards the healthy ones are back at work on day 6 of the quarantine, those found infected are not, missed ones are; GPs and ordinary workplaces: nobody returns early |
| the same option, a contact at work whose housemate is found ill two days later, contacts at work staying at home for 10 and for 14 days | the days of the tests count from the case at home: back on day 6 after it; without the option when both quarantines are over |
| two tests of contacts at work who are in quarantine, a PCR test that misses half of the infected | a negative test changes nothing; whoever is found ill puts the household into quarantine from the day of the test |
| `--testingProbabilities` with a value for care homes only | the staff of care homes is tested with that probability, nobody else |
| `--quarantinePolicy` 3 and 4, schools without classrooms in the file | level 3: two classes close; level 4: their whole school closes, others stay open |
| `--quarantinePolicy` 4, cases in two classes on different days | one class closed: the other classes stay open; from the day after the second case the whole school is closed |
| `--testingProbabilities` with a home value | the day after a test finds cases, the given share of the members of their households is tested, nobody else |
| `--variantHospAgeScaling`, 0 in every other age band and a very large value in the others, and the reverse | of the men with symptoms nobody or everybody goes to hospital, from the first to the last year of age of each of the nine bands |

Most tests also check that positions are identical to the run without rules before day 3 (skipped with `--gpu`, for builds whose runs are not reproducible). Days 3-4 and 10-11 are a weekend with the default start day, so the school tests use other days. The GPU run of these tests found the hospital-admission problem of midnight curfews fixed in `68c8fa4`.

## Examples (`run_examples.sh`)

Runs each file in `inputConfigFiles/interventions/` for a week on 2,000 random agents and requires exit status 0 and the daily statistics table. (Until commit `b564511`, an error found while the simulation was set up, e.g. an unknown agent type in a rule, exited with status 0.)
