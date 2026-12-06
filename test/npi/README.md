# Closure-rule (intervention) regression tests

## Golden-output regression (`run_golden.sh`)

Runs every scenario in `scenarios.tsv` with a fixed seed and compares the result with the references in `reference/<backend>/`:

- stdout, byte for byte, after removing the profiling timer lines (`... seconds`), which change from run to run. Runs use `--diags 1`, so stdout also records every rule switching on and off.
- the SHA-256 of the `--outAgentStat` JSON (12 MB per run, too large to store).

Base arguments: `--seed 1234 -w 30 -n 20000 -N 4000 --diags 1`, plus `--threads 1` on CPU. The population is the random one built from `inputConfigFiles/configRandom.json`, so no input files outside the repository are needed.

```
test/npi/run_golden.sh build/cpu/panSim cpu            # about 1 minute with 12 jobs
test/npi/run_golden.sh build/gpu/panSim gpu            # about 13 minutes (GPU_ATOMICS=OFF is required)
test/npi/run_golden.sh build/cpu/panSim cpu --only 'curfew_.*' --keep /tmp/golden
```

Through CTest: `npi_golden_cpu` (CPU build with `-DENABLE_TESTING=ON`) and `npi_golden_gpu` (GPU build with `-DGPU_ATOMICS=OFF`, label `slow`).

The CPU and GPU back ends draw random numbers differently, so they have separate references. The GPU references need `GPU_ATOMICS=OFF`, the only deterministic GPU configuration. GPU binaries of that configuration built from `origin/main` up to `ccc3d03` abort at exit, after all output is written (`CUDA free failed: cudaErrorCudartUnloading`: static buffers in `Util` are freed after the CUDA runtime unloads). The script accepts exactly that failure when the run finished, so such binaries can still be checked.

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

Every scenario was checked to switch its rule on and off within the 30 weeks and to differ from `norules` (except `emptyrules`).

### Updating references

References may only change in a commit whose purpose is a behaviour change. Regenerate with `--update` and list in the commit message which scenarios changed and why:

```
test/npi/run_golden.sh build/cpu/panSim cpu --update
test/npi/run_golden.sh build/gpu/panSim gpu --update
```

The references in this directory were produced by the unmodified `origin/main` binary at commit `ccc3d03` (CPU: g++ 12.4, OpenMP; GPU: CUDA 12.0, sm_89, `GPU_ATOMICS=OFF`).
