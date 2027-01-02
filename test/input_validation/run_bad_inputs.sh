#!/usr/bin/env bash
# CLI input-validation checks for bad/good crafted fixtures (GATV port notes).
set -euo pipefail

if [[ $# -ne 1 ]]; then
    echo "usage: $0 <panSim-binary>" >&2
    exit 2
fi

BIN="$(realpath "$1")"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${HERE}/../.." && pwd)"
FIXTURES="${HERE}/fixtures"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

PASS=0
FAIL=0

expect_reject() {
    local label="$1" expected="$2"
    shift 2
    local out="${TMP_DIR}/${label}.out"
    local err="${TMP_DIR}/${label}.err"
    set +e
    (cd "${REPO_ROOT}" && "${BIN}" "$@" >"${out}" 2>"${err}")
    local rc=$?
    set -e
    local combined
    combined="$(cat "${out}" "${err}")"
    if [[ ${rc} -eq 0 ]]; then
        echo "FAIL ${label}: expected non-zero exit code, got 0"
        FAIL=$((FAIL + 1))
        return
    fi
    if echo "${combined}" | grep -q "terminate called"; then
        echo "FAIL ${label}: uncaught exception ('terminate called')"
        FAIL=$((FAIL + 1))
        return
    fi
    if ! echo "${combined}" | grep -Fq "${expected}"; then
        echo "FAIL ${label}: expected output to contain '${expected}', got:"
        echo "${combined}" | head -n 20
        FAIL=$((FAIL + 1))
        return
    fi
    echo "ok   ${label}"
    PASS=$((PASS + 1))
}

expect_accept() {
    local label="$1"
    shift 1
    local out="${TMP_DIR}/${label}.out"
    local err="${TMP_DIR}/${label}.err"
    set +e
    (cd "${REPO_ROOT}" && "${BIN}" "$@" >"${out}" 2>"${err}")
    local rc=$?
    set -e
    if [[ ${rc} -ne 0 ]]; then
        echo "FAIL ${label}: expected exit code 0, got ${rc}; stderr:"
        tail -n 20 "${err}"
        FAIL=$((FAIL + 1))
        return
    fi
    echo "ok   ${label}"
    PASS=$((PASS + 1))
}

BASE_ARGS=(--seed 1 --threads 1 -w 1 -n 10 -N 5 --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json)

# Item A: invalid dayType caught cleanly as CustomErrors (no terminate called)
expect_reject "item_a_bad_day" "MONDAYS is not a valid day." \
    "${BASE_ARGS[@]}" -A "${FIXTURES}/agent_types_bad_day.json"

# Item 1: overlapping schedules for same agent type, WB state, and day
expect_reject "item_1_overlap_schedule" "agent type 3 (OverlapType): two schedules cover WB state W on MONDAY" \
    "${BASE_ARGS[@]}" -A "${FIXTURES}/agent_types_overlap.json"

# Item 11: lowercase location state ("open", "on", "off") accepted
expect_accept "item_11_lowercase_location_state" \
    --seed 1 --threads 1 -w 1 -n 10 --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    -l "${FIXTURES}/locations_lowercase_state.json"

# Item 13: validate h.mm schedule times (9.75 rejected; 9.3 and 0.3 accepted)
expect_reject "item_13_bad_hmm_time" "agent type 1 (BadTimeType): invalid h.mm time for 'start'" \
    "${BASE_ARGS[@]}" -A "${FIXTURES}/agent_types_bad_time.json"

expect_accept "item_13_good_hmm_time" \
    --seed 1 --threads 1 -w 1 --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    -a "${FIXTURES}/agents_minimal.json" -l "${FIXTURES}/locations_lowercase_state.json" \
    -A "${FIXTURES}/agent_types_good_time.json"

# An agent type whose schedule needs a location type the agent has no location for must be
# rejected at load time: it used to be reported and ignored, then segfaulted mid-run.
expect_reject "missing_location_type_rejected" "does not have the following location types: 10" \
    --seed 1 --threads 1 -w 1 --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    -a "${FIXTURES}/agents_minimal.json" -l "${FIXTURES}/locations_lowercase_state.json"

# An age the runtime cannot represent must be refused while reading, so that --savePopulation
# never writes a binary file that PanSim would reject when it loads it back.
expect_reject "age_above_255_rejected" "Age 256 was not defined" \
    --seed 1 --threads 1 -w 1 --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    -a "${FIXTURES}/agents_age_too_high.json" -l "${FIXTURES}/locations_lowercase_state.json" \
    -A "${FIXTURES}/agent_types_good_time.json" --savePopulation "${TMP_DIR}/age_too_high.bin"

if [[ -e "${TMP_DIR}/age_too_high.bin" ]]; then
    echo "FAIL age_above_255_writes_nothing: --savePopulation wrote a file for a population it rejected"
    FAIL=$((FAIL + 1))
else
    echo "ok   age_above_255_writes_nothing"
    PASS=$((PASS + 1))
fi

# Item 16: -P transition_config.json without a directory separator loads from '.'
if (cd "${REPO_ROOT}/inputConfigFiles/progressions_grounded" && \
    "${BIN}" --seed 1 --threads 1 -w 1 -n 10 -N 5 \
        -P transition_config.json \
        -p "${REPO_ROOT}/inputConfigFiles/parameters_grounded.json" \
        -A "${REPO_ROOT}/inputConfigFiles/agentTypes.json" \
        -L "${REPO_ROOT}/inputConfigFiles/locationTypes.json" \
        -c "${REPO_ROOT}/inputConfigFiles/configRandom.json" \
        --closures "${REPO_ROOT}/inputConfigFiles/noRules.json" \
        --immunizationsPerWeek 0 --boostersPerWeek 0 \
        --otherDiseaseRates "${REPO_ROOT}/inputConfigFiles/otherHospitalStays_HU2019.json" \
        --totalHospitalizations /dev/null >"${TMP_DIR}/item16.out" 2>"${TMP_DIR}/item16.err"); then
    echo "ok   item_16_progression_no_slash"
    PASS=$((PASS + 1))
else
    echo "FAIL item_16_progression_no_slash: failed with -P transition_config.json; stderr:"
    tail -n 20 "${TMP_DIR}/item16.err"
    FAIL=$((FAIL + 1))
fi

# --variantHospAgeScaling has nine age bands; a list from before 30-59 was split must not be read as one
row() { local out="" i; for ((i = 0; i < $1; i++)); do out+="1.0,"; done; echo "${out%,}"; }
expect_reject "hosp_age_scaling_old_7_bands" "a list of 7 per variant is from before 30-59 was split" \
    "${BASE_ARGS[@]}" --variantHospAgeScaling "$(row 49)"
expect_reject "hosp_age_scaling_wrong_count" "must have numVariants * 9 entries (got 62)" \
    "${BASE_ARGS[@]}" --variantHospAgeScaling "$(row 62)"
# the same old list with fewer variants, where 7 values a variant are 14
expect_reject "hosp_age_scaling_old_two_variants" "a list of 7 per variant is from before 30-59 was split" \
    "${BASE_ARGS[@]}" --infectiousnessMultiplier 1.0,1.5 --variantHospAgeScaling "$(row 14)"
expect_accept "hosp_age_scaling_9_bands" "${BASE_ARGS[@]}" --variantHospAgeScaling "$(row 63)"
expect_accept "hosp_age_scaling_none" "${BASE_ARGS[@]}" --variantHospAgeScaling none

# Item 8: timezone invariance (TZ=UTC vs TZ=Europe/Budapest) & exact day counts (-w 1 -> 7, -w 30 -> 210)
(cd "${REPO_ROOT}" && TZ=UTC "${BIN}" --seed 1234 --threads 1 -w 30 -n 500 -N 100 \
    --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    2>/dev/null | grep -v -E ' seconds$' > "${TMP_DIR}/item8_utc.out")
(cd "${REPO_ROOT}" && TZ=Europe/Budapest "${BIN}" --seed 1234 --threads 1 -w 30 -n 500 -N 100 \
    --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    2>/dev/null | grep -v -E ' seconds$' > "${TMP_DIR}/item8_bud.out")
if cmp -s "${TMP_DIR}/item8_utc.out" "${TMP_DIR}/item8_bud.out"; then
    echo "ok   item_8_tz_invariant_30w"
    PASS=$((PASS + 1))
else
    echo "FAIL item_8_tz_invariant_30w: TZ=UTC and TZ=Europe/Budapest stdout differ"
    FAIL=$((FAIL + 1))
fi

rows_w30=$(awk -F'\t' '$1 ~ /^[0-9]+$/ {c++} END {print c+0}' "${TMP_DIR}/item8_utc.out")
if [[ "${rows_w30}" -eq 210 ]]; then
    echo "ok   item_8_rows_w30_is_210"
    PASS=$((PASS + 1))
else
    echo "FAIL item_8_rows_w30_is_210: expected 210 data rows, got ${rows_w30}"
    FAIL=$((FAIL + 1))
fi

(cd "${REPO_ROOT}" && TZ=UTC "${BIN}" --seed 1234 --threads 1 -w 1 -n 500 -N 100 \
    --totalHospitalizations /dev/null --closures inputConfigFiles/noRules.json \
    2>/dev/null | grep -v -E ' seconds$' > "${TMP_DIR}/item8_w1.out")
rows_w1=$(awk -F'\t' '$1 ~ /^[0-9]+$/ {c++} END {print c+0}' "${TMP_DIR}/item8_w1.out")
if [[ "${rows_w1}" -eq 7 ]]; then
    echo "ok   item_8_rows_w1_is_7"
    PASS=$((PASS + 1))
else
    echo "FAIL item_8_rows_w1_is_7: expected 7 data rows, got ${rows_w1}"
    FAIL=$((FAIL + 1))
fi

echo "run_bad_inputs: ${PASS} passed, ${FAIL} failed"
[[ ${FAIL} -eq 0 ]]
