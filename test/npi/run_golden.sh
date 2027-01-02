#!/usr/bin/env bash
# Golden-output regression for closure rules (interventions).
#
# Runs every scenario in scenarios.tsv with a fixed seed and compares
#   - stdout, with the profiling timer lines removed, byte for byte, and
#   - the SHA-256 of the --outAgentStat JSON
# against test/npi/reference/<backend>/.
#
# usage: run_golden.sh <panSim-binary> <cpu|gpu> [--update] [--convert-v2] [--repro] [--allow-cudart-unloading] [--jobs N] [--only REGEX] [--keep DIR]
#   --update   write the references instead of comparing (only for intentional behaviour changes)
#   --convert-v2  run each scenario with its rule file converted to the typed format by
#              tools/closure_rules_upgrade.py --strict and compare with the same references (lines
#              "Changing testing rates to ..." are ignored: typed rules print the numbers with %g);
#              scenarios the converter reports as order-dependent are skipped with the reason
#   --repro    run each scenario twice and check that both runs match byte for byte (architecture-independent)
#   --allow-cudart-unloading  accept the exit-time cudaErrorCudartUnloading abort of pre-3484343 GPU binaries
#   --jobs N   scenarios run in parallel (default: number of cores for cpu, 2 for gpu)
#   --only RE  run only scenarios whose name matches the extended regex RE
#   --keep DIR keep the actual outputs (stdout, stderr, agent stats JSON) in DIR
set -euo pipefail
# The whole script is parsed before it runs (main is called on the last line), so editing this file
# while a run is in progress cannot change the running copy.

run_one() {
    local name="$1" rules="$2" extra="$3" refname="${4:-$1}"
    local out="${OUT_DIR}/${name}"
    local report=""
    if [[ "${CONVERT}" == 1 ]]; then
        local converted="${out}.typed.json"
        local why
        if ! why="$(python3 "${REPO_ROOT}/tools/closure_rules_upgrade.py" --strict "${REPO_ROOT}/${rules}" "${converted}" 2>&1)"; then
            printf 'skip %s: %s\n' "${name}" "$(echo "${why}" | head -1 | sed "s|${REPO_ROOT}/||")"
            return 0
        fi
        rules="${converted}"
    fi
    # shellcheck disable=SC2086
    if ! (cd "${REPO_ROOT}" && "${BIN}" "${BASE_ARGS[@]}" --closures "${rules}" ${extra} \
        --outAgentStat "${out}.json" >"${out}.raw" 2>"${out}.stderr"); then
        # Pre-3484343 GPU builds with GPU_ATOMICS=OFF abort at exit after writing all output; only accept that
        # when explicitly opted in with --allow-cudart-unloading so regressions are never masked in CTest.
        if ! { [[ "${ALLOW_CUDART_UNLOADING}" == 1 && "${BACKEND}" == gpu ]] \
            && grep -q 'cudaErrorCudartUnloading' "${out}.stderr" \
            && grep -q 'runSimulation' "${out}.stderr"; }; then
            printf 'FAIL %s: panSim failed (stderr kept in %s)\n' "${name}" "${out}.stderr"
            return 1
        fi
    fi
    # Profiling timers ("  name(id): 0.123 seconds") differ from run to run.
    grep -v -E ' seconds$' "${out}.raw" >"${out}.stdout" || true
    rm -f "${out}.raw"
    (cd "${OUT_DIR}" && sha256sum "${name}.json" | cut -d' ' -f1) >"${out}.json.sha256"
    [[ -n "${KEEP}" ]] || rm -f "${out}.json"

    if [[ "${REPRO}" == 1 ]]; then
        # shellcheck disable=SC2086
        if ! (cd "${REPO_ROOT}" && "${BIN}" "${BASE_ARGS[@]}" --closures "${rules}" ${extra} \
            --outAgentStat "${out}.2.json" >"${out}.2.raw" 2>"${out}.2.stderr"); then
            printf 'FAIL %s: second panSim run failed (stderr kept in %s)\n' "${name}" "${out}.2.stderr"
            return 1
        fi
        grep -v -E ' seconds$' "${out}.2.raw" >"${out}.2.stdout" || true
        rm -f "${out}.2.raw"
        (cd "${OUT_DIR}" && sha256sum "${name}.2.json" | cut -d' ' -f1) >"${out}.2.json.sha256"
        [[ -n "${KEEP}" ]] || rm -f "${out}.2.json"
        if ! cmp -s "${out}.stdout" "${out}.2.stdout"; then
            report+="FAIL ${name}: non-reproducible stdout between two runs; first differences:"$'\n'
            report+="$(diff "${out}.stdout" "${out}.2.stdout" | head -8 | sed 's/^/    /')"$'\n'
        fi
        if ! cmp -s "${out}.json.sha256" "${out}.2.json.sha256"; then
            report+="FAIL ${name}: non-reproducible agent stats JSON between two runs (sha256)"$'\n'
        fi
        if [[ -n "${report}" ]]; then
            printf '%s' "${report}"
            return 1
        fi
        printf 'ok   %s (reproducible)\n' "${name}"
        return 0
    fi

    if [[ "${UPDATE}" == 1 && "${refname}" != "${name}" ]]; then
        printf 'skip %s: compared with %s, which is updated on its own\n' "${name}" "${refname}"
        return 0
    fi
    if [[ "${UPDATE}" == 1 ]]; then
        cp "${out}.stdout" "${REF_DIR}/${name}.stdout"
        cp "${out}.json.sha256" "${REF_DIR}/${name}.json.sha256"
        printf 'UPDATED %s\n' "${name}"
        return 0
    fi
    if [[ ! -f "${REF_DIR}/${refname}.stdout" ]]; then
        printf 'FAIL %s: no reference in %s\n' "${name}" "${REF_DIR}"
        return 1
    fi
    local expected="${REF_DIR}/${refname}.stdout"
    if [[ "${CONVERT}" == 1 ]]; then
        grep -v '^Changing testing rates to ' "${REF_DIR}/${refname}.stdout" >"${out}.expected" || true
        grep -v '^Changing testing rates to ' "${out}.stdout" >"${out}.stdout.f" || true
        mv "${out}.stdout.f" "${out}.stdout"
        expected="${out}.expected"
    fi
    if [[ "${refname}" != "${name}" ]]; then
        # Compared with another scenario: the rules' own switch messages are not part of the comparison.
        grep -v -E '^Rule .* (enabled|disabled)$' "${out}.stdout" >"${out}.stdout.f" || true
        mv "${out}.stdout.f" "${out}.stdout"
    fi
    if ! cmp -s "${expected}" "${out}.stdout"; then
        report+="FAIL ${name}: stdout differs; first differences:"$'\n'
        report+="$(diff "${expected}" "${out}.stdout" | head -8 | sed 's/^/    /')"$'\n'
    fi
    if ! cmp -s "${REF_DIR}/${refname}.json.sha256" "${out}.json.sha256"; then
        report+="FAIL ${name}: agent stats JSON differs (sha256)"$'\n'
    fi
    if [[ -n "${report}" ]]; then
        printf '%s' "${report}"
        return 1
    fi
    printf 'ok   %s\n' "${name}"
}
main() {

    usage() { sed -n '2,19p' "$0" >&2; exit 2; }
    [[ $# -ge 2 ]] || usage
    BIN="$(realpath "$1")"
    BACKEND="$2"
    shift 2
    [[ "${BACKEND}" == cpu || "${BACKEND}" == gpu ]] || usage

    UPDATE=0
    CONVERT=0
    REPRO=0
    ALLOW_CUDART_UNLOADING=0
    ONLY=""
    KEEP=""
    if [[ "${BACKEND}" == cpu ]]; then JOBS="$(nproc)"; else JOBS=2; fi
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --update) UPDATE=1; shift ;;
            --convert-v2) CONVERT=1; shift ;;
            --repro) REPRO=1; shift ;;
            --allow-cudart-unloading) ALLOW_CUDART_UNLOADING=1; shift ;;
            --jobs) JOBS="$2"; shift 2 ;;
            --only) ONLY="$2"; shift 2 ;;
            --keep) KEEP="$(realpath -m "$2")"; shift 2 ;;
            *) usage ;;
        esac
    done

    HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    REPO_ROOT="$(cd "${HERE}/../.." && pwd)"
    REF_DIR="${HERE}/reference/${BACKEND}"
    OUT_DIR="${KEEP:-$(mktemp -d)}"
    mkdir -p "${OUT_DIR}" "${REF_DIR}"
    [[ -n "${KEEP}" ]] || trap 'rm -rf "${OUT_DIR}"' EXIT

    # Base arguments shared by every scenario: 20,000 random agents, 4,000 random locations, 30 weeks.
    # Pass --totalHospitalizations /dev/null so golden runs are independent of any untracked
    # inputConfigFiles/dailyHospitalizationTargets.txt file in a developer's working tree.
    BASE_ARGS=(--seed 1234 -w 30 -n 20000 -N 4000 --diags 1 --totalHospitalizations /dev/null --workQuarantine site)
    [[ "${BACKEND}" == cpu ]] && BASE_ARGS+=(--threads 1)

    [[ -x "${BIN}" ]] || { echo "Missing executable: ${BIN}" >&2; exit 2; }
    [[ "${UPDATE}" == 1 && "${CONVERT}" == 1 ]] && { echo "--update and --convert-v2 cannot be combined" >&2; exit 2; }
    [[ "${UPDATE}" == 1 && "${REPRO}" == 1 ]] && { echo "--update and --repro cannot be combined" >&2; exit 2; }

    export -f run_one
    export BIN BACKEND REPO_ROOT OUT_DIR REF_DIR UPDATE KEEP CONVERT REPRO ALLOW_CUDART_UNLOADING
    export BASE_ARGS_STR="${BASE_ARGS[*]}"

    # Bash arrays cannot be exported; rebuild BASE_ARGS inside each worker.
    LIST="$(grep -v -E '^\s*(#|$)' "${HERE}/scenarios.tsv")"
    if [[ -n "${ONLY}" ]]; then LIST="$(echo "${LIST}" | grep -E "^(${ONLY})"$'\t' || true)"; fi
    [[ -n "${LIST}" ]] || { echo "No scenario selected" >&2; exit 2; }

    set +e
    echo "${LIST}" | xargs -d '\n' -P "${JOBS}" -I{} bash -c '
        # Tabs are whitespace to read and would merge empty columns; split on the unit separator instead.
        IFS=$'"'"'\x1f'"'"' read -r name rules extra refname <<<"$(printf "%s" "$1" | tr "\t" "\037")"
        read -r -a BASE_ARGS <<<"${BASE_ARGS_STR}"
        run_one "${name}" "${rules}" "${extra}" "${refname}"
    ' _ {}
    STATUS=${PIPESTATUS[1]}
    set -e

    TOTAL="$(echo "${LIST}" | wc -l)"
    if [[ "${STATUS}" != 0 ]]; then
        echo "golden regression (${BACKEND}$([[ ${CONVERT} == 1 ]] && echo ", typed conversion" || true)): FAILED (${TOTAL} scenarios run)"
        exit 1
    fi
    MODE="$([[ ${CONVERT} == 1 ]] && echo ", typed conversion" || true)"
    echo "golden regression (${BACKEND}${MODE}): all ${TOTAL} scenarios $([[ ${UPDATE} == 1 ]] && echo updated || { [[ ${CONVERT} == 1 ]] && echo "identical or skipped" || echo identical; })"
}

main "$@"
exit $?
