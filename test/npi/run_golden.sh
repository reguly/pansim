#!/usr/bin/env bash
# Golden-output regression for closure rules (interventions).
#
# Runs every scenario in scenarios.tsv with a fixed seed and compares
#   - stdout, with the profiling timer lines removed, byte for byte, and
#   - the SHA-256 of the --outAgentStat JSON
# against test/npi/reference/<backend>/.
#
# usage: run_golden.sh <panSim-binary> <cpu|gpu> [--update] [--jobs N] [--only REGEX] [--keep DIR]
#   --update   write the references instead of comparing (only for intentional behaviour changes)
#   --jobs N   scenarios run in parallel (default: number of cores for cpu, 2 for gpu)
#   --only RE  run only scenarios whose name matches the extended regex RE
#   --keep DIR keep the actual outputs (stdout, stderr, agent stats JSON) in DIR
set -euo pipefail

usage() { sed -n '2,15p' "$0" >&2; exit 2; }
[[ $# -ge 2 ]] || usage
BIN="$(realpath "$1")"
BACKEND="$2"
shift 2
[[ "${BACKEND}" == cpu || "${BACKEND}" == gpu ]] || usage

UPDATE=0
ONLY=""
KEEP=""
if [[ "${BACKEND}" == cpu ]]; then JOBS="$(nproc)"; else JOBS=2; fi
while [[ $# -gt 0 ]]; do
    case "$1" in
        --update) UPDATE=1; shift ;;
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
BASE_ARGS=(--seed 1234 -w 30 -n 20000 -N 4000 --diags 1)
[[ "${BACKEND}" == cpu ]] && BASE_ARGS+=(--threads 1)

[[ -x "${BIN}" ]] || { echo "Missing executable: ${BIN}" >&2; exit 2; }

run_one() {
    local name="$1" rules="$2" extra="$3"
    local out="${OUT_DIR}/${name}"
    local report=""
    # shellcheck disable=SC2086
    if ! (cd "${REPO_ROOT}" && "${BIN}" "${BASE_ARGS[@]}" --closures "${rules}" ${extra} \
        --outAgentStat "${out}.json" >"${out}.raw" 2>"${out}.stderr"); then
        # GPU builds with GPU_ATOMICS=OFF of origin/main up to ccc3d03 abort at exit, after all output is
        # written: static thrust buffers in Util (util.h) are freed after the CUDA runtime has unloaded.
        # Accept exactly that failure so references can be produced and checked with those binaries.
        if ! { [[ "${BACKEND}" == gpu ]] && grep -q 'cudaErrorCudartUnloading' "${out}.stderr" \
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

    if [[ "${UPDATE}" == 1 ]]; then
        cp "${out}.stdout" "${REF_DIR}/${name}.stdout"
        cp "${out}.json.sha256" "${REF_DIR}/${name}.json.sha256"
        printf 'UPDATED %s\n' "${name}"
        return 0
    fi
    if [[ ! -f "${REF_DIR}/${name}.stdout" ]]; then
        printf 'FAIL %s: no reference in %s\n' "${name}" "${REF_DIR}"
        return 1
    fi
    if ! cmp -s "${REF_DIR}/${name}.stdout" "${out}.stdout"; then
        report+="FAIL ${name}: stdout differs; first differences:"$'\n'
        report+="$(diff "${REF_DIR}/${name}.stdout" "${out}.stdout" | head -8 | sed 's/^/    /')"$'\n'
    fi
    if ! cmp -s "${REF_DIR}/${name}.json.sha256" "${out}.json.sha256"; then
        report+="FAIL ${name}: agent stats JSON differs (sha256)"$'\n'
    fi
    if [[ -n "${report}" ]]; then
        printf '%s' "${report}"
        return 1
    fi
    printf 'ok   %s\n' "${name}"
}
export -f run_one
export BIN BACKEND REPO_ROOT OUT_DIR REF_DIR UPDATE KEEP
export BASE_ARGS_STR="${BASE_ARGS[*]}"

# Bash arrays cannot be exported; rebuild BASE_ARGS inside each worker.
LIST="$(grep -v -E '^\s*(#|$)' "${HERE}/scenarios.tsv")"
if [[ -n "${ONLY}" ]]; then LIST="$(echo "${LIST}" | grep -E "^(${ONLY})"$'\t' || true)"; fi
[[ -n "${LIST}" ]] || { echo "No scenario selected" >&2; exit 2; }

set +e
echo "${LIST}" | xargs -d '\n' -P "${JOBS}" -I{} bash -c '
    IFS=$'"'"'\t'"'"' read -r name rules extra <<<"$1"
    read -r -a BASE_ARGS <<<"${BASE_ARGS_STR}"
    run_one "${name}" "${rules}" "${extra}"
' _ {}
STATUS=${PIPESTATUS[1]}
set -e

TOTAL="$(echo "${LIST}" | wc -l)"
if [[ "${STATUS}" != 0 ]]; then
    echo "golden regression (${BACKEND}): FAILED (${TOTAL} scenarios run)"
    exit 1
fi
echo "golden regression (${BACKEND}): all ${TOTAL} scenarios $([[ ${UPDATE} == 1 ]] && echo updated || echo identical)"
