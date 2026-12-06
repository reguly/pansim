#!/usr/bin/env bash
# Runs every example rule file in inputConfigFiles/interventions/ for one week on a small random population.
# A file passes if the run prints the daily statistics table. (An error found while the simulation is set up,
# e.g. an unknown agent type in a rule, prints a message and skips the run but still exits with status 0, so
# the exit status alone is not enough.)
#
# usage: run_examples.sh <panSim-binary>
set -uo pipefail

BIN="$(realpath "$1")"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${HERE}/../.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "${TMP}"' EXIT

# Arguments some examples need: seedVariant uses variant 1; the converted Jun6 file needs 7 variants.
JUN6_ARGS="--infectiousnessMultiplier 1.03,1.79,2.3,2.7,3.8,4.8,3.6 --diseaseProgressionScaling 0.9,1.0,1.2,0.75,0.5,0.45,0.8 \
--diseaseProgressionDeathScaling 1.0,1.03,1.2,0.6,0.4,0.6,0.6 --progression inputConfigFiles/progressions_Jun17_tune/transition_config.json \
--variantSimilarity 0,0,0,1,1,1,1 --variantSimilarMultiplier 0.0,0.0,0.0,0.0,0.2,0.41,0.41"

failed=0
total=0
for f in "${REPO_ROOT}"/inputConfigFiles/interventions/*.json; do
    name="$(basename "${f}" .json)"
    extra=""
    case "${name}" in
        seedVariant) extra="--infectiousnessMultiplier 1,1.5" ;;
        closureJun6*) extra="${JUN6_ARGS}" ;;
    esac
    total=$((total + 1))
    # shellcheck disable=SC2086
    (cd "${REPO_ROOT}" && "${BIN}" --seed 1 --threads 1 -w 1 -n 2000 -N 400 --closures "${f}" ${extra} \
        >"${TMP}/${name}.out" 2>"${TMP}/${name}.err")
    status=$?
    rows="$(grep -c -E '^[0-9]+'$'\t' "${TMP}/${name}.out")"
    if [[ "${status}" != 0 || "${rows}" -lt 7 ]]; then
        echo "FAIL ${name}: exit ${status}, ${rows} statistics rows"
        grep -v -E ' seconds$' "${TMP}/${name}.err" "${TMP}/${name}.out" | grep -v -E '^[^:]*:[0-9S]' | head -3 | sed 's/^/    /'
        failed=$((failed + 1))
    else
        echo "ok   ${name}"
    fi
done
echo "intervention examples: $((total - failed)) of ${total} run"
[[ "${failed}" == 0 ]]
