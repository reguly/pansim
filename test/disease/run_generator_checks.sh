#!/usr/bin/env bash
# Regression checks for scripts/generate_grounded_transitions.py input validation and for the
# population-provenance record PanSim compares the loaded population against.
#
# usage: run_generator_checks.sh [<panSim-binary>]
#   Without a binary only the generator-side checks run; with one, the startup check is exercised too.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${HERE}/../.." && pwd)"
GEN="${REPO_ROOT}/scripts/generate_grounded_transitions.py"
FIXTURES="${REPO_ROOT}/test/input_validation/fixtures"
BIN="${1:-}"
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

PASS=0
FAIL=0

ok()   { echo "ok   $1"; PASS=$((PASS + 1)); }
bad()  { echo "FAIL $1: $2"; FAIL=$((FAIL + 1)); }

# Build small populations: `base` matches its own matrices, `drift` has a very different class mix.
python3 - "${TMP_DIR}" <<'PY'
import json, random, sys
out = sys.argv[1]
random.seed(11)
tmpl = {"state": "S", "typeID": 1,
        "locations": [{"typeID": 2, "locID": "home1"}, {"typeID": 1, "locID": "pub1"},
                      {"typeID": 4, "locID": "wrk1"}, {"typeID": 12, "locID": "hosp1"},
                      {"typeID": 14, "locID": "doc1"}]}
def pop(n, comorb_frac, cond=None, sex=None, max_age=85):
    people = []
    for i in range(n):
        p = dict(tmpl)
        p["age"] = random.randint(60, max_age)
        p["sex"] = sex(i) if sex else ("M" if i % 2 else "F")
        p["preCond"] = cond(i) if cond else ("0" if random.random() > comorb_frac else str(random.randint(1, 5)))
        people.append(p)
    return {"people": people}
json.dump(pop(3000, 0.357), open(out + "/base.json", "w"))
json.dump(pop(3000, 0.95), open(out + "/drift.json", "w"))
# Same comorbidity classes, fewer men: the class mix barely moves but expected deaths do.
json.dump(pop(3000, 0.357, sex=lambda i: "M" if i % 10 < 3 else "F"), open(out + "/sex_skew.json", "w"))
# A small shift from healthy into the multimorbid class (within any class-share tolerance).
def shifted(i):
    return "5" if i % 100 < 5 else ("0" if i % 3 else str(1 + i % 5))
json.dump(pop(3000, 0.357, cond=shifted), open(out + "/small_shift.json", "w"))
json.dump({"people": []}, open(out + "/empty.json", "w"))
json.dump({"people": [{"age": 70, "sex": "M", "state": "S", "typeID": 1, "locations": []}]},
          open(out + "/no_precond.json", "w"))
json.dump(pop(2000, 0.357, cond=lambda i: "6" if i % 3 == 0 else "0"), open(out + "/bad_cond.json", "w"))
json.dump(pop(2000, 0.357, sex=lambda i: "male" if i % 2 else "female"), open(out + "/bad_sex.json", "w"))
PY

# --- Generator: an explicitly given --agents path that does not exist must stop (not fall back) ---
set +e
msg="$(python3 "${GEN}" --agents "${TMP_DIR}/nosuchfile.json" --out "${TMP_DIR}/g_missing" 2>&1)"
rc=$?
set -e
if [[ ${rc} -eq 0 ]]; then
    bad "agents_missing_path" "expected a non-zero exit, got 0 (silently used the embedded Szeged weights)"
elif ! grep -Fq "does not exist" <<<"${msg}"; then
    bad "agents_missing_path" "expected 'does not exist' in the message, got: ${msg}"
else
    ok "agents_missing_path"
fi

# --- Generator: --use-embedded-weights still works and is reproducible ---
set +e
python3 "${GEN}" --use-embedded-weights --out "${TMP_DIR}/g_embedded" >/dev/null 2>&1
rc=$?
set -e
if [[ ${rc} -ne 0 ]]; then
    bad "embedded_weights_ok" "expected exit 0, got ${rc}"
elif ! diff -rq "${TMP_DIR}/g_embedded" "${REPO_ROOT}/inputConfigFiles/progressions_grounded" >/dev/null; then
    bad "embedded_weights_ok" "embedded weights no longer reproduce inputConfigFiles/progressions_grounded"
else
    ok "embedded_weights_ok"
fi

# --- Generator: unknown preCond / sex values must stop instead of silently skewing the weights ---
for case in bad_cond bad_sex; do
    set +e
    msg="$(python3 "${GEN}" --agents "${TMP_DIR}/${case}.json" --out "${TMP_DIR}/g_${case}" 2>&1)"
    rc=$?
    set -e
    if [[ ${rc} -eq 0 ]]; then
        bad "reject_${case}" "expected a non-zero exit, got 0"
    elif ! grep -Fq "PanSim would reject" <<<"${msg}"; then
        bad "reject_${case}" "expected 'PanSim would reject' in the message, got: ${msg}"
    else
        ok "reject_${case}"
    fi
done

# --- Generator: an empty population and a missing preCond must stop, not traceback ---
for case in empty no_precond; do
    set +e
    msg="$(python3 "${GEN}" --agents "${TMP_DIR}/${case}.json" --out "${TMP_DIR}/g_${case}" 2>&1)"
    rc=$?
    set -e
    if [[ ${rc} -eq 0 ]]; then
        bad "reject_${case}" "expected a non-zero exit, got 0"
    elif grep -q "Traceback" <<<"${msg}"; then
        bad "reject_${case}" "stopped with a Python traceback instead of a clear error"
    elif ! grep -Fq "Error:" <<<"${msg}"; then
        bad "reject_${case}" "expected a clear error, got: ${msg}"
    else
        ok "reject_${case}"
    fi
done

# --- Generator: a valid population is accepted and records its own provenance ---
set +e
python3 "${GEN}" --agents "${TMP_DIR}/base.json" --out "${TMP_DIR}/m_base" >/dev/null 2>&1
rc=$?
set -e
if [[ ${rc} -ne 0 ]]; then
    bad "valid_population" "expected exit 0, got ${rc}"
else
    if python3 - "${TMP_DIR}/m_base/transition_config.json" "${TMP_DIR}/base.json" <<'PY'
import hashlib, json, sys
cfg = json.load(open(sys.argv[1]))
prov = cfg.get("populationProvenance", {})
digest = hashlib.sha256(open(sys.argv[2], "rb").read()).hexdigest()
bands = prov.get("bands", [])
assert prov.get("sha256") == digest, "sha256 does not match the agents file"
assert len(bands) == 7, f"expected 7 bands, got {len(bands)}"
for b in bands:
    assert abs(sum(b["classShares"]) - 1.0) < 1e-5, f"band {b['band']} class shares do not sum to 1"  # 6-dp rounding
PY
    then
        ok "valid_population_records_provenance"
    else
        bad "valid_population_records_provenance" "provenance record missing or inconsistent"
    fi
fi

# --- Generator: the record names the file, not a machine-specific path ---
if python3 - "${TMP_DIR}/m_base/transition_config.json" <<'PY2'
import json, sys
src = json.load(open(sys.argv[1])).get("populationProvenance", {}).get("source", "")
assert src and "/" not in src and "\\" not in src, f"source should be a bare file name, got {src!r}"
PY2
then
    ok "provenance_source_is_bare_name"
else
    bad "provenance_source_is_bare_name" "source carries a local path"
fi

# --- Startup check: only runs when a binary was given ---
if [[ -n "${BIN}" ]]; then
    BIN="$(realpath "${BIN}")"
    run_sim() {
        local agents="$1" config="$2" err="$3"
        (cd "${REPO_ROOT}" && "${BIN}" --seed 1 --threads 1 -w 1 \
            -a "${agents}" -l "${FIXTURES}/locations_lowercase_state.json" \
            -A "${FIXTURES}/agent_types_good_time.json" -P "${config}" \
            -p "${REPO_ROOT}/inputConfigFiles/parameters_grounded.json" \
            --totalHospitalizations /dev/null \
            --closures "${REPO_ROOT}/inputConfigFiles/noRules.json" >/dev/null 2>"${err}")
    }

    # The population the matrices were solved for must not warn, whatever the folder is called.
    run_sim "${TMP_DIR}/base.json" "${TMP_DIR}/m_base/transition_config.json" "${TMP_DIR}/match.err"
    if grep -q "does not match" "${TMP_DIR}/match.err"; then
        bad "no_warning_for_own_population" "warned about the population its matrices were solved for"
    else
        ok "no_warning_for_own_population"
    fi

    # A different population must warn, including when the folder name says nothing.
    cp -r "${TMP_DIR}/m_base" "${TMP_DIR}/renamed_elsewhere"
    for dir in m_base renamed_elsewhere; do
        run_sim "${TMP_DIR}/drift.json" "${TMP_DIR}/${dir}/transition_config.json" "${TMP_DIR}/drift_${dir}.err"
        if grep -q "does not match" "${TMP_DIR}/drift_${dir}.err"; then
            ok "warns_for_other_population_${dir}"
        else
            bad "warns_for_other_population_${dir}" "no warning although the class mix differs"
        fi
    done

    # A different sex mix, or a small shift into the multimorbid class, changes expected deaths
    # even when the comorbidity classes look similar: both must be caught.
    for case in sex_skew small_shift; do
        run_sim "${TMP_DIR}/${case}.json" "${TMP_DIR}/m_base/transition_config.json" "${TMP_DIR}/${case}.err"
        if grep -q "does not match" "${TMP_DIR}/${case}.err"; then
            ok "warns_for_${case}"
        else
            bad "warns_for_${case}" "no warning although expected deaths differ"
        fi
    done

    # Without a record PanSim should say so whatever the directory is called.
    cp -r "${TMP_DIR}/m_base" "${TMP_DIR}/progressions_grounded_noprov"
    python3 - "${TMP_DIR}/progressions_grounded_noprov/transition_config.json" <<'PY'
import json, sys
cfg = json.load(open(sys.argv[1]))
cfg.pop("populationProvenance", None)
json.dump(cfg, open(sys.argv[1], "w"), indent=2)
PY
    cp -r "${TMP_DIR}/progressions_grounded_noprov" "${TMP_DIR}/unrelated_name"
    for dir in progressions_grounded_noprov unrelated_name; do
        run_sim "${TMP_DIR}/base.json" "${TMP_DIR}/${dir}/transition_config.json" "${TMP_DIR}/norec_${dir}.err"
        if grep -q "has no populationProvenance" "${TMP_DIR}/norec_${dir}.err"; then
            ok "note_when_record_missing_${dir}"
        else
            bad "note_when_record_missing_${dir}" "expected a note that the match cannot be checked"
        fi
    done
fi

echo "generator checks: ${PASS} passed, ${FAIL} failed"
[[ ${FAIL} -eq 0 ]]
