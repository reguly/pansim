#!/bin/bash
#SBATCH --job-name=refit_2waves
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=refit_2waves_%j.log

# panSim újraillesztés (README.md). Alapból 5 futás x 41 hét forgatókönyvenként (szűrés, kb. 9 perc / forgatókönyv;
# a 41 hét a 2021-06-30-i illesztési végpontot fedi). A végső jelöltre: N_RUNS=20 WEEKS=52.
# Futtatás a repó gyökeréből:
#   sbatch experiments/refit_2waves/run_refit.sbatch
#   SCENARIOS=experiments/refit_2waves/scenarios_step2.yaml sbatch experiments/refit_2waves/run_refit.sbatch
# Ha a job időkorlátba fut, újra beküldhető: a kész forgatókönyveket (all_runs.tsv) átugorja.

module load gpu/cuda/11.4
cd ~/PanSim/pansim
SCENARIOS="${SCENARIOS:-experiments/refit_2waves/scenarios_step1.yaml}"
export N_RUNS="${N_RUNS:-5}"
export WEEKS="${WEEKS:-41}"
echo "commit $(git rev-parse --short HEAD), $(date -Is), scenarios: $SCENARIOS, N_RUNS=$N_RUNS, WEEKS=$WEEKS"
# az alfa-closures változatok gitignored-ok (inputConfigFiles/closure*.json): ha hiányoznak, itt készülnek el
if grep -q "closure_alphaJan" "$SCENARIOS" && [ ! -f inputConfigFiles/closure_alphaJan_mid.json ]; then
    python3 experiments/refit_2waves/make_alpha_closures.py || { echo "make_alpha_closures.py hibával leállt"; exit 1; }
fi
# a poszter nyitott+PPE closures fajlja (gitignored): ha hianyzik, itt keszul el
if grep -q "noClosures_hospitalPPE" "$SCENARIOS" && [ ! -f inputConfigFiles/closureJun6_real_later3_delta_omicronBA2_earlier8_noClosures_hospitalPPE.json ]; then
    python3 experiments/refit_2waves/make_poster_closures.py || { echo "make_poster_closures.py hibaval leallt"; exit 1; }
fi
RESULTS_ROOT=experiments/refit_2waves/results SCENARIOS_FILE="$SCENARIOS" ./experiments/hcw_interventions/run_scenarios.sh
