#!/usr/bin/env bash
# Full pipeline inside WSL (env crp). Each stage logs to logs/ and can be rerun on its own.
#   bash run_all.sh selftest    # kit checks without CRPropa (physics unit tests + reweighting vs brute force, ~2 min)
#   bash run_all.sh fields      # export photon fields (fast)
#   bash run_all.sh emtables    # LIV attenuation tables (~5-15 min)
#   bash run_all.sh emvalidate  # CRPropa LI photon propagation vs the tables (~10-30 min)
#   bash run_all.sh smoke       # 200 p and Fe primaries through CRPropa + the analysis (minutes)
#   bash run_all.sh bench       # 2000 primaries per species/range, single thread (~10-30 min)
#   HOURS=8 CORES=14 bash run_all.sh plan   # writes jobs.txt from the benchmark
#   CORES=14 bash run_all.sh run            # production (hours); resumable: finished chunks are skipped
#   bash run_all.sh analyse     # bounds, figures, summary (minutes)
#   bash run_all.sh pack        # results_pack.tar.gz to upload
set -u
cd "$(dirname "$0")"
mkdir -p logs out out_bench results
source "${CONDA_DIR:-$HOME/miniforge3}/etc/profile.d/conda.sh" && set +u; conda activate crp; set -u   # crpropa activate.d script reads unset CRPROPA_DATA_PATH
export OMP_NUM_THREADS=1
stage="${1:-help}"
ts() { date -Is; }
case "$stage" in
  selftest)   python tests/test_liv_physics.py && python tests/test_reweighting.py ;;
  smoke)      echo "$(ts) smoke" | tee -a logs/stages.log
              rm -rf out_smoke
              for s in p Fe; do for r in near far; do
                python 02_run_crpropa.py --species $s --range $r --n 200 --seed 3 --tag smoke --outdir out_smoke 2>&1 | tail -1
              done; done
              python 05_analyse.py --runs out_smoke --em em_tables.npz --out results_smoke --species p,Fe --variants all --grid=-2.0,0.0 2>&1 | tail -3
              head -20 out_smoke/p_near_smoke_hadrons.txt; head -12 out_smoke/p_near_smoke_photons.txt ;;
  fields)     echo "$(ts) fields" | tee -a logs/stages.log; python 01_export_fields.py 2>&1 | tee logs/01_fields.log ;;
  emtables)   echo "$(ts) emtables" | tee -a logs/stages.log
              python em_tables.py --fields fields.npz --names "${URB:-URB_Protheroe96},IRB_Gilmore12" --out em_tables.npz 2>&1 | tee logs/02_emtables.log ;;
  emvalidate) echo "$(ts) emvalidate" | tee -a logs/stages.log; python 03_em_validate.py 2>&1 | tee logs/03_emvalidate.log ;;
  bench)      echo "$(ts) bench" | tee -a logs/stages.log
              for s in p He N Si Fe; do for r in near far; do
                python 02_run_crpropa.py --species $s --range $r --n "${NBENCH:-2000}" --seed 7 --tag bench --outdir out_bench 2>&1 | tail -1 | tee -a logs/04_bench.log
              done; done ;;
  plan)       python plan_jobs.py --bench-dir out_bench --hours "${HOURS:-8}" --cores "${CORES:-14}" > jobs.txt 2> logs/05_plan.log; cat logs/05_plan.log ;;
  run)        echo "$(ts) run start" | tee -a logs/stages.log
              # skip chunks whose meta.json exists (resume after interruption)
              while read -r line; do
                s=$(echo "$line" | sed -E 's/.*--species ([^ ]+).*/\1/'); r=$(echo "$line" | sed -E 's/.*--range ([^ ]+).*/\1/'); t=$(echo "$line" | sed -E 's/.*--tag ([^ ]+).*/\1/')
                [ -f "out/${s}_${r}_${t}_meta.json" ] || echo "$line"
              done < jobs.txt > jobs_todo.txt
              echo "$(wc -l < jobs_todo.txt) jobs to run on ${CORES:-14} cores"
              xargs -P "${CORES:-14}" -I{} bash -c '{} > /dev/null 2>> logs/06_run_errors.log' < jobs_todo.txt
              echo "$(ts) run end" | tee -a logs/stages.log ;;
  analyse)    echo "$(ts) analyse" | tee -a logs/stages.log; python 05_analyse.py --out results 2>&1 | tee logs/07_analyse.log ;;
  pack)       tar czf results_pack.tar.gz results logs fields.npz jobs.txt kit_config.py
              ls -lh results_pack.tar.gz ;;
  *)          sed -n '2,12p' "$0" ;;
esac
