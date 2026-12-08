#!/usr/bin/env bash
# Follow-up analyses on the existing CRPropa output (no new propagation). Run from ~/crpropa_kit after run_all.sh.
#   bash run_followup.sh
# 1. Photon tables with the two other pair-production threshold prescriptions (em_tables.py --pair asym|li).
# 2. Re-analysis with each (six standard source models, three energy scales, variants all + handoff).
# 3. Source-cutoff scan (cutoff_sources.json: 45 models; exponential and sharp rigidity cutoffs, gamma 2.4 and 1.0,
#    log10(E_cut/Z eV) = 18.5..22.0) with the default (sym) and the asym tables, energy scale 1, variant all.
set -eo pipefail
cd "$(dirname "$0")"
source "$HOME/miniforge3/etc/profile.d/conda.sh"; set +u; conda activate crp; set -u
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
mkdir -p logs
test -f em_tables.npz || { echo "em_tables.npz (sym) missing: run run_all.sh first"; exit 1; }
grep -E "MemTotal|MemAvailable" /proc/meminfo; nproc

python em_tables.py --fields fields.npz --names "URB_Protheroe96,IRB_Gilmore12" --pair asym --out em_tables_asym.npz > logs/fu_em_asym.log 2>&1 &
python em_tables.py --fields fields.npz --names "URB_Protheroe96,IRB_Gilmore12" --pair li   --out em_tables_li.npz   > logs/fu_em_li.log 2>&1 &
wait; tail -n1 logs/fu_em_asym.log logs/fu_em_li.log

T=""; [ -x /usr/bin/time ] && T="/usr/bin/time -v"
run() {  # name em_file extra-args...
  local name=$1 em=$2; shift 2
  rm -rf "results_$name"; mkdir -p "results_$name"
  local rc=0
  $T python 05_analyse.py --runs out --em "$em" --out "results_$name" --no-report "$@" > "logs/fu_$name.log" 2>&1 || rc=$?
  echo "$name rc=$rc $(grep -E 'Maximum resident|Elapsed' logs/fu_$name.log | tr -s ' ' | tr '\n' ' ')"
}
run pair_asym em_tables_asym.npz --variants all,handoff &
run pair_li   em_tables_li.npz   --variants all,handoff &
run cut_sym   em_tables.npz      --variants all --sources-json cutoff_sources.json --models "$(python -c 'import json;print(",".join(json.load(open("cutoff_sources.json"))))')" --escale 1.0 &
run cut_asym  em_tables_asym.npz --variants all --sources-json cutoff_sources.json --models "$(python -c 'import json;print(",".join(json.load(open("cutoff_sources.json"))))')" --escale 1.0 &
wait
echo "followup done"
