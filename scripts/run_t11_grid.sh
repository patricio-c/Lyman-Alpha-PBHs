#!/bin/bash
#SBATCH --job-name=t11grid
#SBATCH --partition=cpunode
#SBATCH --nodes=1
#SBATCH --exclusive
#SBATCH --time=04:00:00
#SBATCH --output=logs/t11grid_%j.out
#SBATCH --error=logs/t11grid_%j.err
# b(k) for the more_power grid against CDM_sc, z = 3, seed 1.
# A_P and the broken table from stage 16 per model (scripts/run_bk_inputs_grid.sh),
# k_max from stage 17 per model (figures/filtering_scale_grid.json), CDM_sc raw tau_eff.
# First line reproduces the fiducial pair (LOGBOOK 2026-11-27: b = +2.31e-3) as a check.
set -euo pipefail
source /home/pcolazo/miniconda3/etc/profile.d/conda.sh; conda activate astro
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /data/contrib/pad_140/pcolazo/Lyman-Alpha-PBHs
S=z3.0_n1500_s1; TE=0.39200
mkdir -p figures/t11_grid
python tests/t11_bias_bk.py --pair cache/cache_cdm40_$S.npz cache/cache_fct40_$S.npz \
  --ap 1.8838 --broken-table figures/bk_inputs_z0.txt --kmax-mpc 15.435 --units hmpc \
  --z-ref 0 --tau-eff 0.42213 --out figures/t11_grid/check_fct40 > logs/t11grid_check_fct40.log 2>&1 &
KM=$(python -c "
import json; r=json.load(open('figures/filtering_scale_grid.json'))['rows']
print(' '.join(f\"{x['run']}={x['kmax_eff']/0.681:.4f}\" for x in r if x['z']==3.0))")
declare -A K; for kv in $KM; do K[${kv%%=*}]=${kv#*=}; done
for m in NB_1 NB_2 NB_3 NB_4 NB_5 NB_6 poisson_1 poisson_2 poisson_3 poisson_4 poisson_5 poisson_6; do
  AP=$(python -c "import json;print(json.load(open('figures/bk_grid/bk_inputs_$m.json'))['A_P_hmpc3']['0.0'])")
  case $m in NB_*) AP=0;; esac
  python tests/t11_bias_bk.py --pair cache/cache_CDM_sc_$S.npz cache/cache_${m}_$S.npz \
    --ap $AP --broken-table figures/bk_grid/bk_inputs_${m}_z0.txt --kmax-mpc ${K[$m]} \
    --units hmpc --z-ref 0 --tau-eff $TE --out figures/t11_grid/$m > logs/t11grid_$m.log 2>&1 &
  echo "$m  A_P(z=0)=$AP  k_max=${K[$m]} h/Mpc"
done
wait
grep -H "weighted mean\|b = " logs/t11grid_*.log | head -60
