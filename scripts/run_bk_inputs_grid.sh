#!/bin/bash
# stage 16 on the more_power grid: A_P and broken table per model, vs the CDM TF CDM_sc uses
set -euo pipefail
source /home/pcolazo/miniconda3/etc/profile.d/conda.sh; conda activate astro
cd /data/contrib/pad_140/pcolazo/Lyman-Alpha-PBHs
G=/data/contrib/pad_140/pcolazo/IC_lyman_alpha/tf_z/grilla12
mkdir -p figures/bk_grid logs
declare -A KT=( [NB_1]=1 [NB_2]=1 [NB_3]=3 [NB_4]=3 [NB_5]=10 [NB_6]=10 )
declare -A NB=( [NB_1]=1.55 [NB_2]=1.70 [NB_3]=1.48 [NB_4]=1.94 [NB_5]=1.78 [NB_6]=2.51 )
for m in NB_1 NB_2 NB_3 NB_4 NB_5 NB_6; do
  python stages/16_bk_inputs.py --fct $G/tf_200_${m}_camb.csv --nb ${NB[$m]} --kt ${KT[$m]} --broken-from-tf \
     --out figures/bk_grid/bk_inputs_$m > logs/bk_inputs_$m.log 2>&1
done
for i in 1 2 3 4 5 6; do
  python stages/16_bk_inputs.py --fct $G/tf_200_poisson_${i}_camb.csv --no-broken \
     --out figures/bk_grid/bk_inputs_poisson_$i > logs/bk_inputs_poisson_$i.log 2>&1
done
for f in logs/bk_inputs_NB_*.log logs/bk_inputs_poisson_*.log; do
  echo "== $f"; grep -E "^r |residual|^A_P|log slope" $f
done
