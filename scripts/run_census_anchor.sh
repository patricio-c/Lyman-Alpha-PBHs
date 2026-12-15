#!/bin/bash
#SBATCH --job-name=s14anchor
#SBATCH --partition=cpunode
#SBATCH --nodes=1
#SBATCH --time=01:00:00
#SBATCH --output=logs/s14anchor_%j.out
source /home/pcolazo/miniconda3/etc/profile.d/conda.sh; conda activate astro
cd /data/contrib/pad_140/pcolazo/Lyman-Alpha-PBHs
G=""; for f in NB poisson; do for i in 1 2 3 4 5 6; do G="$G CDM_sc:${f}_$i"; done; done
python stages/14_swift_spectra.py --out figures/swift_spectra_grid_vs_CDM_sc --pairs $G cdm40:CDM_sc
