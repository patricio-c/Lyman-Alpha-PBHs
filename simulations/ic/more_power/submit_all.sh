#!/bin/bash
# lanza las 12. Comentar las que no quieras.
for d in NB_1 NB_2 NB_3 NB_4 NB_5 NB_6 \
         poisson_1 poisson_2 poisson_3 poisson_4 poisson_5 poisson_6; do
  ( cd "$d" && sbatch run.sh )
done
