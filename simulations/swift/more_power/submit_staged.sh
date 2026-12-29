#!/bin/bash
# Lanza de a 3. Volver a correr cuando terminen las anteriores.
ALL=(NB_1 NB_2 NB_3 NB_4 NB_5 NB_6 poisson_1 poisson_2 poisson_3 poisson_4 poisson_5 poisson_6)
RUNNING=$(squeue -u $USER -h -o "%j" | grep -c '^sw_' || true)
LEFT=$(( 3 - RUNNING ))
[[ $LEFT -le 0 ]] && { echo "Ya hay $RUNNING corriendo (tope 3)."; exit 0; }

n=0
for m in "${ALL[@]}"; do
  [[ $n -ge $LEFT ]] && break
  if squeue -u $USER -h -o "%j" | grep -q "^sw_$m\$"; then continue; fi
  if [[ -f "$m/.submitted" ]]; then continue; fi
  ( cd "$m" && sbatch run.sh && touch .submitted )
  n=$((n+1))
done
echo "Lanzadas $n.  Volver a correr este script cuando terminen."
