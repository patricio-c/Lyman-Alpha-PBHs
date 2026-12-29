#!/bin/bash
printf "%-12s %-10s %-8s %-8s %s\n" MODELO ESTADO SNAPS LOS ULTIMO_z
for d in NB_* poisson_*; do
  [[ -d "$d" ]] || continue
  st=$(squeue -u $USER -h -o "%T" -n "sw_$d" 2>/dev/null | head -1)
  [[ -z "$st" ]] && { [[ -f "$d/.submitted" ]] && st="TERM/CAIDO" || st="-"; }
  ns=$(ls -d "$d"/*-lyman_[0-9]* 2>/dev/null | wc -l)
  nl=$(ls "$d"/los_*.hdf5 2>/dev/null | wc -l)
  z=$(tail -2 "$d/timesteps.txt" 2>/dev/null | head -1 | awk '{print $4}')
  printf "%-12s %-10s %-8s %-8s %s\n" "$d" "$st" "$ns" "$nl" "${z:--}"
done
