#!/bin/bash
# =============================================================================
# Genera las 12 carpetas de corridas SWIFT-QLA para la grilla FCT
# Correr desde: /data/contrib/pad_140/pcolazo/lyman/more_power
# =============================================================================
set -euo pipefail

# --------------------------------------------------------------------- CONFIG
IC_DIR="/data/contrib/pad_140/pcolazo/IC_lyman_alpha/more_power"
REF_RUN="/data/contrib/pad_140/pcolazo/lyman/fct-box-80-1024"   # de donde copiar listas + binario
COOL_TAB="/data/contrib/pad_140/pcolazo/lyman/UV_dust1_CR1_G1_shield1.hdf5"
BASE="$(pwd)"

BOX=40                      # Mpc/h
HUBBLE=0.681
# La unidad de longitud interna es Mpc, pero BOX esta en Mpc/h.
# Los rangos de LineOfSight van en unidades INTERNAS: BOX/h.
BOXINT=$(awk -v b=$BOX -v h=$HUBBLE 'BEGIN{printf "%.4f", b/h}')
NGRID=1024
IC_SUFFIX="IC_N1024B040_200"   # prefijo de los IC (se le agrega _<MODELO>.hdf5)

A_BEGIN=0.004975124         # z = 200
A_END=0.4                   # z = 1.5

# softening: escalado x0.5 respecto del B80 (misma N, media caja)
SOFT_COM=0.0009
SOFT_PHYS=0.00035

MESH=512                    # mesh_side_length
PS_GRID=256

# SLURM
ACCOUNT="pad_140"
PARTITION="cpunode"
NODES=4
CPUS=64
WALLTIME="48:00:00"
MAXRUN=47.0                 # max_run_time del bloque Restarts (h)

# lanzamiento escalonado: cuantas mandar de una con ./submit_staged.sh
BATCH=3

MODELS=(NB_1 NB_2 NB_3 NB_4 NB_5 NB_6
        poisson_1 poisson_2 poisson_3 poisson_4 poisson_5 poisson_6)

# ---------------------------------------------------------------- pre-chequeos
echo "=== pre-chequeos ==="
for f in "$COOL_TAB" "$REF_RUN/swift_mpi" \
         "$REF_RUN/output.txt" "$REF_RUN/los_output_list.txt" "$REF_RUN/output_list_ps.txt"; do
  [[ -e "$f" ]] || { echo "  FALTA: $f"; exit 1; }
done
echo "  ok  tablas de cooling, binario y listas de output"

missing=0
declare -A ICPATH
for m in "${MODELS[@]}"; do
  # acepta el IC crudo o el ya floored
  for cand in "${IC_DIR}/${m}/${IC_SUFFIX}_${m}_floored.hdf5" \
              "${IC_DIR}/${m}/${IC_SUFFIX}_${m}.hdf5"; do
    if [[ -f "$cand" ]]; then ICPATH[$m]="$cand"; break; fi
  done
  if [[ -z "${ICPATH[$m]:-}" ]]; then
    echo "  FALTA IC: ${IC_DIR}/${m}/${IC_SUFFIX}_${m}.hdf5"; missing=1
  else
    sz=$(du -h "${ICPATH[$m]}" | cut -f1)
    printf "  ok  %-12s %s  (%s)\n" "$m" "$(basename "${ICPATH[$m]}")" "$sz"
  fi
done
[[ $missing -eq 0 ]] || { echo "Faltan ICs. Corre primero make_ics.sh y monofonIC."; exit 1; }

# ------------------------------------------------------------------- generacion
for m in "${MODELS[@]}"; do
  d="$BASE/$m"
  mkdir -p "$d"

  ln -sf "$REF_RUN/swift_mpi" "$d/swift_mpi"
  cp -n "$REF_RUN/output.txt"          "$d/" 2>/dev/null || true
  cp -n "$REF_RUN/los_output_list.txt" "$d/" 2>/dev/null || true
  cp -n "$REF_RUN/output_list_ps.txt"  "$d/" 2>/dev/null || true

  cat > "$d/${m}.yml" << EOF
MetaData:
  run_name:   fct-${BOX}-${m}

InternalUnitSystem:
  UnitMass_in_cgs:     1.98841e43
  UnitLength_in_cgs:   3.08567758e24
  UnitVelocity_in_cgs: 1e5
  UnitCurrent_in_cgs:  1
  UnitTemp_in_cgs:     1

Cosmology:
  Omega_cdm:      0.2560109
  Omega_lambda:   0.693922
  Omega_b:        0.0486000000000
  Omega_r:        7.79165e-05
  h:              0.681
  a_begin:        ${A_BEGIN}
  a_end:          ${A_END}

TimeIntegration:
  dt_min:     1e-10
  dt_max:     1e-2
  time_begin: 0
  time_end:   10

Snapshots:
  distributed:         1
  basename:            ${m}-lyman
  output_list_on:      1
  output_list:         ./output.txt

Statistics:
  scale_factor_first:  0.016
  delta_time:          1.01

Gravity:
  eta:                           0.025
  MAC:                           adaptive
  epsilon_fmm:                   0.001
  theta_cr:                      0.7
  use_tree_below_softening:      1
  mesh_side_length:              ${MESH}
  comoving_DM_softening:         ${SOFT_COM}
  max_physical_DM_softening:     ${SOFT_PHYS}
  comoving_baryon_softening:     ${SOFT_COM}
  max_physical_baryon_softening: ${SOFT_PHYS}

SPH:
  resolution_eta:        1.2348
  h_min_ratio:           1e-8
  h_max:                 2.0
  CFL_condition:         0.2
  minimal_temperature:   10
  initial_temperature:   268.7
  H_mass_fraction:       0.756

Scheduler:
  max_top_level_cells:   16
  cell_split_size:       200

InitialConditions:
  file_name: ${ICPATH[$m]}
  periodic:   1
  cleanup_h_factors: 0
  cleanup_velocity_factors: 0

LineOfSight:
  basename:                   los
  output_list_on:             1
  output_list:                los_output_list.txt
  num_along_x:                2048
  num_along_y:                2048
  num_along_z:                2048
  allowed_los_range_x:        [0, ${BOXINT}]
  allowed_los_range_y:        [0, ${BOXINT}]
  allowed_los_range_z:        [0, ${BOXINT}]
  range_when_shooting_down_x: [0, ${BOXINT}]
  range_when_shooting_down_y: [0, ${BOXINT}]
  range_when_shooting_down_z: [0, ${BOXINT}]

QLACooling:
  dir_name:                ${COOL_TAB}
  H_reion_z:               7.5
  H_reion_eV_p_H:          2.0
  He_reion_z_centre:       3.0
  He_reion_z_sigma:        0.5
  He_reion_eV_p_H:         2.0
  rapid_cooling_threshold: 0.333333

QLAStarFormation:
  over_density:              1000

QLAEntropyFloor:
  density_threshold_H_p_cm3: 0.1
  over_density_threshold:    10.
  temperature_norm_K:        8000

Restarts:
  enable:             1
  onexit:             0
  delta_hours:        3.0
  max_run_time:       ${MAXRUN}
  resubmit_on_exit:   1
  resubmit_command:   sbatch ./run.sh 1

PowerSpectrum:
  grid_side_length: ${PS_GRID}
  num_folds:        5
  fold_factor:      4
  window_order:     3
  requested_spectra: ["matter-matter", "cdm-cdm", "gas-gas"]
  output_list_on:   1
  output_list:      ./output_list_ps.txt

Neutrino:
  use_model_none: 1
EOF

  cat > "$d/run.sh" << EOF
#!/bin/bash
#SBATCH --account=${ACCOUNT}
#SBATCH --job-name=sw_${m}
#SBATCH --output=aa_swift_%j.out
#SBATCH --error=aa_swift_%j.err
#SBATCH --nodes=${NODES}
#SBATCH --ntasks=${NODES}
#SBATCH --cpus-per-task=${CPUS}
#SBATCH --partition=${PARTITION}
#SBATCH --time=${WALLTIME}

module purge
module load intel/2024.0.0
module load impi/2021.11
module load fftw/3.3.10
module load phdf5/1.14.0
module load metis/5.1.0
module load gsl/2.8

export I_MPI_FABRICS=shm:ofi
export I_MPI_OFI_PROVIDER=psm3
export FI_PROVIDER=psm3
export I_MPI_PIN=off

RUNDIR="${d}"
cd "\$RUNDIR" || exit 1

# \$1 = 1  ->  restart (lo pasa resubmit_command)
if [[ "\${1:-0}" == "1" ]]; then RESTART="-r"; else RESTART=""; fi

mpiexec -np \$SLURM_NTASKS "\$RUNDIR/swift_mpi" \$RESTART -v 1 \\
        --cosmology --line-of-sight --self-gravity --power --quick-lyman-alpha \\
        --threads=\$SLURM_CPUS_PER_TASK ${m}.yml
EOF

  chmod +x "$d/run.sh"
  echo "  creado  $m/"
done

# ------------------------------------------------------------------ lanzadores
cat > submit_staged.sh << EOF
#!/bin/bash
# Lanza de a ${BATCH}. Volver a correr cuando terminen las anteriores.
ALL=(${MODELS[@]})
RUNNING=\$(squeue -u \$USER -h -o "%j" | grep -c '^sw_' || true)
LEFT=\$(( ${BATCH} - RUNNING ))
[[ \$LEFT -le 0 ]] && { echo "Ya hay \$RUNNING corriendo (tope ${BATCH})."; exit 0; }

n=0
for m in "\${ALL[@]}"; do
  [[ \$n -ge \$LEFT ]] && break
  if squeue -u \$USER -h -o "%j" | grep -q "^sw_\$m\\\$"; then continue; fi
  if [[ -f "\$m/.submitted" ]]; then continue; fi
  ( cd "\$m" && sbatch run.sh && touch .submitted )
  n=\$((n+1))
done
echo "Lanzadas \$n.  Volver a correr este script cuando terminen."
EOF
chmod +x submit_staged.sh

cat > status.sh << 'EOF'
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
EOF
chmod +x status.sh

echo
echo "Listo. ${#MODELS[@]} carpetas + submit_staged.sh + status.sh"
echo "  1) revisa:    cat NB_1/NB_1.yml"
echo "  2) UNA sola:  cd NB_1 && sbatch run.sh      <-- hacer esto primero"
echo "  3) escalona:  ./submit_staged.sh            (de a ${BATCH})"
echo "  4) estado:    ./status.sh"
