#!/bin/bash
# =============================================================================
# Genera las 12 carpetas de ICs monofonIC para la grilla FCT
# Correr desde: /data/contrib/pad_140/pcolazo/IC_lyman_alpha/more_power
# =============================================================================
set -euo pipefail

# --------------------------------------------------------------------- CONFIG
TF_DIR="../tf_z/grilla12"      # donde estan los tf_200_<MODELO>_<CONV>.csv
CONV="camb"                    # 'camb' o 'monofonic'  <-- DEBE matchear el notebook
BOX=40.00
GRID=1024
ZSTART=200.0
ACCOUNT="pad_140"
PARTITION="cpunode"            # 'testing' solo para pruebas de 30 min
WALLTIME="01:00:00"

# ojo: si CONV=monofonic  ->  DoBaryonVrel debe ser yes
#      si CONV=camb       ->  DoBaryonVrel debe ser no
if [[ "$CONV" == "monofonic" ]]; then VREL="yes"; else VREL="no"; fi

MODELS=(NB_1 NB_2 NB_3 NB_4 NB_5 NB_6
        poisson_1 poisson_2 poisson_3 poisson_4 poisson_5 poisson_6)

# --------------------------------------------------------------- chequeo previo
echo "=== chequeando TFs en $TF_DIR ==="
missing=0
for m in "${MODELS[@]}"; do
  tf="${TF_DIR}/tf_$(printf '%.0f' "$ZSTART")_${m}_${CONV}.csv"
  if [[ -f "$tf" ]]; then
    ncol=$(awk 'NR==1{print NF; exit}' "$tf")
    nrow=$(wc -l < "$tf")
    [[ "$ncol" -eq 13 ]] || { echo "  !! $m: $ncol columnas (esperaba 13)"; missing=1; }
    printf "  ok  %-12s %s filas, %s cols\n" "$m" "$nrow" "$ncol"
  else
    echo "  FALTA: $tf"; missing=1
  fi
done
[[ $missing -eq 0 ]] || { echo "Faltan TFs o tienen formato raro. Aborto."; exit 1; }

# ------------------------------------------------------------------- generacion
for m in "${MODELS[@]}"; do
  d="$m"
  mkdir -p "$d"
  TF_ABS="$(cd "$(dirname "$TF_DIR")" && pwd)/$(basename "$TF_DIR")/tf_$(printf '%.0f' "$ZSTART")_${m}_${CONV}.csv"

  cat > "$d/conf.conf" << EOF
#########################################################################################
# monofonIC - grilla FCT - modelo ${m}
#########################################################################################

[setup]
GridRes         = ${GRID}
BoxLength       = ${BOX}
zstart          = ${ZSTART}
LPTorder        = 2

DoBaryons       = yes
DoBaryonVrel    = yes

DoFixing        = no
DoInversion     = no

ParticleLoad     = sc
ParticleMaskType = 2

DoDensityVelocityCorr = yes
WithNeutrinos         = yes
DoNeutrinoParticles   = no

#########################################################################################
[cosmology]
ParameterSet    = none

Omega_m         = 0.306
Omega_b         = 0.0486
Omega_L         = 0.693922
H0              = 68.1
nspec           = 0.967
sigma_8         = 0.8116    ### A_s             = 2.0993736148e-09
Tcmb            = 2.7255
k_p             = 0.05
N_ur            = 2.0308
m_nu1           = 0.06
m_nu2           = 0
m_nu3           = 0
deg_nu1         = 1.0
deg_nu2         = 0.0
deg_nu3         = 0.0
w_0             = -1.0
w_a             = 0.0

ZeroRadiation   = false

transfer        = CAMB_file
transfer_file   = ${TF_ABS}
ztarget         = ${ZSTART%.*}

#########################################################################################
[random]
generator      = PANPHASIA
descriptor     = [Panph6,L20,(235287,445214,422255),S1,KK1025,CH-999,COLIBRE050]
PanphasiaMinRootResolution = 1024

#########################################################################################
[execution]
NumThreads      = 8

#########################################################################################
[output]
format          = SWIFT
filename        = IC_N${GRID}B0${BOX%.*}_${ZSTART%.*}_${m}.hdf5
UseLongids      = true
EOF

  cat > "$d/run.sh" << EOF
#!/bin/bash
#SBATCH --account=${ACCOUNT}
#SBATCH --job-name=ic_${m}
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=8
#SBATCH --partition=${PARTITION}
#SBATCH --mem=240G
#SBATCH --time=${WALLTIME}
#SBATCH --output=slurm-ic_${m}-%j.out

module purge
module load monofonic/2.0

export OMP_NUM_THREADS=8
export OMP_PROC_BIND=spread
export OMP_PLACES=cores

mpirun -np 8 --map-by ppr:4:socket:PE=8 --bind-to core monofonIC conf.conf

sacct -j \$SLURM_JOBID --format=JobID,JobName,MaxRSS,MaxVMSize,Elapsed,ExitCode
EOF

  chmod +x "$d/run.sh"
  echo "  creado  $d/"
done

# ------------------------------------------------------------------ lanzadores
cat > submit_all.sh << 'EOF'
#!/bin/bash
# lanza las 12. Comentar las que no quieras.
for d in NB_1 NB_2 NB_3 NB_4 NB_5 NB_6 \
         poisson_1 poisson_2 poisson_3 poisson_4 poisson_5 poisson_6; do
  ( cd "$d" && sbatch run.sh )
done
EOF
chmod +x submit_all.sh

cat > check_ics.sh << 'EOF'
#!/bin/bash
# verifica que cada IC exista, tenga el N correcto y masas positivas
for d in NB_* poisson_*; do
  f=$(ls "$d"/IC_*.hdf5 2>/dev/null | head -1)
  if [[ -z "$f" ]]; then printf "  %-12s SIN IC\n" "$d"; continue; fi
  python3 - "$d" "$f" << 'PY'
import sys, h5py, numpy as np
d, f = sys.argv[1], sys.argv[2]
with h5py.File(f) as h:
    n = h['Header'].attrs['NumPart_Total']
    out = [f"N_dm={n[1]:>12d}  N_gas={n[0]:>12d}"]
    for pt, nm in ((0,'gas'), (1,'dm')):
        k = f'PartType{pt}/Masses'
        if k in h:
            mm = h[k][:]
            neg = int((mm <= 0).sum())
            out.append(f"{nm}: m=[{mm.min():.3e},{mm.max():.3e}]" + (f"  NEG={neg}" if neg else ""))
    print(f"  {d:<12} " + "  ".join(out))
PY
done
EOF
chmod +x check_ics.sh

echo
echo "Listo. ${#MODELS[@]} carpetas + submit_all.sh + check_ics.sh"
echo "  1) revisa una:   cat NB_1/conf.conf"
echo "  2) prueba una:   cd NB_1 && sbatch run.sh"
echo "  3) todas:        ./submit_all.sh"
echo "  4) verifica:     ./check_ics.sh"
