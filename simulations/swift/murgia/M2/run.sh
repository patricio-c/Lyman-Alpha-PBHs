#!/bin/bash
#SBATCH --account=pad_140
#SBATCH --job-name=M2_qla
#SBATCH --output=aa_swift_%j.out
#SBATCH --error=aa_swift_%j.err
#SBATCH --nodes=4
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=64
#SBATCH --partition=cpunode
#SBATCH --time=48:00:00

module purge
module load intel/2024.0.0
module load impi/2021.11
module load fftw/3.3.10
module load phdf5/1.14.0
module load metis/5.1.0
module load gsl/2.8
##module load numactl/2.0.19

export I_MPI_FABRICS=shm:ofi
export I_MPI_OFI_PROVIDER=psm3
export FI_PROVIDER=psm3
export I_MPI_PIN=off
export I_MPI_EXTRA_FILESYSTEM=1
export I_MPI_EXTRA_FILESYSTEM_FORCE=gpfs

# srun aborta si hereda mas de una variable de memoria del job
unset SLURM_MEM_PER_NODE
unset SLURM_MEM_PER_CPU
unset SLURM_MEM_PER_GPU

RUNDIR="/data/contrib/pad_140/pcolazo/lyman/murgia/M2"
SWIFT_BIN="$RUNDIR/swift_mpi"

echo "romio_cb_write disable" > "$RUNDIR/romio_hints"
export ROMIO_HINTS="$RUNDIR/romio_hints"
cd "$RUNDIR" || exit 1

if [ "$1" == "1" ]; then
    RESTART_FLAG="-r"
    echo ">>> Modo RESTART"
else
    RESTART_FLAG=""
    echo ">>> Arranque LIMPIO desde ICs"
fi

mpiexec -np $SLURM_NTASKS "$SWIFT_BIN" $RESTART_FLAG -v 1 --cosmology --line-of-sight \
    --self-gravity --power --quick-lyman-alpha \
    --threads=$SLURM_CPUS_PER_TASK M2.yml
    
