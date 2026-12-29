#!/bin/bash
#SBATCH --account=pad_140
#SBATCH --job-name=swift_40_1024_qla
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

export I_MPI_FABRICS=shm:ofi
export I_MPI_OFI_PROVIDER=psm3
export FI_PROVIDER=psm3
export I_MPI_PIN=off

SWIFT_BIN="/data/contrib/pad_140/pcolazo/lyman/fct-box-80-1024/swift_mpi"

cd /data/contrib/pad_140/pcolazo/lyman/fct-box-80-1024 || exit 1

mpiexec -np $SLURM_NTASKS "$SWIFT_BIN" -r -v 1 --cosmology --line-of-sight \
        --self-gravity --power --quick-lyman-alpha \
        --threads=$SLURM_CPUS_PER_TASK fct-80.yml
