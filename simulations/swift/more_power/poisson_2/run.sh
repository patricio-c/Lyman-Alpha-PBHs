#!/bin/bash
#SBATCH --account=pad_140
#SBATCH --job-name=sw_poisson_2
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

RUNDIR="/data/contrib/pad_140/pcolazo/lyman/more_power/poisson_2"
cd "$RUNDIR" || exit 1

# $1 = 1  ->  restart (lo pasa resubmit_command)
if [[ "${1:-0}" == "1" ]]; then RESTART="-r"; else RESTART=""; fi

mpiexec -np $SLURM_NTASKS "$RUNDIR/swift_mpi" $RESTART -v 1 \
        --cosmology --line-of-sight --self-gravity --power --quick-lyman-alpha \
        --threads=$SLURM_CPUS_PER_TASK poisson_2.yml
