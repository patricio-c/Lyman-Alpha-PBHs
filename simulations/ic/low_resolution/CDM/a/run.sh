#!/bin/bash
#SBATCH --account=pad_140
#SBATCH --job-name=1024
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=8
#SBATCH --partition=cpunode
#SBATCH --mem=240G
#SBATCH --time=02:20:00

module purge
module load monofonic/2.0

export OMP_NUM_THREADS=8
export OMP_PROC_BIND=spread
export OMP_PLACES=cores

mpirun -np 8 --map-by ppr:4:socket:PE=8 --bind-to core monofonIC conf.conf

sacct -j $SLURM_JOBID --format=JobID,JobName,MaxRSS,MaxVMSize,Elapsed,ExitCode
