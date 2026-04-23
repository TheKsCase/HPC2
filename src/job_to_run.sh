#!/bin/bash
#SBATCH --job-name=kriging_parallel          # Name of your job
#SBATCH --output=petsc_output_%j.txt  # File for standard output (%j inserts JobID)
#SBATCH --nodes=2                     # Number of physical nodes
#SBATCH --ntasks-per-node=20          # MPI tasks per node (total 80)
#SBATCH --time=01:00:00               # Wall clock time (HH:MM:SS)
#SBATCH --clusters=ub-hpc
#SBATCH --account=bcsatho  # Double check if 'grp-' is part of the partition name
#SBATCH --partition=class # general-compute  Double check if 'grp-' is part of the partition name
#SBATCH --mem-per-cpu=64G
#SBATCH --qos=class # general-compute

# 1. Clear any existing modules to prevent conflicts
model purge

# 2. Load the toolchain and PETSc module
module load gcc
module load openmpi
module load petsc

make kriging_PETSc

# 4. Run the program using srun (Slurm's built-in MPI runner)
# Do NOT use 'mpirun' or 'mpiexec' on CCR compute nodes; 'srun' is better integrated.
srun ./kriging_PETSc

