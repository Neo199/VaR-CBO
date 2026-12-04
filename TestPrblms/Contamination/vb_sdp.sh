#!/bin/bash -l
#SBATCH --job-name="vb_sdp"

# specify number of tasks/cores per node required
#SBATCH --array=1-20              # 20 tasks (one per instance)
#SBATCH --cpus-per-task=2         # VB+SDP requires far less CPU than Stan+GA!

# specify the walltime (e.g., 2 hours is more than enough for VB-SDP)
#SBATCH -t 10:00:00

# set to email at start, end and failed jobs
#SBATCH --mail-type=ALL
#SBATCH --mail-user=niyati.seth@ucdconnect.ie

# Load compiler and library environment
module load intel-oneapi-compilers/2023.2.4-gcc-11.5.0-6uvfkah
module load intel-oneapi-mpi/2021.14.0-gcc-11.5.0-hjmtgxa
module load intel-oneapi-mkl/2024.2.2-gcc-11.5.0-hjitxos
module load gcc/11.5.0-gcc-11.5.0-vdl6dwy

# Run from current directory
cd $SLURM_SUBMIT_DIR

# Run standalone R script for VB-SDP
srun /home/people/20204013/r450/bin/Rscript vb_sdp_only.R $SLURM_ARRAY_TASK_ID