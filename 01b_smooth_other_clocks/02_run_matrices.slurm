#!/bin/bash
#SBATCH --job-name=matrix_gen
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=stevbroo@iu.edu
#SBATCH --account=r00302
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/matrix_%a.out
#SBATCH --array=1-144  

module load conda

#conda activate /N/project/ICMH/Projects/project_clock/envs/array
conda activate ../envs/array

# Run the worker script with the array ID
Rscript worker_matrix.R $SLURM_ARRAY_TASK_ID