#!/bin/bash
#SBATCH --job-name=matrix_gen
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=stevbroo@iu.edu
#SBATCH --account=r00302
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=logs/matrix_%a.out
#SBATCH --array=1-144  

# Load your R module
module load r

# Run the worker script with the array ID
Rscript worker_matrix.R $SLURM_ARRAY_TASK_ID