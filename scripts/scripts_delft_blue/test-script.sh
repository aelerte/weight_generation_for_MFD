#!/bin/bash

#SBATCH --job-name="Py_pi"
#SBATCH --time=00:10:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=compute
#SBATCH --mem-per-cpu=1GB
#SBATCH --account=Education-EEMCS-Courses-CSE3000 
#SBATCH --output="output.out"
#SBATCH --error="error.err"


echo "Starting job"

export GRB_LICENSE_FILE=/apps/generic/gurobi/12.0.0/linux64/lib/gurobi.lic

strain=2
seed=0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ls >> out
ls -la >> out
srun python /scripts/run_gridsearch_haplotypes_perfect_graphs.py > output.out

echo "Finished, exiting"