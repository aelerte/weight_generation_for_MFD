#!/bin/bash

#SBATCH --job-name="HIV_mgs"
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2GB
#SBATCH --partition=compute
#SBATCH --account=Education-EEMCS-Courses-CSE3000 
#SBATCH --output="HIV_mgs.out"
#SBATCH --error="error.err"


echo "Starting job"

export GRB_LICENSE_FILE=/apps/generic/gurobi/12.0.0/linux64/lib/gurobi.lic

strain=2
seed=0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ls >> out
ls -la >> out
srun python scripts/run_HIV_8000_graphs.py > HIV_mgs.out

echo "Finished, exiting"