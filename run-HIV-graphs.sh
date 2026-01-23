#!/bin/bash

#SBATCH --job-name="HIV_cluster_based_k_agglomerative_clustering_64"
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=3968MB
#SBATCH --partition=compute
#SBATCH --account=Education-EEMCS-Courses-CSE3000 
#SBATCH --output="HIV_cluster_based_k_agglomerative_clustering_64.out"
#SBATCH --error="error_HIV_cluster_based_k_agglomerative_clustering_64.err"


echo "Starting job"

export GRB_LICENSE_FILE=/apps/generic/gurobi/12.0.0/linux64/lib/gurobi.lic

strain=2
seed=0

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ls >> out
ls -la >> out
srun python scripts/run_HIV_8000_graphs.py > HIV_cluster_based_k_agglomerative_clustering_64.out

echo "Finished, exiting"