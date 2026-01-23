# Weight generation for MFD
This repository is submitted as part of the CSE3000 course for BSc CSE at TU Delft

## Weight generation sets
THe goal of generating sets to use in MFD problems is to reduce the runtime of the ILP solver using the Flowpaths (https://algbio.github.io/flowpaths/) package. 

## Running experiments
To run the experiments, the bash scripts in the repository must be used (run-xyz-graphs.sh). Locally, the data used for the graphs must be uploaded to the repository and the paths should align to the ones in the run_xyz_graphs.py scripts in the scripts folder. 

## Analysis
In the analysis folder, many different algorithms for generating tables, graphs and numerical results is included. These also rely on a correct paths to solution files or reference files.
