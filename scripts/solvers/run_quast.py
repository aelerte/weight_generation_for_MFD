import os
import re
import subprocess
from pathlib import Path
import shutil
import time

# In flow_paths container:
# apptainer shell /
#   --bind /tudelft.net/staff-umbrella/FlowDecomposition/flowpaths:/mnt/flowpaths /
#   --bind /tudelft.net/staff-umbrella/FlowDecomposition/flow_assembly/AssemblyFlowDecomposition/Data:/mnt/data /
#   --bind /tudelft.net/staff-umbrella/FlowDecomposition/flow_assembly/run_flowpaths:/mnt/run_flowpaths /
#   containers/flow_paths/flow-paths.sif



# output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs/cluster_based_k")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs/cluster_based_k")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)

# output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs/powers_of_2")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs/powers_of_2")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)

# output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs/no_weights")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs/no_weights")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)

        # output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs_003/cluster_based_k")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs_003/cluster_based_k")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)

# output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs_003/powers_of_2")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs_003/powers_of_2")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)

# output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs_003/no_weights")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs_003/no_weights")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)

# output_dir = Path("analysis/quast/fasta_solutions/HIV/powers_of_2_agglomerative_clustering")  # Your solution files
# output_dir = Path("analysis/quast/fasta_solutions/HCV/powers_of_2_agglomerative_clustering_agglomerative_clustering")  # Your solution files
output_dir = Path("analysis/quast/fasta_solutions/noisy_graphs_003/mgs")  # Your solution files

quast_output_base = Path("analysis/quast/noisy_graphs_003/mgs")  # Final results location

#reference_base = Path("data/HCV_reads")  # Ground truth location
# reference_base = Path("data/HIV_8000_reads")  # Ground truth location
reference_base = Path("data/gridsearch_haplotypes_perfect_graphs")


# Ensure result base exists
quast_output_base.mkdir(parents=True, exist_ok=True)

# Pattern to match output files like solution_6_1
# pattern = re.compile(r"haps_(/d+)_(/d+)$")
# pattern = re.compile(r"(/d+)-strain_seed_(/d+)$")
pattern = re.compile(r"solution_2000_(\d+)_(\d+)$")

for file in output_dir.iterdir():
    if file.is_file() or file.is_dir():
        print(file.stem)
        print(pattern)
        match = pattern.match(file.stem)
        if not match:
            print('no match')
            continue
        strain, seed = match.groups()
        if file.is_dir():
            # strain_file = f'{file}/filtered_contigs.fasta'
            strain_file = f'{file}/haps_{strain}_{seed}.fasta'
        else:
            strain_file = file

        
        # if strain != '5' and seed != '2' and seed != '5' and seed != '7' and seed != '8':
        #     continue
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"
        reference_file = reference_base / f"true_haps_2000_{strain}_{seed}.fasta" 
        # reference_file = reference_base / f"{strain}-strain_seed_{seed}/ground_truth_abundances.txt"

        print(reference_file)
        if not reference_file.exists():
            print(f"Reference file not found for strain {strain} seed {seed}, skipping.")
            continue

        print(f"Running QUAST for strain {strain}, seed {seed}...")

        quast_output = Path(f"{quast_output_base}/strain_{strain}_seed_{seed}")

        subprocess.run([
            "python3", "/mnt/c/Users/agnes/miniconda3/envs/viral_mfd/Scripts/quast.py", "-m", "500",
            "-r", str(reference_file),
            "-o", str(quast_output),
            # "-a", "one",
            # "--min-identity", "99.9",
            # "--ambiguity-score", "0.999",
            # "--unaligned-part-size", "150",
            # "--local-mis-size", "200",
            # "--report-all-metrics",
            str(strain_file)  
        ], check=True)