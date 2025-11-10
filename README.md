# CSE3000-ViralMFD

## Viral MFD: Minimum flow decomposition for viral haplotype assembly

Viruses such as HIV or hepatitis C exist in patients not as a single genome, but as mixtures of slightly different genomes called haplotypes. Accurately reconstructing these haplotypes from sequencing data is important for tracking viral evolution, identifying drug resistance, and guiding treatment.

One way to model this problem is by using graphs: nodes represent pieces of the genome (contigs), and edges represent how they can be connected [1]. Finding haplotypes then becomes a problem of decomposing flows in this graph into a small number of paths – this is known as the Minimum Flow Decomposition (MFD) problem.

MFD is computationally hard: current methods work very well on simple cases, but quickly become too slow when the graphs are larger or more complex. A recent study [2] showed that an Integer Linear Programming (ILP) formulation of MFD can produce very accurate results, but it faces major runtime bottlenecks.

This opens several interesting directions for exploration:
- Can we relax constraints or optimize the ILP?
- How robust is the method to noise in the input?
- What makes some graphs easier or harder to solve?
- Can we improve the input assemblies before decomposition?
- Can heuristics or parallelization make the algorithm faster?

## Starting point
These research questions build on the work done by MSc student Rael Huizenga (https://repository.tudelft.nl/record/uuid:fe6b1f15-e029-48ae-9080-8cef87c771c0). 
In this repository, you find a single script as a starting point for exact flow decomposition. This script is edited from Rael's version (https://github.com/Raelhuizenga/MinimumFlowDecomposition). 
This script solves the exact flow decomposition problem with subpath constraints on a contig variation graph.

## Dependencies & installation
The exact flow decomposition is done using the Flowpaths package (https://github.com/algbio/flowpaths). It has an extensive documentation that you can refer to: https://algbio.github.io/flowpaths/

To install flowpaths, you can simply run `pip install flowpaths`. I recommend doing this in a clean Conda environment by running:
```
conda create --name viral_mfd python=3
conda activate viral_mfd
pip install flowpaths
```


## Usage
Once you have installed flowpaths and your environment is active, you can run a small example to test:
```
python scripts/exact_flow_decomposition.py -a example/abundances_2000_4_1.txt -g example/graph_2000_4_1.gfa -o example/solution_2000_4_1.json
```
This should produce a solution consisting of paths and weights, written to `solution_2000_4_1.json` in the example directory.

## License
MIT license

## References
[1] Sung W-YJ, Baaijens JA. Algorithms for short-read viral haplotype reconstruction: Challenges, solutions, and perspectives. Methods Mol Biol. 2025;2955: 89–109.

[2] Huizenga RR. Minimum Flow Decomposition for haplotype-aware genome assembly. 2025. Available: https://repository.tudelft.nl/record/uuid:fe6b1f15-e029-48ae-9080-8cef87c771c0
