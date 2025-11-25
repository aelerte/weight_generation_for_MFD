import networkx as nx
import argparse
import flowpaths as fp
import numpy as np
import csv
import os
from copy import deepcopy
import time
import json
from k_least_absolute_errors import process_graph_k_least

def main():
    for i in range (2,9):
        for j in range(0, 10):
            graph_file = "data\gridsearch_haplotypes_perfect_graphs\graph_2000_" + str(i) + "_" + str(j) + ".gfa"
            output_file = "solutions\gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            abundance_file = "data\gridsearch_haplotypes_perfect_graphs\\abundances_2000_" + str(i) + "_" + str(j) + ".txt"

            try:
                runtime, nodes, edges, paths, weights = process_graph_k_least(graph_file, abundance_file)
                with open(output_file, "w") as f:
                    json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            except Exception as e:
                print(f"Failed for {graph_file}, {abundance_file}")

if __name__ == "__main__":
    main()