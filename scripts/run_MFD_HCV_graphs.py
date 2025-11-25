import networkx as nx
import argparse
import flowpaths as fp
import numpy as np
import csv
import os
from copy import deepcopy
import time
import json
from k_least_absolute_errors import process_graph_k_least_with_k

def main():
    for i in range (3,7):
        for j in range(0, 9):
            graph_file = "data\HCV_graphs\\" + str(i) + "-strain_seed_" + str(j) + "\mod_graph_remapped.gfa"
            output_file = "solutions\MFD_HCV_graphs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            abundance_file = "data\HCV_graphs\\" + str(i) + "-strain_seed_" + str(j) + "\\node_abundance_remapped.txt"

            try:
                runtime, nodes, edges, paths, weights = process_graph_k_least_with_k(graph_file, abundance_file, i)
                with open(output_file, "w") as f:
                    json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            except Exception as e:
                print(f"Failed for {graph_file}, {abundance_file}")

if __name__ == "__main__":
    main()