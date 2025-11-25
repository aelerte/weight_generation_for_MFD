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
    for i in range (2,5):
        for j in range(0, 9):
            graph_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_graph.gfa"
            output_file = "solutions\MFD_HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "_solution.json"
            abundance_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_node_abundances.txt"

            try:
                runtime, nodes, edges, paths, weights = process_graph_k_least_with_k(graph_file, abundance_file, i)
                with open(output_file, "w") as f:
                    json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            except Exception as e:
                print(f"Failed for {graph_file}, {abundance_file}")

if __name__ == "__main__":
    main()