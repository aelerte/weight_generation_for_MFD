import networkx as nx
import argparse
import flowpaths as fp
import numpy as np
import csv
import os
from copy import deepcopy
import time
import json
from k_least_absolute_errors import process_graph_no_weights, process_graph_with_weights, process_graph_with_partial_weights
from weight_generation_methods.powers_of_x import powers_of_x
from weight_generation_methods.cluster_based_k import cluster_based_k
from weight_generation_methods.mgs_with_clustering import mgs_with_clustering

def main():
    print(os.getcwd())
    for i in range (2,10):
        for j in range(0, 10):
            # graph_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_graph.gfa"
            # output_file = "solutions\HIV_8000_graphs\\no_weights\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "_solution.json"
            # abundance_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_node_abundances.txt"

            # try:
            #     runtime, nodes, edges, paths, weights = process_graph_no_weights(graph_file, abundance_file)
            #     with open(output_file, "w") as f:
            #         json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            # except Exception as e:
            #     print(f"Failed (none) for {graph_file}, {abundance_file}", e)

            # graph_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_graph.gfa"
            # output_file = "solutions\HIV_8000_graphs\\powers_of_2\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "_solution.json"
            # abundance_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_node_abundances.txt"

            # try:
            #     runtime, nodes, edges, paths, weights = process_graph_with_weights(graph_file, abundance_file, powers_of_x)
            #     with open(output_file, "w") as f:
            #         json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            # except Exception as e:
            #     print(f"Failed (powers 2) for {graph_file}, {abundance_file}", e)

            # graph_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_graph.gfa"
            # output_file = "solutions\HIV_8000_graphs\\cluster_based_k\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "_solution.json"
            # abundance_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_node_abundances.txt"

            # try:
            #     runtime, nodes, edges, paths, weights = process_graph_with_weights(graph_file, abundance_file, cluster_based_k)
            #     with open(output_file, "w") as f:
            #         print(runtime, paths, weights)
            #         json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            # except Exception as e:
            #     print(f"Failed (cluster k) for {graph_file}, {abundance_file}", e)

            graph_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_graph.gfa"
            output_file = "solutions\HIV_8000_graphs\\mgs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "_solution.json"
            abundance_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_node_abundances.txt"

            try:
                runtime, nodes, edges, paths, weights = process_graph_with_weights(graph_file, abundance_file, mgs_with_clustering)
                with open(output_file, "w") as f:
                    print(runtime, paths, weights)
                    json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            except Exception as e:
                print(f"Failed (mgs) for {graph_file}, {abundance_file}", e)

            # graph_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_graph.gfa"
            # output_file = "solutions\HIV_8000_graphs\\partial_weights\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "_solution.json"
            # abundance_file = "data\HIV_8000_graphs\\" + str(i) + "-strain_seed_" + str(j + (i - 2) * 10) + "\\final_node_abundances.txt"

            # try:
            #     runtime, nodes, edges, paths, weights = process_graph_with_partial_weights(graph_file, abundance_file)
            #     with open(output_file, "w") as f:
            #         print(runtime, paths, weights)
            #         json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
            # except Exception as e:
            #     print(f"Failed (partial) for {graph_file}, {abundance_file}", e)


if __name__ == "__main__":
    main()