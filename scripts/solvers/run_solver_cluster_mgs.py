import os
import json
from scripts.solvers.k_least_absolute_errors import process_graph_no_weights, process_graph_with_weights, process_graph_with_partial_weights
from weight_generation_methods.powers_of_x import powers_of_x
from weight_generation_methods.cluster_based_k import cluster_based_k
from weight_generation_methods.mgs_with_clustering import mgs_with_clustering

def main():
    """
    runs all weight selection methods with the k-least-absolute-errors solver and perfect graphs
    graph data is taken from the data file 
    results are written to the solutions folder
    """
    print(os.getcwd())
    for i in range (2,10):
        for j in range(0, 10):
            graph_file = "data/new_graphs/graph_" + str(i) + "_" + str(j) + ".gfa"
            output_file = "solutions/new_graphs/no_weights/true_haps_" + str(i) + "_" + str(j) + ".json"
            abundance_file = "data/new_graphs/abundances_" + str(i) + "_" + str(j) + ".txt"

            try:
                runtime, nodes, edges, paths, weights, all_weights = process_graph_with_weights(graph_file, abundance_file, mgs_with_clustering)
                with open(output_file, "w") as f:
                    print(runtime, paths, weights)
                    json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights, "all_weights": all_weights}, f)
            except Exception as e:
                print(f"Failed (mgs) for {graph_file}, {abundance_file}", e)

            

if __name__ == "__main__":
    main()