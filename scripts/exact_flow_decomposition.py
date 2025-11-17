import networkx as nx
import argparse
import flowpaths as fp
import numpy as np
import csv
import os
from copy import deepcopy
import time
import json


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-g', '--graph_file', dest='graph_file', type=str, required=True)
    parser.add_argument('-a', '--abundance_file', dest='abundance_file', type=str, required=True)
    parser.add_argument('-o', '--output_file', dest='output_file', type=str, required=True)
    args = parser.parse_args()


    graph_file = args.graph_file
    output_file = args.output_file
    abundance_file = args.abundance_file

    try:
        runtime, nodes, edges, paths, weights = process_graph_k_least(graph_file, abundance_file)
        with open(output_file, "w") as f:
            json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
    except Exception as e:
        print(f"Failed for {graph_file}, {abundance_file}")



def convert_gfa_to_networkx(gfa_file, abundance_file):
    network = nx.DiGraph()
    network.graph["id"] = gfa_file
    subpaths = []
    with open(abundance_file, 'r') as f:
        for line in f:
            line = line.rstrip('\n').split(':')
            network.add_node(line[0], flow=float(line[1]))

    with open(gfa_file, 'r') as f:
        for line in f:
            line = line.rstrip('\n').split('\t')
            if line[0] == 'L':
                network.add_edge(line[1], line[3])
            if line[0] == 'P':
                path_nodes = [node.strip('+') for node in line[2].split(',')]
                if path_nodes[0] != path_nodes[0].strip('-'):
                    path_nodes = [node.strip('-') for node in line[2].split(',')][::-1]
                subpaths.append(path_nodes)
            if line[0] == 'S':
                network.nodes[line[1]]['sequence'] = line[2]
    return network, subpaths


def process_graph(graph_file, abundance_file):
    graph, subpath_constraints_nodes = convert_gfa_to_networkx(graph_file, abundance_file)

    neGraph = fp.NodeExpandedDiGraph(graph, node_flow_attr="flow")
    neGraph.graph["id"] = f'graph_{graph_file}'
    efd_model = fp.MinFlowDecomp(
            neGraph,
            flow_attr="flow",
            subpath_constraints=neGraph.get_expanded_subpath_constraints(subpath_constraints_nodes),
            elements_to_ignore=neGraph.edges_to_ignore,
            # strict_subpath_constraints=constraints,
            # solver_options = {"time_limit": 14400}
        )
    efd_model.solve()
    solution = efd_model.get_solution()
    time = efd_model.solve_statistics["mfd_solve_time"]
    paths = solution["paths"]
    weights = solution["weights"]
    return time, neGraph.number_of_nodes(), neGraph.number_of_edges(), paths, weights

def process_graph_k_least(graph_file, abundance_file):
    graph, subpath_constraints_nodes = convert_gfa_to_networkx(graph_file, abundance_file)

    neGraph = fp.NodeExpandedDiGraph(graph, node_flow_attr="flow")
    neGraph.graph["id"] = f'graph_{graph_file}'

    print('graph generated')

    try:
        klae_model = fp.kLeastAbsErrors(
                neGraph,
                k=4,
                flow_attr="flow",
                elements_to_ignore=neGraph.edges_to_ignore,
                solution_weights_superset=[23, 8, 4, 24],
                solver_options={"external_solver": "gurobi", "threads": 8, "log_to_console": "true"}
                )
    except Exception as e: print(e)

    print('model created')
    klae_model.solve()
    solution = klae_model.get_solution()
    time = "TBI"
    paths = solution["paths"]
    weights = solution["weights"]
    return time, neGraph.number_of_nodes(), neGraph.number_of_edges(), paths, weights


if __name__ == "__main__":
    main()
