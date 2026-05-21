import networkx as nx # type: ignore
import argparse
import flowpaths
import time
import json
from scripts.weight_generation_methods.cluster_based_k import cluster_based_k
from scripts.weight_generation_methods.partial_weights import reduce_graph


def main():
    """
    runs the k-least-absolute-erors solver for a specific graph instance
    """
    parser = argparse.ArgumentParser()
    parser.add_argument('-g', '--graph_file', dest='graph_file', type=str, required=True)
    parser.add_argument('-a', '--abundance_file', dest='abundance_file', type=str, required=True)
    parser.add_argument('-o', '--output_file', dest='output_file', type=str, required=True)
    args = parser.parse_args()


    graph_file = args.graph_file
    output_file = args.output_file
    abundance_file = args.abundance_file

    try:
        runtime, nodes, edges, paths, weights = process_graph_no_weights(graph_file, abundance_file)
        with open(output_file, "w") as f:
            json.dump({ "time": runtime, "num_vertices": nodes, "num_edges": edges, "paths": paths, "weights": weights}, f)
    except Exception:
        print(f"Failed for {graph_file}, {abundance_file}")



def convert_gfa_to_networkx(gfa_file, abundance_file):
    """
    convert_gfa_to_network converts a gfa file and abundance file to a weighted graph

    :param gfa_file: gfa file with graph information
    :param abundance_file: file containing node abundances
    :return graph constucted from the file information
    """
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

def minimum_path_cover(graph_file, abundance_file):
    """
    minimum_path_cover calculates the minimum path cover for a graph 

    :param gfa_file: gfa file with graph information
    :param abundance_file: file containing node abundances
    :return MPC value for the graph
    """
    graph, subpath_constraints_nodes = convert_gfa_to_networkx(graph_file, abundance_file)

    neGraph = flowpaths.NodeExpandedDiGraph(graph, node_flow_attr="flow")
    neGraph.graph["id"] = f'graph_{graph_file}'

    mpc_model = flowpaths.MinPathCover(
            neGraph,
            subpath_constraints=neGraph.get_expanded_subpath_constraints(subpath_constraints_nodes))
    mpc_model.solve()
    solution = mpc_model.get_solution()
    k = len(solution["paths"])
    return k

def process_graph_no_weights(graph_file, abundance_file):
    """
    process_graph_no_weights runs k-least-absolute-errors solver on a graph with no weight optimization

    :param gfa_file: gfa file with graph information
    :param abundance_file: file containing node abundances
    """
    graph, subpath_constraints_nodes = convert_gfa_to_networkx(graph_file, abundance_file)

    neGraph = flowpaths.NodeExpandedDiGraph(graph, node_flow_attr="flow")
    neGraph.graph["id"] = f'graph_{graph_file}'

    print('graph', graph_file)

    k=minimum_path_cover(graph_file, abundance_file)
    print(k)

    start = time.time()

    try:
        klae_model = flowpaths.kLeastAbsErrors(
                neGraph,
                k=k,
                flow_attr="flow",
                elements_to_ignore=neGraph.edges_to_ignore,
                subpath_constraints=neGraph.get_expanded_subpath_constraints(subpath_constraints_nodes),
                solver_options={"external_solver": "gurobi", "threads": 8, "log_to_console": "true"}
                )
    except Exception as e: 
        print(e)

    print('model created')
    klae_model.solve()
    end = time.time()
    solution = klae_model.get_solution()
    runtime = end - start
    paths = solution["paths"]
    weights = solution["weights"]
    return runtime, neGraph.number_of_nodes(), neGraph.number_of_edges(), paths, weights

def process_graph_with_weights(graph_file, abundance_file, weight_function):
    """
    process_graph_no_weights runs k-least-absolute-errors solver on a graph with a weight optimization

    :param gfa_file: gfa file with graph information
    :param abundance_file: file containing node abundances
    :param weight_function: function that calculates the weight set for a graph
    """
    graph, subpath_constraints_nodes = convert_gfa_to_networkx(graph_file, abundance_file)

    neGraph = flowpaths.NodeExpandedDiGraph(graph, node_flow_attr="flow")
    neGraph.graph["id"] = f'graph_{graph_file}'

    print('graph', graph_file)

    k=minimum_path_cover(graph_file, abundance_file)
    print(k)

    start = time.time()

    weights=[]
    try:
        weights = weight_function(neGraph)
    except Exception as e:
        print(e)
    print(weights)

    # append a 0 weight if the weight set does not contain a 
    try:
        if(len(list(filter(lambda x: x < 0.1, weights))) == 0):
            weights.append(0)
    except Exception as e:
        print(e)

    try:
        klae_model = flowpaths.kLeastAbsErrors(
                neGraph,
                k=k,
                flow_attr="flow",
                elements_to_ignore=neGraph.edges_to_ignore,
                subpath_constraints=neGraph.get_expanded_subpath_constraints(subpath_constraints_nodes),
                solution_weights_superset=weights,
                solver_options={"external_solver": "gurobi", "threads": 8, "log_to_console": "true"}
                )
    except Exception as e: 
        print(e)

    print('model created')
    klae_model.solve()
    end = time.time()
    solution = klae_model.get_solution()
    runtime = end - start
    paths = solution["paths"]
    all_weights = weights
    weights = solution["weights"]
    return runtime, neGraph.number_of_nodes(), neGraph.number_of_edges(), paths, weights, all_weights

def process_graph_with_partial_weights(graph_file, abundance_file):
    """
    process_graph_with_partial_weights runs k-least-absolute-errors solver on a graph twice - once without a weight optimization and once with
    each iteration solves for MPC / 2 paths

    :param gfa_file: gfa file with graph information
    :param abundance_file: file containing node abundances
    """
    graph, subpath_constraints_nodes = convert_gfa_to_networkx(graph_file, abundance_file)

    neGraph = flowpaths.NodeExpandedDiGraph(graph, node_flow_attr="flow")
    neGraph.graph["id"] = f'graph_{graph_file}'

    print('graph', graph_file)

    k=minimum_path_cover(graph_file, abundance_file)
    print(k)

    start = time.time()

    weights = cluster_based_k(neGraph)
    print(weights)
    try:
        if(len(list(filter(lambda x: x < 0.1, weights))) == 0):
            weights.append(0)
    except Exception as e:
        print(e)
    
    weights = sorted(weights)
    half_k = round(k/2)
    weights = weights[1:round(half_k * 1.5)]
    weights  = weights + weights

    try:
        klae_model = flowpaths.kLeastAbsErrors(
                neGraph,
                k=half_k,
                flow_attr="flow",
                elements_to_ignore=neGraph.edges_to_ignore,
                solution_weights_superset=weights,
                subpath_constraints=neGraph.get_expanded_subpath_constraints(subpath_constraints_nodes),
                subpath_constraints_coverage=0.4,
                solver_options={"external_solver": "gurobi", "threads": 8, "log_to_console": "true"}
                )
    except Exception as e: 
        print(e)

    print('model created')
    klae_model.solve()
    end = time.time()
    solution = klae_model.get_solution()
    runtime = end - start
    paths = solution["paths"]
    weights = solution["weights"]

    new_graph = neGraph

    print("second model")

    try:
        new_graph = reduce_graph(neGraph, paths, weights)
    except Exception as e:
        print("Graph failed", e)

    try:
        klae_model2 = flowpaths.kLeastAbsErrors(
                new_graph,
                k=k - half_k,
                flow_attr="flow",
                solution_weights_superset=weights,
                subpath_constraints=neGraph.get_expanded_subpath_constraints(subpath_constraints_nodes),
                elements_to_ignore=neGraph.edges_to_ignore,
                subpath_constraints_coverage=0.4,
                solver_options={"external_solver": "gurobi", "threads": 8, "log_to_console": "true"}
                )
    except Exception as e: 
        print("Bad graph", e)

    print('model created')
    try:
        klae_model2.solve()
    except Exception as e:
        print(e)
    end = time.time()
    solution2 = klae_model2.get_solution()
    runtime = end - start
    paths = solution["paths"] + solution2["paths"]
    weights = solution["weights"] + solution2["weights"]

    return runtime, neGraph.number_of_nodes(), neGraph.number_of_edges(), paths, weights


if __name__ == "__main__":
    main()