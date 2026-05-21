import flowpaths
import math as math
from weight_generation_methods.cluster_based_k import cluster_centers, find_connected_edges

def mgs_with_clustering(graph):
    """
    mgs_with_clustering makes a set of weights for MFD that are based on clustering and MinGenSet

    :param graph: a NetworkX DAG
    :return: set of weights for MFD of the graphs
    """
    max_parallel = 1
    try:
        # code for parsing through all the nodes of the graph and adding their weights to a list
        weights = []
        parsed = []
        edges = graph.edges
        to_parse = []
        to_parse.append(list(graph.nodes())[0].split('.')[0])

        while (len(to_parse) > 0):
            if (len(to_parse) > 1):
                max_parallel = max_parallel + 1 
            node = to_parse[0]
            to_parse = to_parse[1:]
            node_weight = graph.get_edge_data(str(node) + '.0',str(node) + '.1')['flow']
            weights.append(node_weight)
            connected_edges = find_connected_edges(node, edges)
            for edge in connected_edges:
                if (edge[1].split('.')[0] not in parsed) & (edge[1].split('.')[0] not in to_parse):
                    to_parse.append(edge[1].split('.')[0])
            weights.append(node_weight)
            parsed.append(node)
    except Exception as e: 
        print(e)
    
    try:
        # clustering weights
        centers = cluster_centers(weights)
        weights = centers
    except Exception as e:
        print(e)
    
    try:
        # process weights for MinGenSet
        weights = sorted(list(map(lambda x: math.ceil(x), weights)))
        mean = round(sum(weights) / len(weights) * 0.01)
        print(mean)
        weights = list(map(lambda x: mean * round(x / mean), weights))
        print(weights)
        max_weight = weights[len(weights) - 1]
        weights = weights[:(len(weights) - 1)]
        
        # solve MinGenSet
        min_gen_set = flowpaths.MinGenSet(numbers=weights, total=max_weight, weight_type=int, solver_options={"time_limit":50})
        solved = min_gen_set.solve()
        if (solved):
            weights = min_gen_set.get_solution()
        else: 
            weights = weights
        weights = weights + weights
    except Exception as e:
        print("MinGenSet error", e)
    
    return weights