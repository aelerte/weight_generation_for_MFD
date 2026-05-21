import networkx as nx # type: ignore
from weight_generation_methods.cluster_based_k import find_connected_edges, cluster_centers

def partial_weights(graph):
    """
    partial weights returns a set of weights for the partial weights weight assignment

    :param graph: a NetworkX DAG
    :return: set of weights for MFD of the graphs
    """
    max_parallel = 1
    try:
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
        centers = cluster_centers(weights)
        weights = centers
    except Exception as e:
        print(e)
    
    return centers

def reduce_graph(graph, paths, weights):
    """
    reduce_graph removes a set of weighted paths from a graph

    :param graph: a NetworkX DAG
    :param paths: a set of paths to remove
    :param weights: a set of weights for the paths
    :return: a new graph without the paths
    """
    # create a copy of the graph
    try:
        new_graph = nx.DiGraph(graph, node_flow_attr="flow")
    except Exception as e:
        print("Failed graph copy", e)
    
    # remove paths by subracting path weights from abundances
    for ind, path in enumerate(paths):
        weight = weights[ind]
        prev_node = path[0]
        for node in path[1:]:
            if (node.split('.')[1] == "1"):
                prev_weight = new_graph.get_edge_data(prev_node, node)["flow"]
                new_graph.remove_edge(prev_node, node)
                new_weight = max(0, prev_weight - weight)
                new_graph.add_edge(prev_node, node, flow=new_weight)
            prev_node = node
    
    return new_graph
