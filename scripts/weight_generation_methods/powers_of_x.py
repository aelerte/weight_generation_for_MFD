import math

def powers_of_x(neGraph):
    """
    powers_of_x makes a set of 2^i+2^j weights for a graph

    :param graph: a NetworkX DAG
    :return: set of weights for MFD of the graphs
    """
    all_weights = list(map(lambda x: neGraph.get_edge_data(x[0], x[1])['flow'] if len(neGraph.get_edge_data(x[0], x[1])) > 0 else 0, neGraph.edges))
    max_weight = max(all_weights)

    weights=[]
    for i in (range(math.ceil(math.log2(max_weight)))):
        for j in (range(i)):
            weights.append(pow(2, i) + pow(2,j))
    return weights