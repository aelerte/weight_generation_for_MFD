import numpy as np
from sklearn.cluster import KMeans
import math as math

def add_every_split(graph, k):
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
            if (len(connected_edges) < 2):
                weights.append(node_weight)
            parsed.append(node)
    except Exception as e: print(e)
    try:
        k_means = KMeans(n_clusters=k+1,random_state=0).fit(list(map(lambda x: [0, x], weights)))
        centers = k_means.cluster_centers_
        weights = centers
    except Exception as e:
        print(e)
    weights = (list(map(lambda x: x[1], weights)))
    weights = subtract_lesser(weights)
    return weights
        

def find_connected_edges(node, edges):
    try:
        connected_edges = list(filter(lambda x: x[0] == (str(node) + '.1'), edges))
    except Exception as e:
        print(e)
    return connected_edges

def subtract_lesser(weights):
    expanded_weights = weights
    expanded_weights = sorted(expanded_weights)
    for i in range(len(expanded_weights)):
        for j in range(i):
            expanded_weights.append(expanded_weights[i] - expanded_weights[j])
    return expanded_weights