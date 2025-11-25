import itertools
import numpy as np
from sklearn.cluster import AffinityPropagation
import math as math

def cluster_based_k(graph):
    print("making weights")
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
    except Exception as e: print(e)
    try:
        centers, half_centers = cluster_centers(weights)
        weights = centers
    except Exception as e:
        print(e)
    weights = remove_sums(weights)
    print(weights)
    return weights, half_centers

def find_connected_edges(node, edges):
    try:
        connected_edges = list(filter(lambda x: x[0] == (str(node) + '.1'), edges))
    except Exception as e:
        print(e)
    return connected_edges

def remove_sums(weights):
    try:
        expanded_weights = list(sorted(weights))
        to_remove = []
        for i in range(len(expanded_weights)):
            for n in range(i, len(expanded_weights)):
                if find_sum(expanded_weights[:i],expanded_weights[n]):
                    to_remove.append(n)
        to_remove = list(reversed(sorted(set(to_remove))))
        print(expanded_weights)
        print(to_remove)
        for removable in to_remove:
            expanded_weights.remove(expanded_weights[removable])
    except Exception as e:
        print(e)
    return expanded_weights

def find_sum(weights, goal):
    weights = list(filter(lambda x: x > 1, weights))
    superset = itertools.chain.from_iterable(itertools.combinations(weights, r) for r in range(len(weights)+1))
    for set in superset:
        if ((sum(set) / goal < 1.001) and (sum(set) / goal > 0.999)):
            return True
    return False

def cluster_centers(weights):
    clusters = [[weights[0]]]
    try:
        for weight in weights:
            appended = False
            for cluster in clusters:
                for ind, value in enumerate(cluster):
                    if (weight != 0 and not appended and (value / weight) < 1.05 and (value / weight) > 0.95):
                        cluster.append(weight)
                        appended = True
                    elif (weight == 0 and not appended and value < 0.01):
                        cluster.append(0)
                        appended = True
            if (not appended and ind == (len(cluster) - 1)):
                clusters.append([weight])
    except Exception as e:
        print(e)

        
    centers = []
    for cluster in clusters:
        centers.append(sum(cluster) / len(cluster))
    half_centers = []
    for cluster in clusters:
        half_centers.append(sum(cluster[:round((len(cluster))/2)]) / round((len(cluster))/2))
    return centers, half_centers