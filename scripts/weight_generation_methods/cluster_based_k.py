import itertools
import numpy
import math as math
from sklearn.cluster import KMeans # type: ignore
from kneed import KneeLocator   # type: ignore
from sklearn.cluster import AgglomerativeClustering # type: ignore

def cluster_based_k(graph):
    """
    cluster_based_k makes a set of weights for MFD that are based on clustering

    :param graph: a NetworkX DAG
    :return: set of weights for MFD of the graphs
    """
    try:
        # code for parsing through all the nodes of the graph and adding their weights to a list
        weights = []
        parsed = []
        edges = graph.edges
        to_parse = []
        to_parse.append(list(graph.nodes())[0].split('.')[0])

        while (len(to_parse) > 0):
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
    
    # removing weights that can be expressed as a sum of n other weights
    weights = remove_sums(weights)
    # add clustered absolute differences between the weights to the set
    weights = weights + weights + find_subs(weights)

    return weights

def find_connected_edges(node, edges):
    """
    find_connected_edges finds all outgoing edges of a node, based on the node.0 and node.1 system

    :param node: the id of a node
    :param edges: all the edges of the graph
    :return: set of edges outgoing from the node
    """
    try:
        connected_edges = list(filter(lambda x: x[0] == (str(node) + '.1'), edges))
    except Exception as e:
        print(e)
    return connected_edges

def remove_sums(weights):
    """
    remove_sums removes weights from the set if they can be expressed as the sum of a set of other weights 

    :param weights: a set of weights 
    :return: a set of weights without the redundant weights
    """
    try:
        expanded_weights = list(sorted(weights))
        to_remove = []

        for i in range(len(expanded_weights)):
            for n in range(i, len(expanded_weights)):
                if find_sum(expanded_weights[:i],expanded_weights[n]):
                    to_remove.append(n)
        
        to_remove = list(reversed(sorted(set(to_remove))))
        for removable in to_remove:
            expanded_weights.remove(expanded_weights[removable])
    except Exception as e:
        print(e)
    
    return expanded_weights

def find_sum(weights, goal):
    """
    find_sum finds if a weight can be expressed as a sum of other weights in a set

    :param weights: a set of weights
    :param goal: the weight that needs to be expressed as the sum
    :return: True if can be expressed as a sum, False if cannot
    """
    weights = list(filter(lambda x: x > 1, weights))
    superset = itertools.chain.from_iterable(itertools.combinations(weights, r) for r in range(len(weights)+1))
    for set in superset:
        if ((sum(set) / goal < 1.01) and (sum(set) / goal > 0.99)):
            return True
    return False

def find_subs(weights):
    """
    find_subs finds absolute differences between all weights and clusters them

    :param weights: a set of weights
    :return: clustered absolute differences
    """
    try:
        subs = []
        for i in range(len(weights)):
            for j in range(i, len(weights)):
                subs.append(abs(weights[i] - weights[j]))
        
        centers = cluster_centers(subs)
    except Exception as e:
        print(e)
    return centers

def cluster_centers(weights, min_k: int = 4, max_k: int = 50):
    """
    cluster_centers finds cluster centers for a set of weights

    :param weights: a set of weights
    :param min_k: minimum amount of clusters
    :param max_k: maximum amount of clusters
    :return: cluster centers for the weights
    """
    weights = list(zip(weights, [0] * len(weights)))
    max_k = min(len(weights), max_k)
    
    print(0.01 * max(weights)[0])
    kmeans = AgglomerativeClustering(n_clusters=None, distance_threshold=(numpy.ceil(0.01 * max(weights)[0]))).fit(weights)
    clusters = [[]*kmeans.n_clusters_ for _ in range(kmeans.n_clusters_)]
    for ind, item in enumerate(kmeans.labels_):
        clusters[item] += [(weights[ind][0])]
    # centers = numpy.round(list(map(lambda x: x[0], kmeans.cluster_centers_))).astype(int)
    centers = list(map(lambda x: sum(x) / len(x) if len(x) > 0 else 0, clusters))
    print(f"Cluster centers: {centers}")
    return centers

# def cluster_centers(weights, min_k: int = 4, max_k: int = 50):
#     """
#     cluster_centers finds cluster centers for a set of weights

#     :param weights: a set of weights
#     :param min_k: minimum amount of clusters
#     :param max_k: maximum amount of clusters
#     :return: cluster centers for the weights
#     """
#     weights = list(zip(weights, [0] * len(weights)))
#     max_k = min(len(weights), max_k)
#     distortions = []
#     K_range = range(min_k, max_k + 1)
    
#     for k in K_range:
#         kmeans = KMeans(n_clusters=k, random_state=0).fit(weights)
#         distortions.append(kmeans.inertia_)

#     try:
#         kneedle = KneeLocator(K_range, distortions, curve="convex", direction="decreasing")
#         best_k = kneedle.elbow
#         if best_k is None:
#             raise ValueError("KneeLocator did not find a valid elbow.")
#     except Exception as e:
#         print(f"[Warning] Skipping clustering: {e}")
#         # Use raw weights (rounded to int)
#         raw_weights = numpy.unique(numpy.round(weights).astype(int)).tolist()
#         print(f"Using all unique raw weights: {raw_weights}")
#         return raw_weights

#     print(f"Optimal number of clusters (k): {best_k}")
#     kmeans = KMeans(n_clusters=best_k, random_state=0).fit(weights)
#     centers = numpy.round(list(map(lambda x: x[0], kmeans.cluster_centers_))).astype(int)
#     print(f"Cluster centers: {centers}")

#     return centers.tolist()