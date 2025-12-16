import itertools
import numpy as np
from sklearn.cluster import KMeans # type: ignore
import flowpaths as fp # type: ignore
import math as math
from kneed import KneeLocator  # type: ignore

def mgs_with_clustering(graph):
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
    except Exception as e: 
        print(e)
    try:
        centers = cluster_centers(weights)
        weights = centers
    except Exception as e:
        print(e)
    try:
        weights = sorted(list(map(lambda x: math.ceil(x), weights)))
        weights = list(map(lambda x: 25 * round(x / 25), weights))
        max_weight = weights[len(weights) - 1]
        weights = weights[:(len(weights) - 1)]
        print(weights,max_weight)
        min_gen_set = fp.MinGenSet(numbers=weights, total=max_weight, weight_type=int, solver_options={"time_limit":50})
        solved = min_gen_set.solve()
        if (solved):
            weights = min_gen_set.get_solution()
        else: 
            weights = weights
    except Exception as e:
        print("MinGenSet", e)
    print(weights)
    return weights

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
        if ((sum(set) / goal < 1.01) and (sum(set) / goal > 0.99)):
            return True
    return False

def find_connected_edges(node, edges):
    try:
        connected_edges = list(filter(lambda x: x[0] == (str(node) + '.1'), edges))
    except Exception as e:
        print(e)
    return connected_edges

def cluster_centers(weights, max_k=50, min_k=4):
    weights = list(zip(weights, [0] * len(weights)))
    max_k = min(len(weights), max_k)
    distortions = []
    K_range = range(min_k, max_k + 1)
    
    for k in K_range:
        kmeans = KMeans(n_clusters=k, random_state=0).fit(weights)
        distortions.append(kmeans.inertia_)

    try:
        kneedle = KneeLocator(K_range, distortions, curve="convex", direction="decreasing")
        best_k = kneedle.elbow
        if best_k is None:
            raise ValueError("KneeLocator did not find a valid elbow.")
    except Exception as e:
        print(f"[Warning] Skipping clustering: {e}")
        # Use raw weights (rounded to int)
        raw_weights = np.unique(np.round(weights).astype(int)).tolist()
        print(f"Using all unique raw weights: {raw_weights}")
        return raw_weights

    print(f"Optimal number of clusters (k): {best_k}")
    kmeans = KMeans(n_clusters=best_k, random_state=0).fit(weights)
    centers = np.round(list(map(lambda x: x[0], kmeans.cluster_centers_))).astype(int)
    print(f"Cluster centers: {centers}")

    # # Remove the highest weight
    # centers = centers[centers != centers.max()]

    # Add a zero weights
    # centers = np.append(centers, 0.0)  
    
    return centers.tolist()