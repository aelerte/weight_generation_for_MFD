import math

def powers_of_x(neGraph):
    all_weights = list(map(lambda x: neGraph.get_edge_data(x[0], x[1])['flow'] if len(neGraph.get_edge_data(x[0], x[1])) > 0 else 0, neGraph.edges))

    print(all_weights)
    max_weight = max(all_weights)

    weights=[]
    print(max_weight)
    print(math.log2(max_weight))

    print(math.ceil(math.log2(max_weight)))
    for i in (range(math.ceil(math.log2(max_weight)))):
        for j in (range(i)):
            weights.append(pow(2, i) + pow(2,j))
    return weights