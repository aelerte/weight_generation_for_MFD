import math
import random
import networkx as nx
import numpy as np

def add_noise(graph):
    # noise added more to higher weight nodes
    new_graph = nx.DiGraph(graph, node_flow_attr="flow")
    nodes = list(map(lambda x: x.split(".")[0], filter(lambda x: x.split(".")[1] == '1', list(new_graph.nodes()))))
    selected_nodes = random.sample(nodes, round(len(nodes) * 0.5))
    print(selected_nodes)
    for node in selected_nodes:
        prev_weight = new_graph.get_edge_data(node + ".0", node + ".1")["flow"]
        new_graph.remove_edge(node + ".0", node + ".1")
        new_weight = round(prev_weight * (1 + random.random()))
        print(new_weight, prev_weight)
        new_graph.add_edge(node + ".0", node + ".1", flow=new_weight)
        print(new_graph.get_edge_data(node + ".0", node + ".1")["flow"])
    print(selected_nodes)
    return new_graph