import math
import random
import sys
import networkx as nx
import numpy as np
import pandas as pd

def main():
    write_noise()

def write_noise():
    for i in range (2,10):
        for j in range(0, 10):
            abundance_file = "data/gridsearch_haplotypes_perfect_graphs/abundances_2000_" + str(i) + "_" + str(j) + ".txt"
            write_file = "data/noisy_graphs/abundances_2000_" + str(i) + "_" + str(j) + ".txt"
            nodes_abundances = ""
            with open(abundance_file,"r") as f:
                nodes_abundances = f.read()
            nodes_abundances = nodes_abundances.split("\n")
            nodes_abundances = list(map(lambda x: list(map(lambda y: int(y),x.split(':'))), nodes_abundances[:(len(nodes_abundances) - 1)]))
            # nodes_abundances = list(map(lambda x: list(map(lambda y: int(y),x.split(':'))), nodes_abundances))
            # print(nodes_abundances)
            half_len = round(len(nodes_abundances) / 2)
            poisson_distr = np.random.poisson(lam=1, size=half_len)
            poisson_distr = np.append(poisson_distr, -np.random.poisson(lam=1, size=(len(nodes_abundances) - half_len)))
            np.random.shuffle(poisson_distr)
            #001, 003
            print(poisson_distr)
            for ind_arr, arr in enumerate(nodes_abundances):
                bef = arr[1]
                arr[1] = round(arr[1] + poisson_distr[ind_arr] * 0.03 * arr[1])
                # print(bef, arr[1])
            new_abundances=''
            for arr in nodes_abundances:
                new_abundances += str(arr[0]) + ":" + str(arr[1]) + "\n"
            with open(write_file, "w") as f:
                f.write(new_abundances)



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

if __name__ == '__main__':
    sys.exit(main())