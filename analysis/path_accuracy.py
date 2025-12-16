import json
import sys

def main():
    analyse_mgs()

def analyse_powers_of_2():
    accuracy = [[],[],[],[],[]]
    for i in range (2,7):
        for j in range(0, 10):
            print("graph", i, j)
            file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            klea_paths = []
            klea_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    klea_paths = data["paths"]
                    klea_weights = data["weights"]
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\powers_of_2\solution_2000_" + str(i) + "_" + str(j) + ".json"
            powers_of_2_paths = []
            powers_of_2_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    powers_of_2_paths = data["paths"]
                    powers_of_2_weights = data["weights"]
            except Exception:
                print()
            klea_nodes = []
            powers_of_2_nodes = []
            for path in klea_paths:
                klea_nodes.append(list(set(map(lambda x: x.split('.')[0],path))))
            for ind_p, path in enumerate(powers_of_2_paths):
                acc, weight_goal, weight_exp = find_closest_overlap(list(set(map(lambda x: x.split('.')[0],path))), klea_nodes, powers_of_2_weights[ind_p], klea_weights)
                accuracy[i-2].append(acc)
                powers_of_2_nodes.append(list(set(map(lambda x: x.split('.')[0],path))))
            # print(klea_nodes)
            # print(powers_of_2_nodes)
    return accuracy

def analyse_cluster_based_k():
    for i in range (2,7):
        for j in range(0, 10):
            print("graph", i, j)
            file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            klea_paths = []
            klea_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    klea_paths = data["paths"]
                    klea_weights = data["weights"]
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\cluster_based_k\solution_2000_" + str(i) + "_" + str(j) + ".json"
            powers_of_2_paths = []
            powers_of_2_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    powers_of_2_paths = data["paths"]
                    powers_of_2_weights = data["weights"]
            except Exception:
                print()
            klea_nodes = []
            powers_of_2_nodes = []
            for path in klea_paths:
                klea_nodes.append(list(set(map(lambda x: x.split('.')[0],path))))
            for ind_p, path in enumerate(powers_of_2_paths):
                print(find_closest_overlap(list(set(map(lambda x: x.split('.')[0],path))), klea_nodes, powers_of_2_weights[ind_p], klea_weights))
                powers_of_2_nodes.append(list(set(map(lambda x: x.split('.')[0],path))))
            # print(klea_nodes)
            # print(powers_of_2_nodes)

def analyse_mgs():
    for i in range (2,7):
        for j in range(0, 10):
            print("graph", i, j)
            file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            klea_paths = []
            klea_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    klea_paths = data["paths"]
                    klea_weights = data["weights"]
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\mgs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            powers_of_2_paths = []
            powers_of_2_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    powers_of_2_paths = data["paths"]
                    powers_of_2_weights = data["weights"]
            except Exception:
                print()
            klea_nodes = []
            powers_of_2_nodes = []
            for path in klea_paths:
                klea_nodes.append(list(set(map(lambda x: x.split('.')[0],path))))
            for ind_p, path in enumerate(powers_of_2_paths):
                print(find_closest_overlap(list(set(map(lambda x: x.split('.')[0],path))), klea_nodes, powers_of_2_weights[ind_p], klea_weights))
                powers_of_2_nodes.append(list(set(map(lambda x: x.split('.')[0],path))))
            # print(klea_nodes)
            # print(powers_of_2_nodes)

def find_closest_overlap(goal, paths, goal_weight, weigths):
    closest_ratio = 0
    w_ind = -1
    for ind_p, path in enumerate(paths):
        contained_nodes = 0
        for node in goal:
            if node in path:
                contained_nodes = contained_nodes + 1
        if closest_ratio < contained_nodes / len(goal):
            closest_ratio = max(closest_ratio, contained_nodes / len(goal))
            w_ind = ind_p
    return closest_ratio, goal_weight, weigths[w_ind]

if __name__ == '__main__':
    sys.exit(main())