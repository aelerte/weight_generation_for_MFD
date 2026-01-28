import json
import sys
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from matplotlib import pyplot as plt
import numpy as np

from path_accuracy import load_fasta_with_weight, load_fasta_with_weight_HIV

def main():
    time_compare()
    accuracy_compare()
    # analyse_weight_set_accuracy_perfect_graphs()

def time_compare():
    runtimes = [[],[],[],[]]
    methods = ["cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs", "mgs_agglomerative_clustering"]
    methods_readable = ["CWS", "CWSAC", "CWM", "CWMAC"]
    for i in range (2,10):
        for j in range(0, 10):
            try:
                for method_2 in methods:
                    # file = "results\gridsearch_haplotypes_perfect_graphs\\" + method_2 + "\solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                    # file = "results/HIV_8000_graphs/" + method_2  + "/" + str(i) + "-strain_seed_" + str((i-2)* 10 + j) + "_solution_64.json"
                    file = "results/HCV_graphs/" + method_2  + "/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
                    with open(file, "r") as f:
                        print(file)
            except Exception as e:
                print(e)
                continue
            for ind, method in enumerate(methods):
                file = "results/HCV_graphs/" + method  + "/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    runtimes[ind].append(data["time"])

    f, ax = plt.subplots(constrained_layout=True)
    ax.set_yscale("log")
    ax.boxplot(runtimes, labels=methods_readable)
    ax.grid(True, linestyle='--', alpha=0.6, axis="y")
    ax.legend()
    f.set_figheight(6)
    f.set_figwidth(3)
    plt.ylabel("Runtime (s)")
    plt.xlabel("Weight generation method")
    plt.ylim(0, 10**5)
    plt.yticks([10**-2, 10**-1, 10**0, 10**1, 10**2, 10**3, 10**4, 10**5])
    labels = [item.get_text() for item in ax.get_yticklabels()]
    labels[0] = ''   
    ax.set_yticklabels(labels)
    plt.tight_layout()
    plt.show()


def accuracy_compare():
    accuracies = [[],[],[],[]]
    methods = ["cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs", "mgs_agglomerative_clustering"]
    methods_readable = ["CWS", "CWSAC", "CWM", "CWMAC"]
    for i in range (2,10):
        for j in range(0, 10):
            try:
                for method_2 in methods:
                    # file = "results\gridsearch_haplotypes_perfect_graphs\\" + method_2 + "\solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                    # file = "results/HIV_8000_graphs/" + method_2  + "/" + str(i) + "-strain_seed_" + str((i-2)* 10 + j) + "_solution_64.json"
                    file = "results/HCV_graphs/" + method_2  + "/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
                    with open(file, "r") as f:
                        print()
            except Exception as e:
                continue
            for ind, method in enumerate(methods):
                # true_paths, true_weights = load_fasta_with_weight("data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
                true_paths, true_weights = load_fasta_with_weight_HIV("data/HCV_reads/" + str(i) + "-strain_seed_" + str(j)  + "/ground_truth_abundances.txt")
                #file = "results/gridsearch_haplotypes_perfect_graphs/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                # file = "results/HIV_8000_graphs/" + method  + "/" + str(i) + "-strain_seed_" + str((i-2)* 10 + j) + "_solution_64.json"
                file = "results/HCV_graphs/" + method  + "/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    all_weights = data["all_weights"]
                    acs = []
                    while(len(true_weights) > 0 and len(all_weights) > 0):
                        least_changes_ind = [0, 0]
                        score = abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]])
                        for ind_tw, true_weight in enumerate(true_weights):
                            for ind_w, weight in enumerate(all_weights):
                                if (abs(true_weights[ind_tw] - all_weights[ind_w]) < score):
                                    least_changes_ind = [ind_w, ind_tw]
                                    score = abs(true_weights[ind_tw] - all_weights[ind_w])
                        acs.append(abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]]) / true_weights[least_changes_ind[1]] if true_weights[least_changes_ind[1]] != 0 else all_weights[least_changes_ind[0]])
                        true_weights.remove(true_weights[least_changes_ind[1]])
                        all_weights.remove(all_weights[least_changes_ind[0]]) 
                    accuracies[ind].append(np.mean(acs))

    f, ax = plt.subplots(constrained_layout=True)
    # ax.set_yscale("log")
    ax.boxplot(accuracies, labels=methods_readable)
    ax.set_ylim(bottom=0)
    ax.grid(True, linestyle='--', alpha=0.6, axis="y")
    ax.legend()
    f.set_figheight(5)
    f.set_figwidth(3)
    plt.ylabel("Average weight error")
    plt.xlabel("Weight generation method")
    plt.ylim(0, 1.5)
    plt.tight_layout()
    plt.show()

def analyse_weight_set_accuracy_perfect_graphs():
    for i in range (2,10):
        powers_of_2_weight_assignments = []
        cluster_based_k_weight_assignments = []
        mgs_weight_assignments = []
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights = load_fasta_with_weight("data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
            file = "results/gridsearch_haplotypes_perfect_graphs/cluster_based_k_agglomerative_clustering/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    all_weights = data["all_weights"]
                    while(len(true_weights) > 0 and len(all_weights) > 0):
                        least_changes_ind = [0, 0]
                        score = abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]])
                        for ind_tw, true_weight in enumerate(true_weights):
                            for ind_w, weight in enumerate(all_weights):
                                if (abs(true_weights[ind_tw] - all_weights[ind_w]) < score):
                                    least_changes_ind = [ind_w, ind_tw]
                                    score = abs(true_weights[ind_tw] - all_weights[ind_w])
                        cluster_based_k_weight_assignments.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                        true_weights.remove(true_weights[least_changes_ind[1]])
                        all_weights.remove(all_weights[least_changes_ind[0]])  
            except Exception as e:
                print(e)
            true_paths, true_weights = load_fasta_with_weight("data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
            file = "results/gridsearch_haplotypes_perfect_graphs/mgs_agglomerative_clustering/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    all_weights = data["all_weights"]
                    while(len(true_weights) > 0 and len(all_weights) > 0):
                        least_changes_ind = [0, 0]
                        score = abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]])
                        for ind_tw, true_weight in enumerate(true_weights):
                            for ind_w, weight in enumerate(all_weights):
                                if (abs(true_weights[ind_tw] - all_weights[ind_w]) < score):
                                    least_changes_ind = [ind_w, ind_tw]
                                    score = abs(true_weights[ind_tw] - all_weights[ind_w])
                        mgs_weight_assignments.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                        true_weights.remove(true_weights[least_changes_ind[1]])
                        all_weights.remove(all_weights[least_changes_ind[0]])  
            except Exception as e:
                print(e)
        for ass in cluster_based_k_weight_assignments:
            print(ass[0], ass[1], (abs((ass[0] - ass[1]) / ass[0]) if ass[0] != 0 else ass[1]))
        print(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],powers_of_2_weight_assignments)))
        print(i, "powers_of_2", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],powers_of_2_weight_assignments))))
        print(i, "cluster_based_k", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],cluster_based_k_weight_assignments))))
        print(i, "mgs", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],mgs_weight_assignments))))
    return 

if __name__ == '__main__':
    sys.exit(main())