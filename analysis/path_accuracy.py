import difflib
import json
import math
import sys
import numpy as np
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import re

def main():
    # analyse_perfect_graphs()
    analyse_weight_set_accuracy_perfect_graphs()
    analyse_weight_set_accuracy_HIV_graphs()
    analyse_weight_set_accuracy_HCV_graphs()

def analyse_perfect_graphs():
    for i in range (2,10):
        all_accuracies_klea=[]
        all_accuracies_powers_of_2=[]
        all_accuracies_cluster_based_k=[]
        all_accuracies_mgs=[]
        all_weight_pairs_klea=[]
        all_weight_pairs_powers_of_2=[]
        all_weight_pairs_cluster_based_k=[]
        all_weight_pairs_mgs=[]
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights = load_fasta_with_weight("data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
            true_paths = list(map(lambda x: x.seq, true_paths))
            file = "results/gridsearch_haplotypes_perfect_graphs/no_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            klea_paths = []
            klea_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    klea_paths = data["paths"]
                    klea_weights = data["weights"]
                    klea_paths = list(map(lambda x: nodes_to_string(x, "data/gridsearch_haplotypes_perfect_graphs/graph_2000_" + str(i) + "_" + str(j) + ".gfa"), klea_paths))
            except Exception as e:
                print(e)
            file = "results/gridsearch_haplotypes_perfect_graphs/powers_of_2/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            powers_of_2_paths = []
            powers_of_2_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    powers_of_2_paths = data["paths"]
                    powers_of_2_weights = data["weights"]
                    powers_of_2_paths = list(map(lambda x: nodes_to_string(x, "data/gridsearch_haplotypes_perfect_graphs/graph_2000_" + str(i) + "_" + str(j) + ".gfa"), powers_of_2_paths))
            except Exception as e:
                print(e)
            file = "results/gridsearch_haplotypes_perfect_graphs/cluster_based_k/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            cluster_based_k_paths = []
            cluster_based_k_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    cluster_based_k_paths = data["paths"]
                    cluster_based_k_weights = data["weights"]
                    cluster_based_k_paths = list(map(lambda x: nodes_to_string(x, "data/gridsearch_haplotypes_perfect_graphs/graph_2000_" + str(i) + "_" + str(j) + ".gfa"), cluster_based_k_paths))
            except Exception as e:
                print(e)
            file = "results/gridsearch_haplotypes_perfect_graphs/mgs/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            mgs_paths = []
            mgs_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    mgs_paths = data["paths"]
                    mgs_weights = data["weights"]
                    mgs_paths = list(map(lambda x: nodes_to_string(x, "data/gridsearch_haplotypes_perfect_graphs/graph_2000_" + str(i) + "_" + str(j) + ".gfa"), mgs_paths))
            except Exception as e:
                print(e)
            if (len(klea_paths) > 0):
                klea_matching = match_paths(true_paths.copy(), klea_paths, true_weights.copy(), klea_weights)
            if (len(powers_of_2_paths) > 0):
                powers_of_2_matching = match_paths(true_paths.copy(), powers_of_2_paths, true_weights.copy(), powers_of_2_weights)
            if (len(cluster_based_k_paths) > 0):
                cluster_based_k_matching = match_paths(true_paths.copy(), cluster_based_k_paths, true_weights.copy(), cluster_based_k_weights)
            if (len(mgs_paths) > 0):
                mgs_matching = match_paths(true_paths.copy(), mgs_paths, true_weights.copy(), mgs_weights)
            # print("klea-mean-score", sum(list(map(lambda x: x[0], klea_matching))))
            # print("powers-of-2-mean-score", sum(list(map(lambda x: x[0], powers_of_2_matching))))
            # print("cluster-based-k-mean-score", sum(list(map(lambda x: x[0], cluster_based_k_matching))))
            # print("mgs-mean-score", sum(list(map(lambda x: x[0], mgs_matching))))
            all_accuracies_klea = all_accuracies_klea + (list(map(lambda x: x[0], klea_matching)))
            all_accuracies_powers_of_2 = all_accuracies_powers_of_2 + (list(map(lambda x: x[0], powers_of_2_matching)))
            all_accuracies_cluster_based_k = all_accuracies_cluster_based_k + (list(map(lambda x: x[0], cluster_based_k_matching)))
            all_accuracies_mgs = all_accuracies_mgs + (list(map(lambda x: x[0], mgs_matching)))
            all_weight_pairs_klea = all_weight_pairs_klea + (list(map(lambda x: (x[1], x[2]), klea_matching)))
            all_weight_pairs_powers_of_2 = all_weight_pairs_powers_of_2 + (list(map(lambda x: (x[1], x[2]), powers_of_2_matching)))
            all_weight_pairs_cluster_based_k = all_weight_pairs_cluster_based_k + (list(map(lambda x: (x[1], x[2]), cluster_based_k_matching)))
            all_weight_pairs_mgs = all_weight_pairs_mgs + (list(map(lambda x: (x[1], x[2]), mgs_matching)))
        print(all_accuracies_klea)
        print(i, "no_weights", np.mean(all_accuracies_klea) / 2000, np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 0, all_weight_pairs_klea))))
        print(i, "powers_of_2", np.mean(all_accuracies_powers_of_2) / 2000, np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 0, all_weight_pairs_powers_of_2))))
        print(i, "cluster_based_k", np.mean(all_accuracies_cluster_based_k) / 2000, np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 0, all_weight_pairs_cluster_based_k))))
        print(i, "mgs", np.mean(all_accuracies_mgs) / 2000, np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 0, all_weight_pairs_mgs))))
    return 

def analyse_HIV_graphs():
    table_print = ""
    for i in range (2,10):
        all_accuracies_klea=[]
        all_accuracies_powers_of_2=[]
        all_accuracies_cluster_based_k=[]
        all_accuracies_mgs=[]
        all_weight_pairs_klea=[]
        all_weight_pairs_powers_of_2=[]
        all_weight_pairs_cluster_based_k=[]
        all_weight_pairs_mgs=[]
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights = load_fasta_with_weight("data/HIV_8000_graphs/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) + "/ground_truth_abundances.txt")
            true_paths = list(map(lambda x: x, true_paths))
            file = "results/HIV_8000_graphs/no_weights/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) + "_solution.json"
            klea_paths = []
            klea_weights = []
            klea_paths_nodes = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    klea_paths = data["paths"]
                    klea_weights = data["weights"]
                    klea_paths_nodes = data["weights"]
                    klea_paths = list(map(lambda x: nodes_to_string(x, "data/HIV_8000_graphs/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) +  "/final_graph.gfa"), klea_paths))
            except Exception as e:
                print(e)
            file = "results/HIV_8000_graphs/powers_of_2/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) + "_solution.json"
            powers_of_2_paths = []
            powers_of_2_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    powers_of_2_paths = data["paths"]
                    powers_of_2_weights = data["weights"]
                    powers_of_2_paths = list(map(lambda x: nodes_to_string(x, "data/HIV_8000_graphs/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) +  "/final_graph.gfa"), powers_of_2_paths))
            except Exception as e:
                print(e)
            file = "results/HIV_8000_graphs/cluster_based_k/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) + "_solution.json"
            cluster_based_k_paths = []
            cluster_based_k_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    cluster_based_k_paths = data["paths"]
                    cluster_based_k_weights = data["weights"]
                    cluster_based_k_paths = list(map(lambda x: nodes_to_string(x, "data/HIV_8000_graphs/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) +  "/final_graph.gfa"), cluster_based_k_paths))
            except Exception as e:
                print(e)
            file = "results/HIV_8000_graphs/mgs/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) + "_solution.json"
            mgs_paths = []
            mgs_weights = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    mgs_paths = data["paths"]
                    mgs_weights = data["weights"]
                    mgs_paths = list(map(lambda x: nodes_to_string(x, "data/HIV_8000_graphs/" + str(i) + "-strain_seed_" + str(j + 10 * (i - 2)) +  "/final_graph.gfa"), mgs_paths))
            except Exception as e:
                print(e)
            if (len(klea_paths) > 0):
                klea_matching = match_paths(true_paths.copy(), klea_paths, true_weights.copy(), klea_weights, klea_paths_nodes)
            if (len(powers_of_2_paths) > 0):
                powers_of_2_matching = match_paths(true_paths.copy(), powers_of_2_paths, true_weights.copy(), powers_of_2_weights)
            if (len(cluster_based_k_paths) > 0):
                cluster_based_k_matching = match_paths(true_paths.copy(), cluster_based_k_paths, true_weights.copy(), cluster_based_k_weights)
            if (len(mgs_paths) > 0):
                mgs_matching = match_paths(true_paths.copy(), mgs_paths, true_weights.copy(), mgs_weights)
            print(true_weights)
            # print( max(list(map(lambda x: len(x), true_paths))),  max(list(map(lambda x: len(x), klea_paths))))
            all_accuracies_klea = all_accuracies_klea + (list(map(lambda x: x[0] / 8000, klea_matching)))
            all_accuracies_powers_of_2 = all_accuracies_powers_of_2 + (list(map(lambda x: x[0] / 8000, powers_of_2_matching)))
            all_accuracies_cluster_based_k = all_accuracies_cluster_based_k + (list(map(lambda x: x[0] / 8000, cluster_based_k_matching)))
            all_accuracies_mgs = all_accuracies_mgs + (list(map(lambda x: x[0] / 8000, mgs_matching)))
            all_weight_pairs_klea = all_weight_pairs_klea + (list(map(lambda x: (x[1], x[2]), klea_matching)))
            all_weight_pairs_powers_of_2 = all_weight_pairs_powers_of_2 + (list(map(lambda x: (x[1], x[2]), powers_of_2_matching)))
            all_weight_pairs_cluster_based_k = all_weight_pairs_cluster_based_k + (list(map(lambda x: (x[1], x[2]), cluster_based_k_matching)))
            all_weight_pairs_mgs = all_weight_pairs_mgs + (list(map(lambda x: (x[1], x[2]), mgs_matching)))
        print(all_accuracies_klea)
        print(i, "no_weights", np.mean(all_accuracies_klea), np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1, all_weight_pairs_klea))))
        print(i, "powers_of_2", np.mean(all_accuracies_powers_of_2), np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1, all_weight_pairs_powers_of_2))))
        print(i, "cluster_based_k", np.mean(all_accuracies_cluster_based_k), np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1, all_weight_pairs_cluster_based_k))))
        print(i, "mgs", np.mean(all_accuracies_mgs), np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1, all_weight_pairs_mgs))))
        table_print += np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1), all_weight_pairs_powers_of_2)) + " & "
        table_print += np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1), all_weight_pairs_cluster_based_k)) + " & "
        table_print += np.mean(list(map(lambda x: np.abs(x[0] - x[1]) / x[0] if (x[0] > 0) else 1), all_weight_pairs_mgs)) + " & "
    print(table_print)
    return 

def match_paths(true_paths: list, paths: list, true_weights: list, weights: list):
    assignments = []
    while (len(paths) > 0 and len(true_paths) > 0): 
        least_changes_ind = [0, 0]
        score = compare_strings(true_paths[0], paths[0])
        for ind_p, path in enumerate(paths):
            for ind_tp, true_path in enumerate(true_paths):
                if compare_strings(true_path, path) > compare_strings(true_paths[least_changes_ind[1]], paths[least_changes_ind[0]]):
                    least_changes_ind = [ind_p, ind_tp]
                    score = compare_strings(true_path, path)
        # assignments.append([true_paths[least_changes_ind[1]], paths[least_changes_ind[0]], true_weights[least_changes_ind[1]], weights[least_changes_ind[0]], score])

        assignments.append([score, true_weights[least_changes_ind[1]], weights[least_changes_ind[0]]])
        true_paths.remove(true_paths[least_changes_ind[1]])
        true_weights.remove(true_weights[least_changes_ind[1]])
        paths.remove(paths[least_changes_ind[0]])
        weights.remove(weights[least_changes_ind[0]])
    # print(assignments)
    return assignments


def analyse_weight_set_accuracy_perfect_graphs():
    table_print = ""
    for i in range (2,10):
        powers_of_2_weight_assignments = []
        cluster_based_k_weight_assignments = []
        mgs_weight_assignments = []
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights = load_fasta_with_weight("data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
            true_paths = list(map(lambda x: x, true_paths))
            file = "results/gridsearch_haplotypes_perfect_graphs/powers_of_2/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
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
                        powers_of_2_weight_assignments.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                        true_weights.remove(true_weights[least_changes_ind[1]])
                        all_weights.remove(all_weights[least_changes_ind[0]])  
            except Exception as e:
                print(e)
            true_paths, true_weights = load_fasta_with_weight("data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
            file = "results/gridsearch_haplotypes_perfect_graphs/cluster_based_k/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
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
            file = "results/gridsearch_haplotypes_perfect_graphs/mgs/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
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
        print(cluster_based_k_weight_assignments)
        for ass in cluster_based_k_weight_assignments:
            print(ass[0], ass[1], (abs((ass[0] - ass[1]) / ass[0]) if ass[0] != 0 else 0))
        table_print += str(i) + " & "
        if (len(powers_of_2_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],powers_of_2_weight_assignments))) / len(powers_of_2_weight_assignments), 2)) + " & "
        else:
            table_print += " - & "
        if(len(cluster_based_k_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],cluster_based_k_weight_assignments))) / len(cluster_based_k_weight_assignments), 2)) + " & "
        else:
            table_print  += " - & "
        if (len(mgs_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],mgs_weight_assignments))) / len(mgs_weight_assignments), 2)) + " \\\\ \n"
        else: 
            table_print += " - \\\\ \n"
    print(table_print)
    return 

def analyse_weight_set_accuracy_HIV_graphs():
    table_print = ""
    for i in range (2,6):
        powers_of_2_weight_assignments = []
        cluster_based_k_weight_assignments = []
        mgs_weight_assignments = []
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights =  load_fasta_with_weight_HIV("data/HIV_8000_reads/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "/ground_truth_abundances.txt")
            true_paths = list(map(lambda x: x, true_paths))
            file = "results/HIV_8000_graphs/powers_of_2/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "_solution_64.json"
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
                        powers_of_2_weight_assignments.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                        true_weights.remove(true_weights[least_changes_ind[1]])
                        all_weights.remove(all_weights[least_changes_ind[0]])  
            except Exception as e:
                print(e)
            true_paths, true_weights =  load_fasta_with_weight_HIV("data/HIV_8000_reads/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "/ground_truth_abundances.txt")
            file = "results/HIV_8000_graphs/cluster_based_k/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "_solution_64.json"  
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
            true_paths, true_weights =  load_fasta_with_weight_HIV("data/HIV_8000_reads/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "/ground_truth_abundances.txt")
            file = "results/HIV_8000_graphs/mgs/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "_solution_64.json"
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
        print(cluster_based_k_weight_assignments)
        for ass in cluster_based_k_weight_assignments:
            print(ass[0], ass[1], (abs((ass[0] - ass[1]) / ass[0]) if ass[0] != 0 else 0))
        table_print += str(i) + " & "
        if (len(powers_of_2_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],powers_of_2_weight_assignments))) / len(powers_of_2_weight_assignments), 2)) + " & "
        else:
            table_print += " - & "
        if(len(cluster_based_k_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],cluster_based_k_weight_assignments))) / len(cluster_based_k_weight_assignments), 2)) + " & "
        else:
            table_print  += " - & "
        if (len(mgs_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],mgs_weight_assignments))) / len(mgs_weight_assignments), 2)) + " \\\\ \n"
        else: 
            table_print += " - \\\\ \n"
    print(table_print)
    return 

def analyse_weight_set_accuracy_HCV_graphs():
    table_print = ""
    for i in range (3,9):
        powers_of_2_weight_assignments = []
        cluster_based_k_weight_assignments = []
        mgs_weight_assignments = []
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights =  load_fasta_with_weight_HIV("data/HCV_reads/" + str(i) + "-strain_seed_" + str(j) + "/ground_truth_abundances.txt")
            true_paths = list(map(lambda x: x, true_paths))
            file = "results/HCV_graphs/powers_of_2/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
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
                        powers_of_2_weight_assignments.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                        true_weights.remove(true_weights[least_changes_ind[1]])
                        all_weights.remove(all_weights[least_changes_ind[0]])  
            except Exception as e:
                print(e)
            true_paths, true_weights =  load_fasta_with_weight_HIV("data/HCV_reads/" + str(i) + "-strain_seed_" + str(j) + "/ground_truth_abundances.txt")
            file = "results/HCV_graphs/cluster_based_k/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"  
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
            true_paths, true_weights =  load_fasta_with_weight_HIV("data/HCV_reads/" + str(i) + "-strain_seed_" + str(j) + "/ground_truth_abundances.txt")
            file = "results/HCV_graphs/mgs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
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
        print(cluster_based_k_weight_assignments)
        for ass in cluster_based_k_weight_assignments:
            print(ass[0], ass[1], (abs((ass[0] - ass[1]) / ass[0]) if ass[0] != 0 else 0))
        table_print += str(i) + " & "
        if (len(powers_of_2_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],powers_of_2_weight_assignments))) / len(powers_of_2_weight_assignments), 2)) + " & "
        else:
            table_print += " - & "
        if(len(cluster_based_k_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],cluster_based_k_weight_assignments))) / len(cluster_based_k_weight_assignments), 2)) + " & "
        else:
            table_print  += " - & "
        if (len(mgs_weight_assignments) > 0):
            table_print += str(np.round(sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],mgs_weight_assignments))) / len(mgs_weight_assignments), 2)) + " \\\\ \n"
        else: 
            table_print += " - \\\\ \n"
    print(table_print)
    return 

def load_fasta_with_weight(path):
    records = []
    weights = []
    for record in SeqIO.parse(path, "fasta"):
        match = re.search(r"(\d+)x", record.description)
        if not match:
            raise ValueError(f"No weight in header: {record.description}")
        # print(record.description)
        # weights.append(float(record.description.split('weight: ')[1].split('x')[0]))
        weights.append(int(match.group(0).split('x')[0]))
        records.append(record.seq)
    return records, weights


def load_fasta_with_weight_HIV(path):
    records = []
    weights = []
    for record in SeqIO.parse(path, "fasta"):
        match = re.search(r"(\d+).(\d+)x", record.description)
        if not match:
            raise ValueError(f"No weight in header: {record.description}")
        # print(record.description)
        # weights.append(float(record.description.split('weight: ')[1].split('x')[0]))
        weights.append(float(match.group(0).split('x')[0]))
        records.append(record.seq)
    return records, weights

def compare_strings(s1, s2):   
    aligner = Align.PairwiseAligner()
    # print(score)
    alignments = aligner.align(s1, s2)
    alignment = alignments[0]
    print(alignment.aligned)
    return alignment.score

def nodes_to_string(nodes, graph_file):
    res = ""
    del nodes[::2]
    for node in nodes:
        with open(graph_file, 'r') as f:
            for line in f:
                line = line.rstrip('\n').split('\t')
                if line[0] == 'S' and line[1] == node.split(".")[0]:
                    res += line[2]
    return res

if __name__ == '__main__':
    sys.exit(main())