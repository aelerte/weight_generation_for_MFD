import csv
import re
import sys
import json
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from path_accuracy import load_fasta_with_weight

def main():
    # plot_runtimes()
    # plot_k()
    # plot_average_weight()
    # plot_all_weights()
    # analyse_weight_set_accuracy_perfect_graphs()
    process_fasta()


def plot_runtimes():
    methods = ["no_weights", "powers_of_2", "cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs" , "mgs_agglomerative_clustering"]
    runtimes_nw = [[[] for j in range(0)] for i in range(len(methods))]
    runtimes_001 = [[[] for j in range(0)] for i in range(len(methods))]
    runtimes_003 = [[[] for j in range(0)] for i in range(len(methods))]

    table = ""

    for i in range (2,10):
        for j in range(0, 10):
            try:
                for method_2 in methods:
                    file = "results\\noisy_graphs_003\\" + method_2 + "\solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                    with open(file, "r") as f:
                        print()
            except Exception as e:
                continue

            for ind, method in enumerate(methods):
                file = "results/noisy_graphs_003/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                try:
                    with open(file, "r") as f:
                        data = json.load(f)
                        runtimes_nw[ind].append(data["time"])
                except Exception:
                    print()
            for ind, method in enumerate(methods):
                file = "results/noisy_graphs_003/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                try:
                    with open(file, "r") as f:
                        data = json.load(f)
                        runtimes_001[ind].append(data["time"])
                except Exception:
                    print()
            for ind, method in enumerate(methods):
                file = "results/noisy_graphs_003_003/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                try:
                    with open(file, "r") as f:
                        data = json.load(f)
                        runtimes_003[ind].append(data["time"])
                except Exception:
                    print()
            # klea_runtimes[i-2].append(times[0])
            # powers_of_2_runtimes[i-2].append(times[1])
            # cluster_subs_runtimes[i-2].append(times[2])
            # mgs_runtimes[i-2].append(times[3])
            # partial_runtimes[i-2].append(times[4])
    avgs = list(map(lambda x: np.mean(x), runtimes_nw))
    table = "Noise level & t_{nw} & t_{pow2} & t_{CWS} & t_{CWSAC} & t_{CWM} & t_{CWMAC} \\\\ \n"
    table += "No noise & " + "{:.2f}".format(round(avgs[0], 2)) + " & " + "{:.2f}".format(round(avgs[1], 2)) + " & " + "{:.2f}".format(round(avgs[2], 2)) + " & " + "{:.2f}".format(round(avgs[3], 2)) + " & " + "{:.2f}".format(round(avgs[4], 2)) + " & " + "{:.2f}".format(round(avgs[5], 2)) + "\\\\ \n"
    avgs = list(map(lambda x: np.mean(x), runtimes_001))
    table += "3\% base noise & " + "{:.2f}".format(round(avgs[0], 2)) + " & " + "{:.2f}".format(round(avgs[1], 2)) + " & " + "{:.2f}".format(round(avgs[2], 2)) + " & " + "{:.2f}".format(round(avgs[3], 2)) + " & " + "{:.2f}".format(round(avgs[4], 2)) + " & " + "{:.2f}".format(round(avgs[5], 2)) + "\\\\ \n"
    avgs = list(map(lambda x: np.mean(x), runtimes_003))
    table += "3% of base noise & " + "{:.2f}".format(round(avgs[0], 2)) + " & " + "{:.2f}".format(round(avgs[1], 2)) + " & " + "{:.2f}".format(round(avgs[2], 2)) + " & " + "{:.2f}".format(round(avgs[3], 2)) + " & " + "{:.2f}".format(round(avgs[4], 2)) + " & " + "{:.2f}".format(round(avgs[5], 2)) + "\\\\ \n"
    
    print(table)
    # print(klea_runtimes)
    # data=klea_runtimes + powers_of_2_runtimes + cluster_subs_runtimes + mgs_runtimes
    # labels=["2","3","4","5","6","7","2","3","4","5","6","7","2","3","4","5","6","7","2","3","4","5","6","7",]
    # plt.title("        Unoptimized solver                   Powers of 2             Cluster with subtracting      Cluster with MinGenSet    ", loc='center')
    # plt.boxplot(data, labels=labels)

    # # plt.xticks(name_len, names)

    # plt.axvline(x=6.5)
    # plt.axvline(x=12.5)
    # plt.axvline(x=18.5)

    # plt.ylabel("Runtime (s)")
    # plt.xlabel("Number of expected haplotypes in graph")
    # plt.yscale("log")
    # plt.grid(True, linestyle='--', alpha=0.6, axis="y")
    # plt.legend()
    # plt.tight_layout()
    # plt.savefig("figures/runtime_perfect_graphs.png")
    # plt.show()

def analyse_weight_set_accuracy_perfect_graphs():
    methods = ["powers_of_2", "cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs" , "mgs_agglomerative_clustering"]
    accuracies_nw = [[[] for j in range(0)] for i in range(len(methods))]
    accuracies_001 = [[[] for j in range(0)] for i in range(len(methods))]
    accuracies_003 = [[[] for j in range(0)] for i in range(len(methods))]
    for i in range (2,10):
        for j in range(0, 10):
            print("graph", i, j)
            for ind, method in enumerate(methods): 
                true_paths, true_weights = load_fasta_with_weight("data/noisy_graphs_003/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
                # true_paths = list(map(lambda x: x.seq, true_paths))
                file = "results/noisy_graphs_003/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                try:
                    with open(file, "r") as f:
                        data = json.load(f)
                        all_weights = data["all_weights"]
                        while(len(true_weights) > 0 and len(all_weights) > 0):
                            least_changes_ind = [0, 0]
                            score = abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]]) / true_weights[least_changes_ind[1]]
                            for ind_tw, true_weight in enumerate(true_weights):
                                for ind_w, weight in enumerate(all_weights):
                                    if (abs(true_weights[ind_tw] - all_weights[ind_w]) < score):
                                        least_changes_ind = [ind_w, ind_tw]
                                        score = abs(true_weights[ind_tw] - all_weights[ind_w]) / true_weights[ind_tw]
                            accuracies_nw[ind].append(score)
                            true_weights.remove(true_weights[least_changes_ind[1]])
                            all_weights.remove(all_weights[least_changes_ind[0]])  
                except Exception as e:
                    print(e)
            for ind, method in enumerate(methods): 
                true_paths, true_weights = load_fasta_with_weight("data/noisy_graphs_003/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
                # true_paths = list(map(lambda x: x.seq, true_paths))
                file = "results/noisy_graphs_003/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                try:
                    with open(file, "r") as f:
                        data = json.load(f)
                        all_weights = data["all_weights"]
                        while(len(true_weights) > 0 and len(all_weights) > 0):
                            least_changes_ind = [0, 0]
                            score = abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]]) / true_weights[least_changes_ind[1]]
                            for ind_tw, true_weight in enumerate(true_weights):
                                for ind_w, weight in enumerate(all_weights):
                                    if (abs(true_weights[ind_tw] - all_weights[ind_w]) < score):
                                        least_changes_ind = [ind_w, ind_tw]
                                        score = abs(true_weights[ind_tw] - all_weights[ind_w]) / true_weights[ind_tw]
                            accuracies_001[ind].append(score)
                            true_weights.remove(true_weights[least_changes_ind[1]])
                            all_weights.remove(all_weights[least_changes_ind[0]])  
                except Exception as e:
                    print(e)

            for ind, method in enumerate(methods): 
                true_paths, true_weights = load_fasta_with_weight("data/noisy_graphs_003/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta")
                # true_paths = list(map(lambda x: x.seq, true_paths))
                file = "results/noisy_graphs_003_003/" + method + "/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                try:
                    with open(file, "r") as f:
                        data = json.load(f)
                        all_weights = data["all_weights"]
                        while(len(true_weights) > 0 and len(all_weights) > 0):
                            least_changes_ind = [0, 0]
                            score = abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]]) / true_weights[least_changes_ind[1]]
                            for ind_tw, true_weight in enumerate(true_weights):
                                for ind_w, weight in enumerate(all_weights):
                                    if (abs(true_weights[ind_tw] - all_weights[ind_w]) < score):
                                        least_changes_ind = [ind_w, ind_tw]
                                        score = abs(true_weights[ind_tw] - all_weights[ind_w]) / true_weights[ind_tw]
                            accuracies_003[ind].append(score)
                            true_weights.remove(true_weights[least_changes_ind[1]])
                            all_weights.remove(all_weights[least_changes_ind[0]])  
                except Exception as e:
                    print(e)
    # print(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1],powers_of_2_weight_assignments)))
    # print(i, "powers_of_2", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0])* 100 if x[0] != 0 else x[1],powers_of_2_weight_assignments))))
    # print(i, "cluster_based_k", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0])* 100 if x[0] != 0 else x[1],cluster_based_k_weight_assignments))))
    # print(i, "mgs", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0])* 100 if x[0] != 0 else x[1],mgs_weight_assignments)))) 

    avgs = list(map(lambda x: np.mean(x), accuracies_nw))
    table = "Noise level & t_{pow2} & t_{CWS} & t_{CWSAC} & t_{CWM} & t_{CWMAC} \\\\ \n"
    table += "No noise & " + "{:.2f}".format(round(avgs[0], 2)) + " & " + "{:.2f}".format(round(avgs[1], 2)) + " & " + "{:.2f}".format(round(avgs[2], 2)) + " & " + "{:.2f}".format(round(avgs[3], 2)) + " & " + "{:.2f}".format(round(avgs[4], 2)) + "\\\\ \n"
    avgs = list(map(lambda x: np.mean(x), accuracies_001))
    table += "1\% base noise & " + "{:.2f}".format(round(avgs[0], 2)) + " & " + "{:.2f}".format(round(avgs[1], 2)) + " & " + "{:.2f}".format(round(avgs[2], 2)) + " & " + "{:.2f}".format(round(avgs[3], 2)) + " & " + "{:.2f}".format(round(avgs[4], 2)) + "\\\\ \n"
    avgs = list(map(lambda x: np.mean(x), accuracies_003))
    table += "3\% of base noise & " + "{:.2f}".format(round(avgs[0], 2)) + " & " + "{:.2f}".format(round(avgs[1], 2)) + " & " + "{:.2f}".format(round(avgs[2], 2)) + " & " + "{:.2f}".format(round(avgs[3], 2)) + " & " + "{:.2f}".format(round(avgs[4], 2)) + "\\\\ \n"
    
    print(table)

    return 


def plot_k():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,9):
        for j in range(0, 10):
            file = "results/noisy_graphs_003/no_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            try:
                times = []
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results/noisy_graphs_003/powers_of_2/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results/noisy_graphs_003/cluster_based_k/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results/noisy_graphs_003/mgs/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results/noisy_graphs_003/partial_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    partial_runtimes.append(len(data["paths"]))
                klea_runtimes.append(times[0])
                powers_of_2_runtimes.append(times[1])
                cluster_subs_runtimes.append(times[2])
                mgs_runtimes.append(times[3])
                partial_runtimes.append(times[4])
            except Exception:
                print("Failed for ", i, j)

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    plt.plot(klea_runtimes, color='black', label="Unoptimized solver")
    plt.plot(powers_of_2_runtimes, color='red', label="Powers of 2")
    plt.plot(cluster_subs_runtimes, color='blue', label="Cluster with subtracting")
    plt.plot(mgs_runtimes, color='green', label="Cluster with MinGenSet")
    # plt.plot(partial_runtimes, color='purple', label="Partially generated weights")

    plt.ylabel("Number of haplotypes")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/haplotype_count_perfect_graphs.png")
    plt.show()

def plot_average_weight():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,9):
        for j in range(0, 10):
            file = "results/noisy_graphs_003/no_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            try:
                times = []
                with open(file, "r") as f:
                    data = json.load(f)
                    if (len(data["weights"]) > 0):
                        times.append(sum(data["weights"]) / len(data["weights"]))
                    else: 
                        times.append(0)
                file = "results/noisy_graphs_003/powers_of_2/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    if (len(data["weights"]) > 0):
                        times.append(sum(data["weights"]) / len(data["weights"]))
                    else:
                        times.append(0)
                file = "results/noisy_graphs_003/cluster_based_k/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(sum(data["weights"]) / len(data["weights"]))
                file = "results/noisy_graphs_003/mgs/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(sum(data["weights"]) / len(data["weights"]))
                file = "results/noisy_graphs_003/partial_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(sum(data["weights"]) / len(data["weights"]))
                klea_runtimes.append(times[0])
                powers_of_2_runtimes.append(times[1])
                cluster_subs_runtimes.append(times[2])
                mgs_runtimes.append(times[3])
                partial_runtimes.append(times[4])
            except Exception:
                print("Failed for ", i, j)

    plt.figure(figsize=(8, 5)) 


    print(cluster_subs_runtimes)
    print(mgs_runtimes)
    # Fit a linear line: y = m*x + b
    plt.plot(klea_runtimes, color='black', label="Unoptimized solver")
    plt.plot(powers_of_2_runtimes, color='red', label="Powers of 2")
    plt.plot(cluster_subs_runtimes, color='blue', label="Cluster with subtracting")
    plt.plot(mgs_runtimes, color='green', label="Cluster with MinGenSet")
    # plt.plot(partial_runtimes, color='purple', label="Partially generated weights")

    plt.ylabel("Average path weight")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/average_weight_perfect_graphs.png")
    plt.show()

def plot_all_weights():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,9):
        for j in range(0, 10):
            try:
                times = []
                file = "results/noisy_graphs_003/no_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results/noisy_graphs_003/powers_of_2/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results/noisy_graphs_003/cluster_based_k/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results/noisy_graphs_003/mgs/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results/noisy_graphs_003/partial_weights/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                klea_runtimes.append(times[0])
                powers_of_2_runtimes.append(times[1])
                cluster_subs_runtimes.append(times[2])
                mgs_runtimes.append(times[3])
                partial_runtimes.append(times[4])
            except Exception:
                print("Failed for ", i, j)
    plt.figure(figsize=(8, 5)) 

    # Fit a linear line: y = m*x + b
    fig, ax = plt.subplots(figsize=(10, 6))

    for idx, x in enumerate(klea_runtimes):
        if (idx == 0):
            ax.plot([idx] * len(x),x, '+', markersize=8, alpha=0.6, color='black', label="Unoptimized solver")
        else:
            ax.plot([idx] * len(x),x, '+', markersize=8, alpha=0.6, color='black')

    # for idx, x in enumerate(powers_of_2_runtimes):
    #     if (idx == 0):
    #         ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='red', label="Powers of 2")
    #     else:
    #         ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='red')
    
    for idx, x in enumerate(cluster_subs_runtimes):
        if (idx == 0):
            ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='blue', label="Cluster with subtracting")
        else:
            ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='blue')

    for idx, x in enumerate(mgs_runtimes):
        if (idx == 0):
            ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='red', label="Cluster with MinGenSet")
        else:
            ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='red')

    # for idx, x in enumerate(partial_runtimes):
    #     ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='purple', label="Partially generated weights")

    plt.ylabel("Path weight")
    plt.xlabel("Graph n (n)")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/weights_perfect_graphs.png")
    plt.tight_layout()
    plt.show()

def process_fasta():
    table = ""
    for i in range (2,10):
        methods = ["powers_of_2", "cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs" , "mgs_agglomerative_clustering"]
        for method in methods:
            mismatches = []
            misassemblies = []
            assigned_paths = []
            unique_assigned_paths = []
            weight_assignments_k = []
            for j in range(0, 10):
                try:
                    for method_2 in methods:
                        file = "results\\noisy_graphs_003\\" + method_2 + "\solution_2000_" + str(i) + "_" + str(j) + "_64.json"
                        with open(file, "r") as f:
                            print()
                except Exception as e:
                    continue
                try:
                    file = "analysis/quast/noisy_graphs_003/" + method + "/strain_"+  str(i) + "_seed_" + str(j) + "/report.txt"
                    with open(file, "r") as f:
                        rd = csv.reader(f, delimiter="\t", quotechar='"')
                        for read in rd:
                            if read != []:
                                split_read = (" ".join(read[0].split()).split(" "))
                                if (split_read[1] == "mismatches"):
                                    mismatches.append(float(split_read[5]))
                                if (split_read[1] == "misassemblies"):
                                    misassemblies.append(float(split_read[2]))
                except Exception as e:
                    print(e)
                    continue

                path_weights_ref = []
                path_weights = []
                try:
                    file = "analysis/quast/fasta_solutions/noisy_graphs_003/" + method + "/solution_2000_"+  str(i) + "_" + str(j) + ".fasta"
                    with open(file, "r") as f:
                        for record in SeqIO.parse(file, "fasta"):
                            match = re.search(r"(\d+).(\d+)x", record.description)
                            path_weights.append([record.name, float(match.group(0).split('x')[0])])
                except Exception as e:
                    print(e)
                try:
                    file = "data/gridsearch_haplotypes_perfect_graphs/true_haps_2000_" + str(i) + "_" + str(j) + ".fasta"
                    with open(file, "r") as f:
                        for record in SeqIO.parse(file, "fasta"):
                            match = re.search(r"(\d+)x", record.description)
                            path_weights_ref.append([record.name, float(match.group(0).split('x')[0])])
                except Exception as e:
                    print(e)
                try:
                    file = "analysis/quast/noisy_graphs_003/" + method + "/strain_"+  str(i) + "_seed_" + str(j) + "/contigs_reports/all_alignments_solution_2000_" + str(i) + "_" + str(j) + ".tsv"
                    with open(file, "r") as f:
                        rd = csv.reader(f, delimiter="\t", quotechar='"')
                        for ind, read in enumerate(rd):
                            if (ind % 2 == 1):
                                path_ref = read[4]
                                path = read[5]
                                print(path_weights_ref)
                                print(path)
                                weight_ref = list(filter(lambda x: x[0] == path_ref, path_weights_ref))[0][1]
                                weight = list(filter(lambda x: x[0] == path, path_weights))[0][1]
                                weight_assignments_k.append([weight_ref, weight])
                except Exception as e:
                    print(e)

                try:
                    file = "analysis/quast/noisy_graphs_003/" + method + "/strain_"+  str(i) + "_seed_" + str(j) + "/contigs_reports/all_alignments_solution_2000_" + str(i) + "_" + str(j) + ".tsv"
                    with open(file, "r") as f:
                        rd = csv.reader(f, delimiter="\t", quotechar='"')
                        ref_paths = []
                        for ind, read in enumerate(rd):
                            if (ind % 2 == 1):
                                ref_paths.append(read[4])
                        unique_assigned_paths.append(len(list(set(ref_paths))))
                        assigned_paths.append(len(ref_paths))
                except Exception as e:
                    print(e)
            print(method)
            print(weight_assignments_k)
            print(i, "weight assignments", np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 0, weight_assignments_k))))

            print(i, "unique paths", unique_assigned_paths)
            print(i, "mismatches", np.mean(mismatches))
            print(i, "misassemblies", np.mean(misassemblies))
            if method == methods[0]:
                table += "\multicolumn{6}{l}{\\begin{tabular}[c]{@{}c@{}}" + str(i) + "-strain noisy graphs (3\%)\\\\ (" + str(len(unique_assigned_paths)) + " samples)\end{tabular}} \\\\ \n\hline \n"
                table += method + " & \multirow{" + str(len(methods)) + "}{*}{" + "{:.2f}".format(round(np.mean(assigned_paths), 2)) + "} & " + "{:.2f}".format(round(np.mean(unique_assigned_paths), 2)) + " & " + "{:.2f}".format(round(np.mean(misassemblies), 2)) +  " & " + "{:.2f}".format(round(np.mean(mismatches), 2)) + " & " + "{:.2f}".format(round(np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 0, weight_assignments_k))), 2)) + " \\\\ \n"
            else:
                table += method + " &  & " + "{:.2f}".format(round(np.mean(unique_assigned_paths), 2)) + " & " + "{:.2f}".format(round(np.mean(misassemblies), 2)) + " & " + "{:.2f}".format(round(np.mean(mismatches), 2)) + " & " + "{:.2f}".format(round(np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 1, weight_assignments_k))), 2)) + " \\\\ \n"
        table += "\hline \n\hline \n"
    table = table.replace(" nan ", " - ")
    table = table.replace("{nan}", "{-}")
    table = table.replace("no_weights", "No weights")
    table = table.replace("powers_of_2", "Powers of 2")
    table = table.replace("cluster_based_k_agglomerative_clustering", "CWS (AC)")
    table = table.replace("cluster_based_k", "CWS (KMeans)")
    table = table.replace("mgs_agglomerative_clustering", "CWMGS (AC)")
    table = table.replace("mgs", "CWMGS (KMeans)")
    print(table)    

if __name__ == '__main__':
    sys.exit(main())