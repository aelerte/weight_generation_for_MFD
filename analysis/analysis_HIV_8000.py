import csv
import os
import re
import sys
import json
import matplotlib.pyplot as plt
import numpy as np
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy.stats import pearsonr

from path_accuracy import load_fasta_with_weight, load_fasta_with_weight_HIV

def main():
    # plot_runtimes()
    # plot_k()
    # plot_average_weight()
    # plot_all_weights()
    # plot_completed_samples()
    # process_fasta()
    plot_weight_acc_runtime()


def plot_runtimes():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,3):
        for j in range(0, 6):
            file = "results/HIV_klea/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(data["time"])
            file = "results/HIV_powers_of_2/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                powers_of_2_runtimes.append(data["time"])
            file = "results/HIV_cluster_subs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(data["time"])
            # file = "results/HIV_mgs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(data["time"])
            # file = "results/HIV_partial/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     partial_runtimes.append(data["time"])

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    plt.plot(klea_runtimes, color='black', label="Unoptimized solver")
    plt.plot(powers_of_2_runtimes, color='red', label="Powers of 2")
    plt.plot(cluster_subs_runtimes, color='blue', label="Cluster with subtracting")
    plt.plot(mgs_runtimes, color='green', label="Cluster with MinGenSet")
    plt.plot(partial_runtimes, color='purple', label="Partially generated weights")

    plt.ylabel("Runtime (s)")
    plt.xlabel("Graph n (n)")
    plt.yscale("log")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/runtime_HIV_graphs.png")
    plt.show()

def plot_k():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (3,4):
        for j in [10, 13, 15, 16, 18, 19]:
            file = "results/HIV_8000_graphs/no_weights/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(len(data["paths"]))
            file = "results/HIV_8000_graphs/powers_of_2/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                powers_of_2_runtimes.append(len(data["paths"]))
            file = "results/HIV_8000_graphs/cluster_based_k/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(len(data["paths"]))
            file = "results/HIV_8000_graphs/mgs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                mgs_runtimes.append(len(data["paths"]))
            # file = "results/HIV_partial/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     partial_runtimes.append(len(data["paths"]))

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    plt.plot(klea_runtimes, color='black', label="Unoptimized solver")
    plt.plot(powers_of_2_runtimes, color='red', label="Powers of 2")
    plt.plot(cluster_subs_runtimes, color='blue', label="Cluster with subtracting")
    plt.plot(mgs_runtimes, color='green', label="Cluster with MinGenSet")
    plt.plot(partial_runtimes, color='purple', label="Partially generated weights")

    plt.ylabel("Number of haplotypes")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/haplotype_count_HIV_graphs.png")
    plt.show()

def plot_average_weight():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,3):
        for j in range(0, 6):
            file = "results/HIV_klea/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                if (len(data["weights"]) > 0):
                    klea_runtimes.append(sum(data["weights"]) / len(data["weights"]))
                else: 
                    klea_runtimes.append(0)
            file = "results/HIV_powers_of_2/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                if (len(data["weights"]) > 0):
                    powers_of_2_runtimes.append(sum(data["weights"]) / len(data["weights"]))
                else:
                    powers_of_2_runtimes.append(0)
            file = "results/HIV_cluster_subs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(sum(data["weights"]) / len(data["weights"]))
            # file = "results/HIV_mgs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(sum(data["weights"]) / len(data["weights"]))
            # file = "results/HIV_partial/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     partial_runtimes.append(sum(data["weights"]) / len(data["weights"]))

    plt.figure(figsize=(8, 5)) 


    print(cluster_subs_runtimes)
    print(mgs_runtimes)
    # Fit a linear line: y = m*x + b
    plt.plot(klea_runtimes, color='black', label="Unoptimized solver")
    plt.plot(powers_of_2_runtimes, color='red', label="Powers of 2")
    plt.plot(cluster_subs_runtimes, color='blue', label="Cluster with subtracting")
    plt.plot(mgs_runtimes, color='green', label="Cluster with MinGenSet")
    plt.plot(partial_runtimes, color='purple', label="Partially generated weights")

    plt.ylabel("Average path weight")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/average_weight_HIV_graphs.png")
    plt.show()

def plot_all_weights():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,3):
        for j in range(0, 6):
            file = "results/HIV_klea/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(data["weights"])
            file = "results/HIV_powers_of_2/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                powers_of_2_runtimes.append(data["weights"])
            file = "results/HIV_cluster_subs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(data["weights"])
            # file = "results/HIV_mgs/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(data["weights"])
            # file = "results/HIV_partial/" + str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
                partial_runtimes.append(data["weights"])
    plt.figure(figsize=(8, 5)) 

    # Fit a linear line: y = m*x + b
    fig, ax = plt.subplots(figsize=(10, 6))

    for idx, x in enumerate(klea_runtimes):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='black')

    for idx, x in enumerate(powers_of_2_runtimes):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='red', label="Powers of 2")
    
    for idx, x in enumerate(cluster_subs_runtimes):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='blue', label="Cluster with subtracting")

    for idx, x in enumerate(mgs_runtimes):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='green', label="Cluster with MinGenSet")

    for idx, x in enumerate(partial_runtimes):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='purple', label="Partially generated weights")

    plt.ylabel("Path weight")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/weights_HIV_graphs.png")
    plt.tight_layout()
    plt.show()

def plot_completed_samples():
    DIR = "results/HIV_8000_graphs/no_weights"
    klea = len([name for name in os.listdir(DIR) if os.path.isfile(os.path.join(DIR, name))])
    DIR = "results/HIV_8000_graphs/powers_of_2"
    powers_of_2 = len([name for name in os.listdir(DIR) if os.path.isfile(os.path.join(DIR, name))])
    DIR = "results/HIV_8000_graphs/cluster_based_k"
    cluster_based_k = len([name for name in os.listdir(DIR) if os.path.isfile(os.path.join(DIR, name))])
    DIR = "results/HIV_8000_graphs/mgs"
    mgs = len([name for name in os.listdir(DIR) if os.path.isfile(os.path.join(DIR, name))])

    plt.bar(["No weights", "Powers of 2", "Cluster with/n subtracting", "Cluster with/n MinGenSet"], [klea, powers_of_2, cluster_based_k, mgs])
    plt.xlabel('Weight selection method')
    plt.ylabel('HIV Samples completed')
    plt.show()
    return

def process_fasta():
    table = ""
    for i in range (2,10):
        methods = ["cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs" , "mgs_agglomerative_clustering"]
        for method in methods:
            mismatches = []
            misassemblies = []
            assigned_paths = []
            unique_assigned_paths = []
            weight_assignments_k = []
            for j in range(0, 10):
                try:
                    for method_2 in methods:
                        file = "results/HIV_8000_graphs/" + method_2  + "/" + str(i) + "-strain_seed_" + str((i-2)* 10 + j) + "_solution_64.json"
                        with open(file, "r") as f:
                            print(method_2, i, j)
                except Exception as e:
                    continue
                try:
                    file = "analysis/quast/HIV/" + method + "/strain_"+  str(i) + "_seed_" + str((i-2)* 10 + j) + "/report.txt"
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
                    file = "analysis/quast/fasta_solutions/HIV/" + method + "/solution_2000_"+  str(i) + "_" + str((i-2)* 10 + j) + ".fasta"
                    with open(file, "r") as f:
                        for record in SeqIO.parse(file, "fasta"):
                            match = re.search(r"(\d+).(\d+)x", record.description)
                            path_weights.append([record.name, float(match.group(0).split('x')[0])])
                except Exception as e:
                    print(e)
                try:
                    file = "data/HIV_8000_reads/" + str(i) + "-strain_seed_" + str((i-2)* 10 + j) + "/ground_truth_abundances.txt"
                    with open(file, "r") as f:
                        for record in SeqIO.parse(file, "fasta"):
                            match = re.search(r"(\d+).(\d+)x", record.description)
                            path_weights_ref.append([record.name, float(match.group(0).split('x')[0])])
                except Exception as e:
                    print(e)
                try:
                    file = "analysis/quast/HIV/" + method + "/strain_"+  str(i) + "_seed_" + str((i-2)* 10 + j) + "/contigs_reports/all_alignments_solution_2000_" + str(i) + "_" + str((i-2)* 10 + j) + ".tsv"
                    with open(file, "r") as f:
                        rd = csv.reader(f, delimiter="\t", quotechar='"')
                        for ind, read in enumerate(rd):
                            print(read)
                            print(path_weights_ref)
                            if (ind % 2 == 1):
                                path_ref = read[4]
                                path = read[5]
                                print(path_ref)
                                weight_ref = list(filter(lambda x: x[0][:-1] + "_" == path_ref, path_weights_ref))[0][1]
                                weight = list(filter(lambda x: x[0] == path, path_weights))[0][1]
                                weight_assignments_k.append([weight_ref, weight])
                except Exception as e:
                    print(e)

                try:
                    file = "analysis/quast/HIV/" + method + "/strain_"+  str(i) + "_seed_" + str((i-2)* 10 + j) + "/contigs_reports/all_alignments_solution_2000_" + str(i) + "_" + str((i-2)* 10 + j) + ".tsv"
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
                table += "\multicolumn{6}{l}{\\begin{tabular}[c]{@{}c@{}}" + str(i) + "-strain HIV graphs\\\\ (" + str(len(unique_assigned_paths)) + " samples)\end{tabular}} \\\\ \n\hline \n"
                table += method + " & \multirow{" + str(len(methods)) + "}{*}{" + "{:.2f}".format(round(np.mean(assigned_paths), 2)) + "} & " + "{:.2f}".format(round(np.mean(unique_assigned_paths), 2)) + " & " + "{:.2f}".format(round(np.mean(misassemblies), 2)) +  " & " + "{:.2f}".format(round(np.mean(mismatches), 2)) + " & " + "{:.2f}".format(round(np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1], weight_assignments_k))), 2)) + " \\\\ \n"
            else:
                table += method + " &  & " + "{:.2f}".format(round(np.mean(unique_assigned_paths), 2)) + " & " + "{:.2f}".format(round(np.mean(misassemblies), 2)) + " & " + "{:.2f}".format(round(np.mean(mismatches), 2)) + " & " + "{:.2f}".format(round(np.mean(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else x[1], weight_assignments_k))), 2)) + " \\\\ \n"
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

def plot_weight_acc_runtime():
    runtime_weight = []
    for i in range (2,6):
        for j in range(0, 10):
            print("graph", i, j)
            true_paths, true_weights = load_fasta_with_weight_HIV("data/HIV_8000_reads/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "/ground_truth_abundances.txt")
            # true_paths = list(map(lambda x: x.seq, true_paths))
            methods = ["powers_of_2", "cluster_based_k", "cluster_based_k_agglomerative_clustering", "mgs" , "mgs_agglomerative_clustering"]
            for method in methods:
                true_paths, true_weights = load_fasta_with_weight_HIV("data/HIV_8000_reads/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "/ground_truth_abundances.txt")
                weights_curr = []
                file = "results/HIV_8000_graphs/" + method + "/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "_solution_64.json"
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
                            # powers_of_2_weight_assignments.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                            # runtime_weight.append([data["time"], (abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]]) / true_weights[least_changes_ind[1]]) if true_weights[least_changes_ind[1]] != 0 else 0])
                            # runtime_weight.append([data["time"], len(data["all_weights"])])
                            # runtime_weight.append([data["time"], (abs(true_weights[least_changes_ind[1]] - all_weights[least_changes_ind[0]]))])
                            weights_curr.append([true_weights[least_changes_ind[1]], all_weights[least_changes_ind[0]]])
                            true_weights.remove(true_weights[least_changes_ind[1]])
                            all_weights.remove(all_weights[least_changes_ind[0]])  
                        print(weights_curr)
                        # runtime_weight.append([data["time"], sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 0,weights_curr))) / len(weights_curr)])
                        # runtime_weight.append([data["time"], len(data["all_weights"])])
                        runtime_weight.append([data["time"], len(data["all_weights"]) - i])
                except Exception as e:
                    print(e)
        # print(cluster_based_k_weight_assignments)
        # for ass in cluster_based_k_weight_assignments:
        #     print(ass[0], ass[1], (abs((ass[0] - ass[1]) / ass[0]) if ass[0] != 0 else 0))
        # print(i, "powers_of_2", sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 0,powers_of_2_weight_assignments))) / len(powers_of_2_weight_assignments))
        # print(i, "cluster_based_k", sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 0,cluster_based_k_weight_assignments))) / len(cluster_based_k_weight_assignments))
        # print(i, "mgs", sum(list(map(lambda x: abs((x[0] - x[1]) / x[0]) if x[0] != 0 else 0,mgs_weight_assignments))) / len(mgs_weight_assignments))
    plt.yscale("log")
    plt.xscale("log")
    plt.scatter(list(map(lambda x: x[1], runtime_weight)), list(map(lambda x: x[0], runtime_weight)))
    plt.show()

    corr, _ = pearsonr(list(map(lambda x: x[1], runtime_weight)), list(map(lambda x: x[0], runtime_weight)))
    print(corr)

if __name__ == '__main__':
    sys.exit(main())