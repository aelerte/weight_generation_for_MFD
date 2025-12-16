import sys
import glob
import json
import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict
import os

def main():
    plot_runtimes()
    plot_k()
    plot_average_weight()
    plot_all_weights()


def plot_runtimes():
    klea_runtimes = [[],[],[],[],[]]
    powers_of_2_runtimes = [[],[],[],[],[]]
    cluster_subs_runtimes = [[],[],[],[],[]]
    mgs_runtimes = [[],[],[],[],[]]
    partial_runtimes = [[],[],[],[],[]]

    for i in range (2,7):
        for j in range(0, 10):
            file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            times = []
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    klea_runtimes[i-2].append(data["time"])
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\powers_of_2\solution_2000_" + str(i) + "_" + str(j) + ".json"
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    powers_of_2_runtimes[i-2].append(data["time"])
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\cluster_based_k\solution_2000_" + str(i) + "_" + str(j) + ".json"
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    cluster_subs_runtimes[i-2].append(data["time"])
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\mgs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            try:
                with open(file, "r") as f:
                    data = json.load(f)
                    mgs_runtimes[i-2].append(data["time"])
            except Exception:
                print()
            file = "results\gridsearch_haplotypes_perfect_graphs\partial_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            # try:
            #     with open(file, "r") as f:
            #         data = json.load(f)
            #         times.append(data["time"])
            # except Exception:
            #     print()
            # klea_runtimes[i-2].append(times[0])
            # powers_of_2_runtimes[i-2].append(times[1])
            # cluster_subs_runtimes[i-2].append(times[2])
            # mgs_runtimes[i-2].append(times[3])
            # partial_runtimes[i-2].append(times[4])

    fig = plt.figure(figsize=(8, 5)) 

    print(klea_runtimes)

    labels=[]
    # Fit a linear line: y = m*x + b
    fig, ax = plt.subplots(figsize=(10, 6))

    # data = []
    # for i in range(len(klea_runtimes)):
    #     data = data + [klea_runtimes[i], powers_of_2_runtimes[i], cluster_subs_runtimes[i], mgs_runtimes[i]]
    #     labels = labels + ["Unoptimized solver" + str(i) + " haplotypes",
    #                    "Powers of 2" + str(i) + " haplotypes", "Cluster with subtracting" + str(i) + " haplotypes"
    #                    , "Cluster with MinGenSet" + str(i) + " haplotypes"]

    data=klea_runtimes + powers_of_2_runtimes + cluster_subs_runtimes + mgs_runtimes
    labels=["2","3","4","5","6","2","3","4","5","6","2","3","4","5","6","2","3","4","5","6",]
    print(labels)
    names=["Unoptimized solver", "Powers of 2", "Cluster with subtracting", "Cluster with MinGenSet"]
    name_len = np.arange(len(names)) * 5 + 3
    
    plt.title("        Unoptimized solver                   Powers of 2             Cluster with subtracting      Cluster with MinGenSet    ", loc='center')
    plt.boxplot(data, labels=labels,widths=0.2)

    # plt.xticks(name_len, names)

    plt.axvline(x=5.5)
    plt.axvline(x=10.5)
    plt.axvline(x=15.5)

    plt.ylabel("Runtime (s)")
    plt.xlabel("Number of expected haplotypes in graph")
    plt.yscale("log")
    plt.grid(True, linestyle='--', alpha=0.6, axis="y")
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/runtime_perfect_graphs.png")
    plt.show()

def plot_k():
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,9):
        for j in range(0, 10):
            file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            try:
                times = []
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results\gridsearch_haplotypes_perfect_graphs\powers_of_2\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results\gridsearch_haplotypes_perfect_graphs\cluster_based_k\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results\gridsearch_haplotypes_perfect_graphs\mgs\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(len(data["paths"]))
                file = "results\gridsearch_haplotypes_perfect_graphs\partial_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    partial_runtimes.append(len(data["paths"]))
                klea_runtimes.append(times[0])
                powers_of_2_runtimes.append(times[1])
                cluster_subs_runtimes.append(times[2])
                mgs_runtimes.append(times[3])
                partial_runtimes.append(times[4])
            except Exception as e:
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
    MFD_k = []
    klea_k = []

    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,9):
        for j in range(0, 10):
            file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
            try:
                times = []
                with open(file, "r") as f:
                    data = json.load(f)
                    if (len(data["weights"]) > 0):
                        times.append(sum(data["weights"]) / len(data["weights"]))
                    else: 
                        times.append(0)
                file = "results\gridsearch_haplotypes_perfect_graphs\powers_of_2\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    if (len(data["weights"]) > 0):
                        times.append(sum(data["weights"]) / len(data["weights"]))
                    else:
                        times.append(0)
                file = "results\gridsearch_haplotypes_perfect_graphs\cluster_based_k\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(sum(data["weights"]) / len(data["weights"]))
                file = "results\gridsearch_haplotypes_perfect_graphs\mgs\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(sum(data["weights"]) / len(data["weights"]))
                file = "results\gridsearch_haplotypes_perfect_graphs\partial_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(sum(data["weights"]) / len(data["weights"]))
                klea_runtimes.append(times[0])
                powers_of_2_runtimes.append(times[1])
                cluster_subs_runtimes.append(times[2])
                mgs_runtimes.append(times[3])
                partial_runtimes.append(times[4])
            except Exception as e:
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
                file = "results\gridsearch_haplotypes_perfect_graphs\\no_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results\gridsearch_haplotypes_perfect_graphs\powers_of_2\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results\gridsearch_haplotypes_perfect_graphs\cluster_based_k\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results\gridsearch_haplotypes_perfect_graphs\mgs\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                file = "results\gridsearch_haplotypes_perfect_graphs\partial_weights\solution_2000_" + str(i) + "_" + str(j) + ".json"
                with open(file, "r") as f:
                    data = json.load(f)
                    times.append(data["weights"])
                klea_runtimes.append(times[0])
                powers_of_2_runtimes.append(times[1])
                cluster_subs_runtimes.append(times[2])
                mgs_runtimes.append(times[3])
                partial_runtimes.append(times[4])
            except Exception as e:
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

if __name__ == '__main__':
    sys.exit(main())