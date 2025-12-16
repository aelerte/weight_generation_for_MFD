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
    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,3):
        for j in range(0, 6):
            file = "results\HIV_klea\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(data["time"])
            file = "results\HIV_powers_of_2\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                powers_of_2_runtimes.append(data["time"])
            file = "results\HIV_cluster_subs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(data["time"])
            # file = "results\HIV_mgs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(data["time"])
            # file = "results\HIV_partial\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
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

    for i in range (2,3):
        for j in range(0, 6):
            file = "results\HIV_klea\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(len(data["paths"]))
            file = "results\HIV_powers_of_2\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                powers_of_2_runtimes.append(len(data["paths"]))
            file = "results\HIV_cluster_subs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(len(data["paths"]))
            # file = "results\HIV_mgs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(len(data["paths"]))
            # file = "results\HIV_partial\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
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
    MFD_k = []
    klea_k = []

    klea_runtimes = []
    powers_of_2_runtimes = []
    cluster_subs_runtimes = []
    mgs_runtimes = []
    partial_runtimes = []

    for i in range (2,3):
        for j in range(0, 6):
            file = "results\HIV_klea\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                if (len(data["weights"]) > 0):
                    klea_runtimes.append(sum(data["weights"]) / len(data["weights"]))
                else: 
                    klea_runtimes.append(0)
            file = "results\HIV_powers_of_2\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                if (len(data["weights"]) > 0):
                    powers_of_2_runtimes.append(sum(data["weights"]) / len(data["weights"]))
                else:
                    powers_of_2_runtimes.append(0)
            file = "results\HIV_cluster_subs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(sum(data["weights"]) / len(data["weights"]))
            # file = "results\HIV_mgs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(sum(data["weights"]) / len(data["weights"]))
            # file = "results\HIV_partial\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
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
            file = "results\HIV_klea\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(data["weights"])
            file = "results\HIV_powers_of_2\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                powers_of_2_runtimes.append(data["weights"])
            file = "results\HIV_cluster_subs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            with open(file, "r") as f:
                data = json.load(f)
                cluster_subs_runtimes.append(data["weights"])
            # file = "results\HIV_mgs\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
            # with open(file, "r") as f:
            #     data = json.load(f)
            #     mgs_runtimes.append(data["weights"])
            # file = "results\HIV_partial\\" + str(i) + "-strain_seed_" + str(j) + "_solution.json"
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

if __name__ == '__main__':
    sys.exit(main())