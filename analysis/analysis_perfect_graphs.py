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
    MFD_runtimes = []
    klea_runtimes = []

    for i in range (2,7):
        for j in range(0, 10):
            file = "solutions\MFD_gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                MFD_runtimes.append(data["time"])
            file = "solutions\gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_runtimes.append(data["time"])

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    plt.plot(MFD_runtimes, color='red')
    plt.plot(klea_runtimes, color='green')

    plt.ylabel("Runtime (s)")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/runtime_perfect_graphs.png")
    plt.show()

def plot_k():
    MFD_k = []
    klea_k = []

    for i in range (2,7):
        for j in range(0, 10):
            file = "solutions\MFD_gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                MFD_k.append(len(data["paths"]))
            file = "solutions\gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_k.append(len(data["paths"]))

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    plt.plot(MFD_k, color='red')
    plt.plot(klea_k, color='green')

    plt.ylabel("Number of haplotypes")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/haplotype_count_perfect_graphs.png")
    plt.show()

def plot_average_weight():
    MFD_k = []
    klea_k = []

    for i in range (2,7):
        for j in range(0, 10):
            file = "solutions\MFD_gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                MFD_k.append(sum(data["weights"])/ len(data["weights"]) if len(data["weights"]) else 0)
            file = "solutions\gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_k.append(sum(data["weights"])/ len(data["weights"]) if len(data["weights"]) else 0)

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    plt.plot(MFD_k, color='red')
    plt.plot(klea_k, color='green')

    plt.ylabel("Average path weight")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/average_weight_perfect_graphs.png")
    plt.show()

def plot_all_weights():
    MFD_k = []
    klea_k = []

    for i in range (2,7):
        for j in range(0, 10):
            file = "solutions\MFD_gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                MFD_k.append(data["weights"])
            file = "solutions\gridsearch_haplotypes_perfect_graphs\solution_2000_" + str(i) + "_" + str(j) + ".json"
            with open(file, "r") as f:
                data = json.load(f)
                klea_k.append(data["weights"])

    plt.figure(figsize=(8, 5)) 



    # Fit a linear line: y = m*x + b
    fig, ax = plt.subplots(figsize=(10, 6))

    for idx, x in enumerate(MFD_k):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='red')

    for idx, x in enumerate(klea_k):
        ax.plot([idx] * len(x),x, 'o', markersize=8, alpha=0.6, color='green')

    plt.ylabel("Path weight")
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig("figures/weights_perfect_graphs.png")
    plt.tight_layout()
    plt.show()

if __name__ == '__main__':
    sys.exit(main())