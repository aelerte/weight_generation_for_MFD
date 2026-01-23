import json

from path_accuracy import nodes_to_string


def main():
    to_fasta()

def to_fasta():
    for i in range (2,10):
        for j in range(0, 10):
            output_file = "analysis/quast/fasta_solutions/HIV/mgs_agglomerative_clustering/solution_2000_" + str(i) + "_" + str((i - 2) * 10 + j) + ".fasta"
            solution_file = "results/HIV_8000_graphs/mgs_agglomerative_clustering/"+ str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "_solution_64.json"
            graph_file = "data/HIV_8000_graphs/" + str(i) + "-strain_seed_" + str((i - 2) * 10 + j) + "/final_graph.gfa"
            # output_file = "analysis/quast/fasta_solutions/HCV/mgs_agglomerative_clustering/solution_2000_" + str(i) + "_" + str(j) + ".fasta"
            # solution_file = "results/HCV_graphs/mgs_agglomerative_clustering/"+ str(i) + "-strain_seed_" + str(j) + "_solution_64.json"
            # graph_file = "data/HCV_graphs/" + str(i) + "-strain_seed_" + str(j) + "/mod_graph.gfa"
            # output_file = "analysis/quast/fasta_solutions/noisy_graphs/mgs_agglomerative_clustering/solution_2000_" + str(i) + "_" + str(j) + ".fasta"
            # solution_file = "results/noisy_graphs/mgs_agglomerative_clustering/solution_2000_" + str(i) + "_" + str(j) + "_64.json"
            # graph_file = "data/gridsearch_haplotypes_perfect_graphs/graph_2000_" + str(i) + "_" + str(j) + ".gfa"
            output=[]
            data={}
            try:
                with open(solution_file, "r") as f:
                    data = json.load(f)
            except Exception as e:
                print(e)
                continue

            for ind, path in enumerate(data["paths"]):
                path = nodes_to_string(path, graph_file)
                out1 = "path" + str(ind) + " " + str(data["weights"][ind]) + "x"
                out2 = path
                print(path)
                output.append('>%s\n%s' % (out1, out2)) 
            with open(output_file, 'w') as f:
                f.write('\n'.join(output))

if __name__ == "__main__":
    main()