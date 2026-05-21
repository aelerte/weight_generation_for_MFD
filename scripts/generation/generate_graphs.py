import random
import numpy as np
import igraph as ig

def main():
    for i in range(2, 10):
        for j in range(0, 10):
            print(i, j)
            genome = create_genome(2000)
            haps = create_haplotypes(genome, 0.005, i)
            weights = generate_weights(i)
            g, contigs = make_graph(haps, weights, 100)
            g = contract_vertices(g)
            save_haps_to_file(haps, weights, f'data/new_graphs/true_haps_{i}_{j}.fasta')
            write_gfa(g, f'data/new_graphs/graph_{i}_{j}.gfa', [])
            create_abundance_file(g, f'data/new_graphs/abundances_{i}_{j}.txt')
    return

def create_genome(length: int) -> str:
    return ''.join(random.choices("ACTG", k=length))

def create_haplotypes(genome: str, mutationrate: float, num_haps: int) -> np.array:
    haplotypes = []
    bases = "ACTG"

    for i in range(num_haps):
        haplotype = list(genome)
        for j in range(len(haplotype)):
            if random.random() < mutationrate:
                haplotype[j] = random.choice([b for b in bases if b != genome[i]])
        haplotypes.append("".join(haplotype))
    return np.array(haplotypes)

def generate_weights(num_haps: int) -> np.array:
    splits = 0
    for i in range(1, num_haps + 1):
        splits += 2**i
    weights = []
    for i in range(1, num_haps + 1):
        weights.append(1000 * i / splits)
    return weights

def make_graph(haplotypes: np.ndarray, weights: np.ndarray, contig_length: int) -> tuple[ig.Graph, list]:
    g = ig.Graph(directed=True)
    # vertex attributes: seq, contigs, weight
    # edge attributes: ori
    # (no pre-declaration needed in igraph)

    last_vertices = []
    contig_dict = {}
    for i in range(len(haplotypes[0])):
        used_bases = []
        corresponding_vertices = []
        current_vertices = []
        for j in range(len(haplotypes)):
            if haplotypes[j][i] in used_bases:
                index = used_bases.index(haplotypes[j][i])
                vertex = corresponding_vertices[index]
                g.vs[vertex]["weight"] += weights[j]
            else:
                g.add_vertex(seq=haplotypes[j][i], weight=weights[j], contigs=[])
                vertex = g.vcount() - 1
                used_bases.append(haplotypes[j][i])
                corresponding_vertices.append(vertex)
            if i != 0:
                if g.get_eid(last_vertices[j], vertex, error=False) == -1:
                    g.add_edge(last_vertices[j], vertex, ori='++')
            if i % contig_length == 0:
                contig = haplotypes[j][i::]
                if len(contig) > contig_length + 20:
                    contig = contig[:contig_length + 19]
                if vertex in contig_dict:
                    contig_dict[vertex].append(contig)
                else:
                    contig_dict[vertex] = [contig]
            current_vertices.append(vertex)
        last_vertices = current_vertices

    # add contigs to vertices
    contig_number = 0
    contig_numbers_list = []
    for v, contigs in contig_dict.items():
        for seq in contigs:
            assert g.vs[v]["seq"] == seq[0]
            g.vs[v]["contigs"] = g.vs[v]["contigs"] + [str(contig_number)]
            seq = seq[1:]
            next_node = v
            while len(seq) > 0:
                neighbors = g.successors(next_node)
                new_node = [u for u in neighbors if g.vs[u]["seq"] == seq[0]][0]
                g.vs[new_node]["contigs"] = g.vs[new_node]["contigs"] + [str(contig_number)]
                seq = seq[1:]
                next_node = new_node
            contig_numbers_list.append(str(contig_number))
            contig_number += 1
    return g, contig_numbers_list

def create_abundance_file(g: ig.Graph, filename: str):
    with open(filename, 'w') as f:
        for v in g.vs:
            f.write(f"{v.index}:{v['weight']}\n")

def contract_vertices(g: ig.Graph) -> ig.Graph:
    edges_to_contract = [(e.source, e.target) for e in g.es]
    vertices_to_remove = []
    for s, t in edges_to_contract:
        if s in vertices_to_remove or t in vertices_to_remove:
            continue
        if (g.outdegree(s) == 1 and g.indegree(t) == 1) and g.vs[s]["weight"] == g.vs[t]["weight"]:
            g.vs[t]["seq"] = g.vs[s]["seq"] + g.vs[t]["seq"]
            g.vs[t]["contigs"] = list(set(g.vs[s]["contigs"]) | set(g.vs[t]["contigs"]))
            for e in g.es.select(_target=s):
                new_start = e.source
                if g.get_eid(new_start, t, error=False) == -1:
                    g.add_edge(new_start, t, ori='++')
            vertices_to_remove.append(s)
    g.delete_vertices(vertices_to_remove)
    return g

def write_gfa(g: ig.Graph, gfa_file: str, paths=None):
    contigs = {}
    with open(gfa_file, 'w') as f:
        f.write("H\tVN:Z:1.0")
        for v in g.vs:
            f.write("\nS\t{}\t{}".format(v.index, v["seq"]))
            for w in g.successors(v.index):
                eid = g.get_eid(v.index, w)
                ori = g.es[eid]["ori"]
                assert len(ori) == 2
                f.write("\nL\t{}\t{}\t{}\t{}\t0M".format(v.index, ori[0], w, ori[1]))
            for k in v["contigs"]:
                if k in contigs:
                    contigs[k].append(v.index)
                else:
                    contigs[k] = [v.index]

        if paths is not None:
            if len(paths) > 0:
                path_info = paths
            else:
                path_info = contigs
            for k, node_list in path_info.items():
                if len(node_list) == 0:
                    print("Skipping length 0 path")
                    continue
                path = ""
                for v in node_list:
                    path += str(v) + '+,'
                path = path.rstrip(',')
                f.write("\nP\t{}\t{}".format(k, path))
    return

def save_haps_to_file(haps, weights, filename):
    with open(filename, "w") as f:
        for i in range(len(haps)):
            f.write(f'>path{i} {weights[i]}x freq={round(weights[i] / sum(weights), 3)}\n{haps[i]}\n')

if __name__ == "__main__":
    main()