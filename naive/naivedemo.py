# naivedemo.py
# small file for preliminary testing of naive implementation using tiny genomes of 5bp length
import math
from graphs import (
    DBG,
    CompactedDBG,
    ColoredDBG,
    ColoredCompactedDBG
)

def main():
    sequences = {
        "sample1": "ATGCA",
        "sample2": "ATGCT"
    }

    k = 3

    graph = ColoredCompactedDBG(k, sequences)

    print("K-mer index:", graph.kmer_index)
    print("Nodes:", list(graph.nodes.keys()))
    print("Edges:", graph.edges)
    print("Colors:", graph.colors)

    print("\nCompacted graph:")

    for uid, sequence in graph.unitigs.items():
        print("Unitig:", uid)
        print("Sequence:", sequence)
        print("K-mers:", graph.unitig_kmers[uid])
        print("Colors:", graph.unitig_colors[uid])
        print("Endpoints:", graph.unitig_endpoints[uid])
        print()


if __name__ == "__main__":
    main()