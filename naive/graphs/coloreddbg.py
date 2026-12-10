# coloured
from .naivedbg import DBG

class ColoredDBG(DBG):
    def __init__(self, k, sequences):
        if k < 2:
            raise ValueError("k must be at least 2")
        self.sequences = sequences
        self.k = k

        self.kmer_index = {}
        self.nodes = {}
        self.edges = {}
        self.colors = {}

        self.build_kmer_index()
        self.build_graph()

    # functions:
    def build_kmer_index(self):
        for sample_id, sequence in self.sequences.items():
            for i in range(len(sequence) - self.k + 1):
                kmer = sequence[i:i + self.k]

                if kmer not in self.kmer_index:
                    self.kmer_index[kmer] = []

                self.kmer_index[kmer].append((sample_id, i))

                if kmer not in self.colors:
                    self.colors[kmer] = set()

                self.colors[kmer].add(sample_id)

    def get_colors(self, kmer):
        return self.colors.get(kmer, set()).copy()