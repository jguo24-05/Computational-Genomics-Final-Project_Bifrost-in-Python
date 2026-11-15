# colored compacted
from .coloreddbg import ColoredDBG

class ColoredCompactedDBG(ColoredDBG):
    def __init__(self, sequences, k):
        super().__init__(sequences, k)

        # unitig_id -> sequence
        self.unitigs = {}

        # unitig_id -> ordered list of k-mers
        self.unitig_kmers = {}

        # unitig_id -> list of colour sets, one per k-mer
        self.unitig_colors = {}

        # unitig_id -> (start_node, end_node)
        self.unitig_endpoints = {}

        self.compact()

    def compact(self):
        self.unitigs.clear()
        self.unitig_kmers.clear()
        self.unitig_colors.clear()
        self.unitig_endpoints.clear()

        visited = set()
        unitig_id = 0

        def add_unitig(path, start, end):
            nonlocal unitig_id

            # Each edge in path is a k-mer.
            sequence = path[0]

            for kmer in path[1:]:
                sequence += kmer[-1]

            self.unitigs[unitig_id] = sequence
            self.unitig_kmers[unitig_id] = path.copy()
            self.unitig_colors[unitig_id] = [
                self.colors[kmer].copy() for kmer in path
            ]
            self.unitig_endpoints[unitig_id] = (start, end)

            unitig_id += 1

        def edge_kmer(source, target):
            # source and target are (k-1)-mers.
            return source + target[-1]

        # 1. Paths starting at non-1-in-1-out nodes
        for node in self.nodes:
            if self.indegree(node) == 1 and self.outdegree(node) == 1:
                continue

            for neighbor in self.nodes[node].next:
                first_kmer = edge_kmer(node, neighbor)

                if first_kmer in visited:
                    continue

                path = [first_kmer]
                visited.add(first_kmer)

                current = neighbor

                while (
                    self.indegree(current) == 1
                    and self.outdegree(current) == 1
                ):
                    next_node = next(iter(self.nodes[current].next))
                    kmer = edge_kmer(current, next_node)

                    if kmer in visited:
                        break

                    path.append(kmer)
                    visited.add(kmer)
                    current = next_node

                add_unitig(path, node, current)

        # 2. Isolated cycles (all nodes have degree 1 in and out)
        for kmer in self.edges:
            if kmer in visited:
                continue

            start = self.edges[kmer][0]
            current = start
            path = []

            while True:
                next_node = next(iter(self.nodes[current].next))
                current_kmer = edge_kmer(current, next_node)

                if current_kmer in visited:
                    break

                path.append(current_kmer)
                visited.add(current_kmer)
                current = next_node

            if path:
                add_unitig(path, start, current)

    def get_unitig_colors(self, unitig_id):
        """Return the union of colours across a unitig."""
        result = set()

        for colors in self.unitig_colors[unitig_id]:
            result.update(colors)

        return result

    def get_unitig_shared_colors(self, unitig_id):
        """Return samples containing every k-mer in the unitig."""
        color_sets = self.unitig_colors[unitig_id]

        if not color_sets:
            return set()

        return set.intersection(*color_sets)
