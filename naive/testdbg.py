# test naive
from graphs import DBG
import unittest

graph = DBG(3, "ATGCATG")

class TestDBG(unittest.TestCase):

    def test_kmer_index(self):
        graph = DBG(3, "ATGCATG")

        expected = {
            "ATG": [0, 4],
            "TGC": [1],
            "GCA": [2],
            "CAT": [3]
        }

        self.assertEqual(graph.kmer_index, expected)

    def test_nodes(self):
        graph = DBG(3, "ATGCATG")

        expected = {"AT", "TG", "GC", "CA"}

        self.assertEqual(set(graph.nodes.keys()), expected)

    def test_edges(self):
        graph = DBG(3, "ATGCATG")

        expected = {
            "ATG": ("AT", "TG"),
            "TGC": ("TG", "GC"),
            "GCA": ("GC", "CA"),
            "CAT": ("CA", "AT")
        }

        self.assertEqual(graph.edges, expected)

    def test_adjacency(self):
        graph = DBG(3, "ATGCATG")

        self.assertEqual(graph.nodes["AT"].next, {"TG"})
        self.assertEqual(graph.nodes["AT"].prev, {"CA"})

        self.assertEqual(graph.nodes["TG"].next, {"GC"})
        self.assertEqual(graph.nodes["TG"].prev, {"AT"})

    def test_degrees_cycle(self):
        graph = DBG(3, "ATGCATG")

        for node in graph.nodes:
            self.assertEqual(graph.indegree(node), 1)
            self.assertEqual(graph.outdegree(node), 1)

    def test_branching(self):
        graph = DBG(3, "ATGATC")

        # ATG, TGA, GAT, ATC
        # AT -> TG -> GA -> AT -> TC

        self.assertEqual(graph.outdegree("AT"), 2)
        self.assertEqual(graph.indegree("AT"), 1)

        self.assertEqual(graph.nodes["AT"].next, {"TG", "TC"})

    def test_repeated_kmers(self):
        graph = DBG(3, "AAAAA")

        self.assertEqual(graph.kmer_index, {"AAA": [0, 1, 2]})
        self.assertEqual(set(graph.nodes.keys()), {"AA"})
        self.assertEqual(graph.edges, {"AAA": ("AA", "AA")})

        # A self-loop contributes one incoming and one outgoing edge.
        self.assertEqual(graph.indegree("AA"), 1)
        self.assertEqual(graph.outdegree("AA"), 1)

    def test_invalid_k(self):
        with self.assertRaises(ValueError):
            DBG(1, "ATGC")

        with self.assertRaises(ValueError):
            DBG(1, "ATGC")

    def test_k_equals_sequence_length(self):
        graph = DBG(4, "ATGC")

        self.assertEqual(graph.kmer_index, {"ATGC": [0]})
        self.assertEqual(set(graph.nodes.keys()), {"ATG", "TGC"})
        self.assertEqual(graph.edges, {"ATGC": ("ATG", "TGC")})


if __name__ == "__main__":
    unittest.main()