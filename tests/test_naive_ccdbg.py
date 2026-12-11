# test naive
from naive.graphs import DBG, ColoredDBG, ColoredCompactedDBG
import unittest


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
            DBG(5, "ATGC")

    def test_k_equals_sequence_length(self):
        graph = DBG(4, "ATGC")

        self.assertEqual(graph.kmer_index, {"ATGC": [0]})
        self.assertEqual(set(graph.nodes.keys()), {"ATG", "TGC"})
        self.assertEqual(graph.edges, {"ATGC": ("ATG", "TGC")})


class TestColoredDBG(unittest.TestCase):

    def setUp(self):
        self.graph = ColoredDBG(3, {"sample1": "ATGCA", "sample2": "ATGCT"})

    def test_kmer_index(self):
        self.assertEqual(self.graph.kmer_index, {
            "ATG": [("sample1", 0), ("sample2", 0)],
            "TGC": [("sample1", 1), ("sample2", 1)],
            "GCA": [("sample1", 2)],
            "GCT": [("sample2", 2)]
        })

    def test_colors(self):
        self.assertEqual(self.graph.colors, {
            "ATG": {"sample1", "sample2"},
            "TGC": {"sample1", "sample2"},
            "GCA": {"sample1"},
            "GCT": {"sample2"}
        })

    def test_graph_structure(self):
        self.assertEqual(set(self.graph.nodes), {"AT", "TG", "GC", "CA", "CT"})
        self.assertEqual(self.graph.edges, {
            "ATG": ("AT", "TG"), "TGC": ("TG", "GC"),
            "GCA": ("GC", "CA"), "GCT": ("GC", "CT")
        })
        self.assertEqual(self.graph.nodes["GC"].next, {"CA", "CT"})
        self.assertEqual(self.graph.outdegree("GC"), 2)

    def test_repeated_kmers(self):
        graph = ColoredDBG(3, {"a": "AAAAA", "b": "AAA"})
        self.assertEqual(graph.kmer_index["AAA"], [("a", 0), ("a", 1), ("a", 2), ("b", 0)])
        self.assertEqual(graph.get_colors("AAA"), {"a", "b"})

    def test_missing_kmer(self):
        self.assertEqual(self.graph.get_colors("CCC"), set())

    def test_color_copy(self):
        colors = self.graph.get_colors("ATG")
        colors.clear()
        self.assertEqual(self.graph.get_colors("ATG"), {"sample1", "sample2"})

    def test_invalid_k(self):
        with self.assertRaises(ValueError):
            ColoredDBG(1, {"a": "ATGC"})


class TestColoredCompactedDBG(unittest.TestCase):

    def setUp(self):
        self.graph = ColoredCompactedDBG(3, {"sample1": "ATGCA", "sample2": "ATGCT"})

    def test_linear_path(self):
        graph = ColoredCompactedDBG(3, {"a": "ATGCA"})
        self.assertEqual(list(graph.unitigs.values()), ["ATGCA"])

    def test_branching_unitigs(self):
        self.assertCountEqual(self.graph.unitigs.values(), ["ATGC", "GCA", "GCT"])

    def test_endpoints(self):
        expected = {"ATGC": ("AT", "GC"), "GCA": ("GC", "CA"), "GCT": ("GC", "CT")}
        for uid, sequence in self.graph.unitigs.items():
            self.assertEqual(self.graph.unitig_endpoints[uid], expected[sequence])

    def assert_kmers_preserved(self, graph):
        kmers = []
        for uid, sequence in graph.unitigs.items():
            path = graph.unitig_kmers[uid]
            self.assertEqual(path, [sequence[i:i + graph.k] for i in range(len(sequence) - graph.k + 1)])
            self.assertEqual(graph.unitig_colors[uid], [graph.colors[kmer] for kmer in path])
            kmers.extend(path)
        self.assertCountEqual(kmers, graph.edges.keys())

    def test_kmer_and_color_preservation(self):
        self.assert_kmers_preserved(self.graph)

    def test_mixed_colors(self):
        graph = ColoredCompactedDBG(3, {"a": "ATGCA", "b": "TGC"})
        self.assertEqual(len(graph.unitigs), 1)
        uid = next(iter(graph.unitigs))
        self.assertEqual(graph.unitigs[uid], "ATGCA")
        self.assertEqual(graph.unitig_colors[uid], [{"a"}, {"a", "b"}, {"a"}])
        self.assertEqual(graph.get_unitig_colors(uid), {"a", "b"})
        self.assertEqual(graph.get_unitig_shared_colors(uid), {"a"})

    def test_isolated_cycle(self):
        graph = ColoredCompactedDBG(3, {"a": "ATGCAT"})
        self.assertEqual(len(graph.unitigs), 1)
        uid = next(iter(graph.unitigs))
        start, end = graph.unitig_endpoints[uid]
        self.assertEqual(start, end)
        self.assert_kmers_preserved(graph)

    def test_self_loop(self):
        graph = ColoredCompactedDBG(3, {"a": "AAAAA"})
        self.assertEqual(list(graph.unitigs.values()), ["AAA"])
        self.assert_kmers_preserved(graph)

    def test_disconnected_components(self):
        graph = ColoredCompactedDBG(3, {"a": "ATGC", "b": "CCCC"})
        self.assertCountEqual(graph.unitigs.values(), ["ATGC", "CCC"])
        self.assert_kmers_preserved(graph)

    def test_recompaction(self):
        before = dict(self.graph.unitigs)
        self.graph.compact()
        self.assertCountEqual(self.graph.unitigs.values(), before.values())
        self.assert_kmers_preserved(self.graph)

    def test_invalid_k(self):
        with self.assertRaises(ValueError):
            ColoredCompactedDBG(1, {"a": "ATGC"})

def test_grouped_reads():

    samples = {
        "sample1": ["AACTG", "ACTGC"],
        "sample2": ["ACTGA", "CTGAC"]
    }

    graph = ColoredCompactedDBG(3, samples)

    assert graph.get_colors("AAC") == {"sample1"}

    assert graph.get_colors("ACT") == {
        "sample1", "sample2"
    }

    assert graph.get_colors("GAC") == {"sample2"}


def test_grouped_reads_no_artificial_kmers():

    samples = {
        "sample1": ["AAA", "CCC"]
    }

    graph = ColoredCompactedDBG(3, samples)

    assert set(graph.kmer_index) == {
        "AAA", "CCC"
    }


def test_grouped_reads_repeated_color():

    samples = {
        "sample1": ["AAC", "AAC", "AAC"]
    }

    graph = ColoredCompactedDBG(3, samples)

    assert graph.get_colors("AAC") == {"sample1"}

    assert len(graph.kmer_index["AAC"]) == 3


def test_grouped_reads_empty_sample():

    samples = {
        "sample1": ["AAC"],
        "sample2": []
    }

    graph = ColoredCompactedDBG(3, samples)

    assert graph.get_colors("AAC") == {"sample1"}


def test_grouped_reads_invalid_nucleotides():

    samples = {
        "sample1": ["AAC", "AAN"]
    }

    graph = ColoredCompactedDBG(3, samples)

    assert set(graph.kmer_index) == {"AAC"}


def test_single_sequence_compatibility():

    samples = {
        "sample1": "AACTG",
        "sample2": "ACTGA"
    }

    graph = ColoredCompactedDBG(3, samples)

    assert graph.get_colors("ACT") == {
        "sample1", "sample2"
    }

if __name__ == "__main__":
    unittest.main()
