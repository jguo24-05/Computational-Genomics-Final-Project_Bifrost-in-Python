import pytest
import random
from collections import Counter

from bifrost import BBF
from bifrost.cDBG import cDBG
from bifrost.ccDBG import ccDBG
from bifrost.kmer import (
    canonical, 
    reverse_complement, 
    gmer_hash, 
    iter_canonical_kmers,
)
from bifrost.algos import (
    filter_reads,
    insert,
    insert_unitig,
    find,
    extend,
    extendforward,
    extendkmer,
    insert_cdbg,
    LCP,
    remove_fp,
    join,
    extendkmerDBG,
    associate_colors,
    color_container_index,
    populate_color_containers,
    find_ccdbg,
    build_ccDBG
)

K = 3
G = 2
NB_ELEMS = 1000
BITS_PER_ELEM = 32

# fixtures used so fresh object is used for each test
@pytest.fixture
def bbf():
    return BBF.BlockedBloomFilter(
        G, NB_ELEMS, BITS_PER_ELEM
    )


@pytest.fixture
def graph():
    return cDBG(K, G)


@pytest.fixture
def color_graph():
    return ccDBG([], {})


@pytest.fixture(autouse=True)
def fixed_seed():
    state = random.getstate()
    random.seed(42)

    yield

    random.setstate(state)

@pytest.fixture
def color_graph():
    return ccDBG(K, [], {})

# Algorithm 1: Construct Blocked Bloom Filters
def test_filter_configuration():
    bbf = make_bbf([[]])

    assert bbf.g == G
    assert bbf.nb_bits_per_elem == BITS_PER_ELEM

    expected_blocks = (
        NB_ELEMS * BITS_PER_ELEM
        + BBF.BBF_MASK_BITS_BLOCK
    ) // BBF.BBF_NB_BITS_BLOCK

    assert bbf.blocks == expected_blocks

def test_filter_empty_reads():
    bbf = make_bbf([[]])

    assert not BBF.may_contain(bbf, "AAC")

    for block in bbf.table:
        assert block.bits_occupancy == 0

def test_filter_short_reads():
    # k = 3, so none of these reads contain a valid k-mer
    bbf = make_bbf([["A", "AC", ""]])

    assert not BBF.may_contain(bbf, "AAC")

    for block in bbf.table:
        assert block.bits_occupancy == 0

def test_filter_single_occurrence():
    bbf = make_bbf([["AAC"]])

    # AAC should be inserted into bbf1 not bbf2
    assert not BBF.may_contain(bbf, "AAC")

def test_filter_double_occurrence():
    bbf = make_bbf([["AAC", "AAC"]])

    # works since AAC is inserted into bbf2 and bbf1
    assert BBF.may_contain(bbf, "AAC")

def test_filter_mixed_occurrences():
    reads = [["AACTG", "AACT"]]

    bbf = make_bbf(reads)

    assert BBF.may_contain(bbf, "AAC")
    assert BBF.may_contain(bbf, "ACT")
    assert not BBF.may_contain(bbf, "CAG")

def test_filter_reverse_complements():
    reads = [["AAC", "GTT"]]

    bbf = make_bbf(reads)

    assert BBF.may_contain(bbf, "AAC")
    assert BBF.may_contain(bbf, "GTT")

def test_filter_repeated_kmers_in_read():
    bbf = make_bbf([["AAAAA"]])

    assert BBF.may_contain(bbf, "AAA")

def test_filter_invalid_nucleotides():
    reads = [["AAN", "AAN", "AAC", "AAC"]]

    bbf = make_bbf(reads)

    assert BBF.may_contain(bbf, "AAC")

def test_skip_invalid_kmers():
    result = list(iter_canonical_kmers("AACNACT", 3))

    assert result == ["AAC", "ACT"]

def test_filter_lowercase_reads():
    reads = [["aac", "AAC"]]

    bbf = make_bbf(reads)

    assert BBF.may_contain(bbf, "AAC")

def test_filter_read_order():
    reads = [["AACTG", "AACT"]]

    bbf1 = make_bbf(reads)
    bbf2 = make_bbf([reads[0][::-1]])

    for x in ["AAC", "ACT"]:
        assert BBF.may_contain(bbf1, x)
        assert BBF.may_contain(bbf2, x)

# Algorithm 2: Insert k-mer into a BBF
def test_insert_new_kmer(bbf):
    assert insert(bbf, "AAC") is True
    assert BBF.may_contain(bbf, "AAC")

def test_insert_duplicate_kmer(bbf):
    assert insert(bbf, "AAC") is True
    assert insert(bbf, "AAC") is False

def test_insert_duplicate_occupancy(bbf):
    insert(bbf, "AAC")

    before = sum(
        block.bits_occupancy for block in bbf.table
    )

    insert(bbf, "AAC")

    after = sum(
        block.bits_occupancy for block in bbf.table
    )

    assert before == after

def test_insert_bit_occupancy(bbf):
    insert(bbf, "AAC")

    total = sum(
        block.bits_occupancy for block in bbf.table
    )

    assert total == bbf.k

def test_insert_reverse_complement(bbf):
    assert insert(bbf, "AAC") is True
    assert insert(bbf, "GTT") is False

    assert BBF.may_contain(bbf, "AAC")
    assert BBF.may_contain(bbf, "GTT")

def test_insert_uninitialized_bbf():
    bbf = BBF.BlockedBloomFilter(G, 0, 0)

    assert bbf.table is None
    assert insert(bbf, "AAC") is False

# Algorithm 3: Insert a Unitig into a cdBG
def test_insert_repeated_minimizer(graph):
    uid = insert_unitig(graph, "AAAAA")

    minh = gmer_hash("AA")

    assert graph.M == {
        minh: [
            (uid, 0),
            (uid, 1),
            (uid, 2),
            (uid, 3)
        ]
    }

def test_insert_unitig_shared_minimizers(graph):
    uid1 = insert_unitig(graph, "AAA")
    uid2 = insert_unitig(graph, "TTT")

    minh = gmer_hash("AA")

    assert set(graph.M[minh]) == {
        (uid1, 0),
        (uid1, 1),
        (uid2, 0),
        (uid2, 1)
    }

def test_insert_unitig_single(graph):
    uid = insert_unitig(graph, "AACTG")

    assert uid == 0
    assert graph.U == ["AACTG"]


def test_insert_unitig_multiple(graph):
    uid1 = insert_unitig(graph, "AACTG")
    uid2 = insert_unitig(graph, "CCC")

    assert uid1 == 0
    assert uid2 == 1
    assert graph.U == ["AACTG", "CCC"]


def test_insert_unitig_minimum_length(graph):
    uid = insert_unitig(graph, "AAC")

    assert graph.U[uid] == "AAC"


def test_insert_unitig_short(graph):
    with pytest.raises(ValueError):
        insert_unitig(graph, "AA")


def test_insert_unitig_empty(graph):
    with pytest.raises(ValueError):
        insert_unitig(graph, "")


def test_insert_unitig_minimizer_positions(graph):
    uid = insert_unitig(graph, "AACTG")

    assert len(graph.M) > 0

    for positions in graph.M.values():
        for unitig_id, pos in positions:
            assert unitig_id == uid
            assert 0 <= pos <= len("AACTG") - G

# Algorithm 4: Find a k-mer in a Unitig in a cdBG
def test_find_empty_graph(graph):
    assert find("AAC", graph) == (-1, -1)


@pytest.mark.parametrize("x, expected", [
    ("AAC", (0, 0)),
    ("ACT", (1, 0)),
    ("CTG", (2, 0)),
])
def test_find_existing_kmer(graph, x, expected):
    insert_unitig(graph, "AACTG")

    assert find(x, graph) == expected


def test_find_missing_kmer(graph):
    insert_unitig(graph, "AACTG")

    assert find("CCC", graph) == (-1, -1)


def test_find_multiple_unitigs(graph):
    insert_unitig(graph, "AACTG")
    insert_unitig(graph, "CCC")

    assert find("CCC", graph) == (0, 1)


@pytest.mark.parametrize("x, expected", [
    ("GTT", (0, 0)),
    ("AGT", (1, 0)),
    ("CAG", (2, 0)),
])
def test_find_reverse_complement(graph, x, expected):
    insert_unitig(graph, "AACTG")

    assert find(x, graph) == expected


def test_find_shared_minimizer(graph):
    insert_unitig(graph, "AACTG")

    assert find("AAG", graph) == (-1, -1)

# Algorithm 5: Unitig extraction from a BBF
def test_extend_linear():
    bbf = make_extension_bbf([
        "AAC", "ACT", "CTG"
    ])

    assert extend("AAC", bbf) == "AACTG"


def test_extend_from_middle():
    bbf = make_extension_bbf([
        "AAC", "ACT", "CTG"
    ])

    assert extend("ACT", bbf) == "AACTG"


def test_extend_from_end():
    bbf = make_extension_bbf([
        "AAC", "ACT", "CTG"
    ])

    assert extend("CTG", bbf) == "AACTG"


def test_extend_no_successor():
    bbf = make_extension_bbf(["AAC"])

    assert extend("AAC", bbf) == "AAC"


def test_extend_multiple_successors():
    bbf = make_extension_bbf([
        "AAC", "ACT", "ACC"
    ])

    assert extend("AAC", bbf) == "AAC"


def test_extend_multiple_predecessors():
    bbf = make_extension_bbf([
        "AAC", "CAC", "ACT"
    ])

    assert extend("AAC", bbf) == "AAC"


def test_extend_self_loop():
    bbf = make_extension_bbf(["AAA"])

    assert extend("AAA", bbf) == "AAA"

# Algorithm 6: Initial cdBG Construction
def test_construct_kmer_counts(graph):
    reads = [["AACTG", "AACTG", "AACT"]]

    bbf = make_bbf(reads)

    insert_cdbg(reads, bbf, graph)

    assert graph.kmer_counts == {
        "AAC": 3,
        "ACT": 3,
        "CAG": 2
    }

def test_construct_empty_reads(graph):
    construct_graph([[]], graph)

    assert graph.U == []
    assert graph.M == {}
    assert graph.kmer_counts == {}


def test_construct_short_reads(graph):
    construct_graph([["A", "AC", ""]], graph)

    assert active_unitigs(graph) == []


def test_construct_single_occurrence(graph):
    construct_graph([["AAC"]], graph)

    assert active_unitigs(graph) == []


def test_construct_single_kmer(graph):
    construct_graph([["AAC", "AAC"]], graph)

    assert len(active_unitigs(graph)) == 1
    assert graph_kmers(graph) == {"AAC"}
    assert graph.kmer_counts == {"AAC": 2}


def test_construct_linear_unitig(graph):
    construct_graph([["AACTG", "AACTG"]], graph)

    assert len(active_unitigs(graph)) == 1
    assert active_unitigs(graph)[0] in [
        "AACTG", "CAGTT"
    ]

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG"
    }

    assert graph.kmer_counts == {
        "AAC": 2,
        "ACT": 2,
        "CAG": 2
    }


def test_construct_reverse_complements(graph):
    construct_graph([["AAC", "GTT"]], graph)

    assert len(active_unitigs(graph)) == 1
    assert graph_kmers(graph) == {"AAC"}
    assert graph.kmer_counts == {"AAC": 2}


def test_construct_disconnected_unitigs(graph):
    reads = [["AAC", "AAC", "CCC", "CCC"]]

    construct_graph(reads, graph)

    assert len(active_unitigs(graph)) == 2
    assert graph_kmers(graph) == {"AAC", "CCC"}

    assert graph.kmer_counts == {
        "AAC": 2,
        "CCC": 2
    }

def test_construct_reverse_complement_unitig(graph):
    reads = [["AACTG", "CAGTT"]]

    construct_graph(reads, graph)

    assert len(active_unitigs(graph)) == 1

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG"
    }

    assert graph.kmer_counts == {
        "AAC": 2,
        "ACT": 2,
        "CAG": 2
    }

# Algorithm 7: Removal of False Positives
def test_remove_false_positive_suffix(graph):
    insert_unitig(graph, "AACTG")

    graph.kmer_counts = {
        "AAC": 2,
        "ACT": 2,
        "CAG": 0
    }

    remove_fp(graph)

    remaining = [
        u for u in graph.U if u is not None
    ]

    assert remaining == ["AACT"]

def test_remove_fp_empty_graph(graph):
    remove_fp(graph)

    assert graph.U == []
    assert graph.M == {}


def test_remove_fp_no_false_positives(graph):
    setup_unitig_counters(graph, "AACTG", [2, 2, 2])

    remove_fp(graph)

    assert active_unitigs(graph) == ["AACTG"]


def test_remove_fp_prefix(graph):
    setup_unitig_counters(graph, "AACTG", [0, 2, 2])

    remove_fp(graph)

    assert graph_kmers(graph) == {"ACT", "CAG"}
    assert len(active_unitigs(graph)) == 1

    assert active_unitigs(graph)[0] in [
        "ACTG", "CAGT"
    ]


def test_remove_fp_internal(graph):
    setup_unitig_counters(graph, "AACTG", [2, 0, 2])

    remove_fp(graph)

    assert graph_kmers(graph) == {"AAC", "CAG"}
    assert len(active_unitigs(graph)) == 2


def test_remove_fp_all(graph):
    setup_unitig_counters(graph, "AACTG", [0, 0, 0])

    remove_fp(graph)

    assert active_unitigs(graph) == []
    assert graph.M == {}


def test_remove_fp_single_occurrence(graph):
    setup_unitig_counters(graph, "AACTG", [2, 1, 2])

    remove_fp(graph)

    assert graph_kmers(graph) == {"AAC", "CAG"}
    assert len(active_unitigs(graph)) == 2


def test_remove_fp_multiple(graph):
    setup_unitig_counters(graph, "AACTG", [0, 0, 2])

    remove_fp(graph)

    assert graph_kmers(graph) == {"CAG"}
    assert len(active_unitigs(graph)) == 1


def test_remove_fp_high_counts(graph):
    setup_unitig_counters(graph, "AACTG", [5, 10, 3])

    remove_fp(graph)

    assert active_unitigs(graph) == ["AACTG"]

def test_remove_fp_join_unitigs(graph):
    setup_unitig_counters(graph, "AAC", [2])
    setup_unitig_counters(graph, "ACTG", [2, 2])
    setup_unitig_counters(graph, "ACC", [0])

    remove_fp(graph)

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG"
    }

    assert len(active_unitigs(graph)) == 1

    assert active_unitigs(graph)[0] in [
        "AACTG", "CAGTT"
    ]

def test_remove_fp_minimizer_index(graph):
    setup_unitig_counters(graph, "AACTG", [2, 2, 0])

    remove_fp(graph)

    for positions in graph.M.values():
        for uid, pos in positions:
            assert graph.U[uid] is not None

            assert 0 <= pos <= len(graph.U[uid]) - graph.g

    assert find("CTG", graph) == (-1, -1)
    assert find("AAC", graph) != (-1, -1)
    assert find("ACT", graph) != (-1, -1)

def test_remove_fp_preserve_counters(graph):
    setup_unitig_counters(graph, "AACTG", [3, 5, 0])

    remove_fp(graph)

    assert graph.kmer_counts["AAC"] == 3
    assert graph.kmer_counts["ACT"] == 5

def test_remove_fp_twice(graph):
    setup_unitig_counters(graph, "AACTG", [2, 2, 0])

    remove_fp(graph)

    before = set(active_unitigs(graph))
    counts_before = graph.kmer_counts.copy()

    remove_fp(graph)

    assert set(active_unitigs(graph)) == before
    assert graph.kmer_counts == counts_before

# Algorithm 8: ccdBG Construction
def test_associate_colors_collision(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CCC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    def hash_zero(x):
        return 0

    associate_colors(
        color_graph,
        K,
        [hash_zero]
    )

    assert color_graph.H[0]("AAC") == 0
    assert color_graph.K["CCC"] == 1


def test_associate_colors_empty(color_graph):
    associate_colors(color_graph, K, [], 2)

    assert color_graph.O == []
    assert color_graph.H == []
    assert color_graph.K == {}


def test_associate_colors_single_unitig(graph):
    insert_unitig(graph, "AACTG")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(
        color_graph, K, [lambda x: 0], 2
    )

    assert len(color_graph.H) == 1
    assert color_graph.O[0] == [
        [0, 0],
        [0, 0],
        [0, 0]
    ]

    assert color_graph.K == {}


def test_associate_colors_collision(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CCC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    def hash_zero(x):
        return 0

    associate_colors(
        color_graph,
        K,
        [hash_zero],
        2
    )

    assert color_graph.H[0]("AAC") == 0
    assert color_graph.K["CCC"] == 1

    assert color_container_index(color_graph, 0) == 0
    assert color_container_index(color_graph, 1) == 1


def test_associate_colors_multiple_hashes(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CCC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(
        color_graph,
        K,
        [lambda x: 0, lambda x: 1],
        2
    )

    assert color_container_index(color_graph, 0) == 0
    assert color_container_index(color_graph, 1) == 1

    # no fallback needed
    assert color_graph.K == {}


def test_associate_colors_no_hashes(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CCC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    assert color_graph.K == {
        "AAC": 0,
        "CCC": 1
    }

    assert color_container_index(color_graph, 0) == 0
    assert color_container_index(color_graph, 1) == 1


def test_associate_colors_deleted_unitig(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CCC")

    graph.remove("AAC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(
        color_graph, K, [lambda x: 0], 2
    )

    assert color_container_index(color_graph, 0) is None
    assert color_container_index(color_graph, 1) == 0


def test_associate_colors_container_dimensions(graph):
    insert_unitig(graph, "AACTG")
    insert_unitig(graph, "CCC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(color_graph, K, [], 3)

    for uid, unitig in enumerate(color_graph.U):

        idx = color_container_index(color_graph, uid)

        container = color_graph.O[idx]

        # one row per k-mer
        assert len(container) == len(unitig) - K + 1

        # one column per dataset
        for row in container:
            assert len(row) == 3
            assert row == [0, 0, 0]


def test_associate_colors_independent_rows(graph):
    insert_unitig(graph, "AACTG")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    color_graph.O[0][0][0] = 1

    # changing one row should not change other rows
    assert color_graph.O[0] == [
        [1, 0],
        [0, 0],
        [0, 0]
    ]


def test_color_container_index_modulo(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CCC")

    color_graph = ccDBG(graph.k, graph.U, graph.M)

    associate_colors(
        color_graph, K, [lambda x: 101], 2
    )

    # 101 % 2 = 1
    assert color_container_index(color_graph, 0) == 1


def test_color_container_index_invalid(color_graph):
    assert color_container_index(color_graph, -1) is None
    assert color_container_index(color_graph, 0) is None


# Population of Color Containers

def test_populate_single_dataset():
    graph = cDBG(K)

    insert_unitig(graph, "AACTG")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 1)

    populate_color_containers(
        [["AACTG"]],
        K,
        color_graph
    )

    assert color_graph.O[0] == [
        [1],
        [1],
        [1]
    ]


def test_populate_multiple_datasets():
    graph = cDBG(K)

    insert_unitig(graph, "AACTG")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    reads = [
        ["AACTG"],
        ["ACTG"]
    ]

    populate_color_containers(
        reads, K, color_graph
    )

    assert color_graph.O[0] == [
        [1, 0],
        [1, 1],
        [1, 1]
    ]


def test_populate_reverse_complement():
    graph = cDBG(K)

    insert_unitig(graph, "AACTG")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    reads = [
        ["AACTG"],
        ["CAGTT"]
    ]

    populate_color_containers(
        reads, K, color_graph
    )

    assert color_graph.O[0] == [
        [1, 1],
        [1, 1],
        [1, 1]
    ]


def test_populate_missing_kmer():
    graph = cDBG(K)

    insert_unitig(graph, "AAC")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    populate_color_containers(
        [["AAC"], ["CCC"]],
        K,
        color_graph
    )

    assert color_graph.O[0] == [[1, 0]]


def test_populate_repeated_reads():
    graph = cDBG(K)

    insert_unitig(graph, "AAC")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 1)

    populate_color_containers(
        [["AAC", "AAC", "AAC"]],
        K,
        color_graph
    )

    # color represents presence, not occurrence count
    assert color_graph.O[0] == [[1]]


def test_populate_invalid_nucleotides():
    graph = cDBG(K)

    insert_unitig(graph, "AAC")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    populate_color_containers(
        [["AAC"], ["AAN"]],
        K,
        color_graph
    )

    assert color_graph.O[0] == [[1, 0]]


def test_populate_empty_dataset():
    graph = cDBG(K)

    insert_unitig(graph, "AAC")

    color_graph = ccDBG(K, graph.U, graph.M)

    associate_colors(color_graph, K, [], 2)

    populate_color_containers(
        [["AAC"], []],
        K,
        color_graph
    )

    assert color_graph.O[0] == [[1, 0]]


# Full Implementation

def test_build_ccdbg_empty():
    graph = make_ccdbg([])

    assert active_unitigs(graph) == []
    assert graph.M == {}
    assert graph.O == []


def test_build_ccdbg_short_reads():
    graph = make_ccdbg([
        ["A", "AC", ""]
    ])

    assert graph_kmers(graph) == set()


def test_build_ccdbg_singleton():
    graph = make_ccdbg([
        ["AAC"]
    ])

    assert graph_kmers(graph) == set()


def test_build_ccdbg_repeated_kmer():
    graph = make_ccdbg([
        ["AAC", "AAC"]
    ])

    assert graph_kmers(graph) == {"AAC"}
    assert get_kmer_colors(graph, "AAC") == {0}


def test_build_ccdbg_linear_unitig():
    graph = make_ccdbg([
        ["AACTG", "AACTG"]
    ])

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG"
    }

    assert len(active_unitigs(graph)) == 1

    for x in ["AAC", "ACT", "CTG"]:
        assert get_kmer_colors(graph, x) == {0}


def test_build_ccdbg_shared_kmer():
    graph = make_ccdbg([
        ["AAC"],
        ["AAC"]
    ])

    assert graph_kmers(graph) == {"AAC"}
    assert get_kmer_colors(graph, "AAC") == {0, 1}


def test_build_ccdbg_disconnected_unitigs():
    graph = make_ccdbg([
        ["AAC", "AAC"],
        ["CCC", "CCC"]
    ])

    assert graph_kmers(graph) == {"AAC", "CCC"}
    assert len(active_unitigs(graph)) == 2

    assert get_kmer_colors(graph, "AAC") == {0}
    assert get_kmer_colors(graph, "CCC") == {1}


def test_build_ccdbg_reverse_complement():
    graph = make_ccdbg([
        ["AACTG"],
        ["CAGTT"]
    ])

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG"
    }

    for x in ["AAC", "ACT", "CTG"]:
        assert get_kmer_colors(graph, x) == {0, 1}

        assert get_kmer_colors(
            graph,
            reverse_complement(x)
        ) == {0, 1}


def test_build_ccdbg_multiple_colors():
    graph = make_ccdbg([
        ["AACTG", "AACTG"],
        ["ACTGA", "ACTGA"]
    ])

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG", "TCA"
    }

    assert get_kmer_colors(graph, "AAC") == {0}
    assert get_kmer_colors(graph, "ACT") == {0, 1}
    assert get_kmer_colors(graph, "CTG") == {0, 1}
    assert get_kmer_colors(graph, "TGA") == {1}


def test_build_ccdbg_three_colors():
    graph = make_ccdbg([
        ["AAC"],
        ["AAC"],
        ["AAC"]
    ])

    assert get_kmer_colors(graph, "AAC") == {
        0, 1, 2
    }


def test_build_ccdbg_missing_query():
    graph = make_ccdbg([
        ["AAC", "AAC"]
    ])

    assert find_ccdbg("CCC", graph) == (-1, -1)
    assert get_kmer_colors(graph, "CCC") == set()


def test_build_ccdbg_invalid_query_length():
    graph = make_ccdbg([
        ["AAC", "AAC"]
    ])

    assert find_ccdbg("AA", graph) == (-1, -1)
    assert find_ccdbg("AACC", graph) == (-1, -1)


def test_build_ccdbg_unique_containers():
    graph = make_ccdbg([
        ["AAC", "AAC"],
        ["CCC", "CCC"]
    ])

    indices = []

    for uid, unitig in enumerate(graph.U):

        if unitig is None:
            continue

        idx = color_container_index(graph, uid)

        assert idx is not None
        assert 0 <= idx < len(graph.O)

        indices.append(idx)

    assert len(indices) == len(set(indices))


def test_build_ccdbg_ground_truth():

    reads = [
        ["AACTG", "AACTG", "AAC"],
        ["ACTGA", "ACTGA"],
        ["CCC", "CCC"]
    ]

    counts = Counter()
    expected_colors = {}

    # calculate expected results directly from input
    for color, dataset in enumerate(reads):

        for read in dataset:

            for x in iter_canonical_kmers(read, K):

                counts[x] += 1

                if x not in expected_colors:
                    expected_colors[x] = set()

                expected_colors[x].add(color)

    # only repeated k-mers should remain
    expected_kmers = {
        x for x, count in counts.items()
        if count >= 2
    }

    graph = make_ccdbg(reads)

    # verify k-mer membership
    assert graph_kmers(graph) == expected_kmers

    # verify color membership
    for x in expected_kmers:

        assert get_kmer_colors(
            graph, x
        ) == expected_colors[x]


############################################################

# Helper Functions:

def make_bbf(reads):
    return filter_reads(
        reads,
        K,
        NB_ELEMS,
        BITS_PER_ELEM,
        G
    )
@pytest.mark.parametrize("base, expected", [
    ("A", "T"),
    ("C", "G"),
    ("G", "C"),
    ("T", "A"),
])

def test_complement(base, expected):
    assert reverse_complement(base) == expected

@pytest.mark.parametrize("sequence, expected", [
    ("AAC", "GTT"),
    ("GTT", "AAC"),
    ("AACTG", "CAGTT"),
    ("ACGT", "ACGT"),
    ("CCC", "GGG"),
    ("AAA", "TTT"),
    ("", ""),
])

def test_reverse_complement(sequence, expected):
    assert reverse_complement(sequence) == expected

@pytest.mark.parametrize("sequence, expected", [
    ("AAC", "AAC"),
    ("GTT", "AAC"),
    ("CTG", "CAG"),
    ("CAG", "CAG"),
    ("GGG", "CCC"),
    ("TTT", "AAA"),
])

def test_canonical(sequence, expected):
    assert canonical(sequence) == expected

@pytest.mark.parametrize("sequence", [
    "AAC",
    "ACT",
    "CTG",
    "CCC",
    "AAA",
    "ACGT",
])

def test_canonical_reverse_complement(sequence):
    assert canonical(sequence) == canonical(
        reverse_complement(sequence)
    )

def make_extension_bbf(kmers):
    bbf = BBF.BlockedBloomFilter(
        G, NB_ELEMS, BITS_PER_ELEM
    )

    for x in kmers:
        insert(bbf, x)

    return bbf

def active_unitigs(graph):
    return [u for u in graph.U if u is not None]


def graph_kmers(graph):
    return {
        canonical(u[i:i + graph.k])
        for u in active_unitigs(graph)
        for i in range(len(u) - graph.k + 1)
    }


def construct_graph(reads, graph):
    bbf = make_bbf(reads)
    insert_cdbg(reads, bbf, graph)
    return graph

def setup_unitig_counters(graph, unitig, counts):
    insert_unitig(graph, unitig)

    for i, count in enumerate(counts):
        x = unitig[i:i + graph.k]

        for _ in range(count):
            graph.increment_counter(x)

def test_extendkmerDBG_unique_successor(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "ACTG")

    assert extendkmerDBG("AAC", graph) == "ACT"


def test_extendkmerDBG_no_successor(graph):
    insert_unitig(graph, "AAC")

    assert extendkmerDBG("AAC", graph) == ""


def test_extendkmerDBG_multiple_successors(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "ACTG")
    insert_unitig(graph, "ACC")

    assert extendkmerDBG("AAC", graph) == ""


def test_extendkmerDBG_multiple_predecessors(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "CAC")
    insert_unitig(graph, "ACT")

    assert extendkmerDBG("AAC", graph) == ""

def test_join_unitigs(graph):
    insert_unitig(graph, "AAC")
    insert_unitig(graph, "ACTG")

    # reverse complement of the removed branch ACC
    join("GGT", graph)

    assert len(active_unitigs(graph)) == 1

    assert active_unitigs(graph)[0] in [
        "AACTG", "CAGTT"
    ]

    assert graph_kmers(graph) == {
        "AAC", "ACT", "CAG"
    }

def make_ccdbg(reads):
    return build_ccDBG(
        reads,
        K,
        NB_ELEMS,
        BITS_PER_ELEM
    )


def get_kmer_colors(graph, x):

    pos, uid = find_ccdbg(x, graph)

    if pos == -1 or uid == -1:
        return set()

    idx = color_container_index(graph, uid)

    if idx is None:
        return set()

    return {
        color
        for color, value in enumerate(
            graph.O[idx][pos]
        )
        if value == 1
    }