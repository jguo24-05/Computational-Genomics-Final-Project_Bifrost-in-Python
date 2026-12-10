import time
import random
import gc
import statistics
import tracemalloc
from collections import Counter

from bifrost.kmer import (
    iter_canonical_kmers, 
    canonical, 
    gmer_hash
)

from naive.graphs import ColoredCompactedDBG

from bifrost.cDBG import cDBG
from bifrost.algos import (
    filter_reads,
    insert_cdbg,
    remove_fp,
    find
)

from benchmarks.datasets import (
    generate_sequences,
    generate_mutated_sequences,
    load_real_sequences,
    load_real_reads,
)

# allows for main to have ease of access to 
# various datasets for testing
def select_dataset(dataset, size):
    if dataset == "synthetic":
        return generate_sequences(size)

    elif dataset == "mutated":
        return generate_mutated_sequences(size)

    elif dataset == "real":
        return load_real_sequences(size)

    elif dataset == "reads":
        return load_real_reads(
            max_bases=size,
            read_len=100,
            coverage=10,
            seed=42
        )

    else:
        raise ValueError("Unknown dataset")

def build_naive(sequences, k):
    graph = ColoredCompactedDBG(k, sequences)

    return graph

def build_bifrost(sequences, k, g):
    reads = list(sequences.values())

    nb_elems = sum(
        max(0, len(read) - k + 1)
        for read in reads
    )

    bits_per_elem = 16

    # algo 1 - construct blocked bloom filters
    bbf = filter_reads(
        reads, 
        k, 
        nb_elems,
        bits_per_elem, 
        g
    )

    # algo 6 - construct compacted de bruijn graph
    graph = cDBG(k, g)
    insert_cdbg(reads, bbf, graph)

    # algo 7 - remove false positives from cdbg
    remove_fp(graph)

    return graph

def get_naive_kmers(graph):
    return {
        canonical(x)
        for x in graph.kmer_index
    }


def get_bifrost_kmers(graph):
    kmers = set()

    for unitig in graph.U:
        if unitig is None:
            continue

        for i in range(len(unitig) - graph.k + 1):
            x = unitig[i:i + graph.k]
            kmers.add(canonical(x))

    return kmers

def compare_graphs(
    naive_graph,
    bifrost_graph,
    sequences,
    k
):
    counts = expected_kmer_counts(sequences, k)

    # naive retains all valid k-mers
    expected_naive = set(counts)

    # bifrost retains repeated k-mers (bbf2)
    expected_bifrost = {
        x for x, count in counts.items()
        if count >= 2
    }

    naive_kmers = get_naive_kmers(naive_graph)
    bifrost_kmers = get_bifrost_kmers(bifrost_graph)

    print("\nInput statistics:")
    print("Distinct canonical k-mers:", len(counts))
    print("Singleton k-mers:",
          sum(count == 1 for count in counts.values()))
    print("Repeated k-mers:", len(expected_bifrost))

    print("\nNaive graph:")
    print("Expected k-mers:", len(expected_naive))
    print("Actual k-mers:", len(naive_kmers))
    print("Missing:", len(expected_naive - naive_kmers))
    print("Extra:", len(naive_kmers - expected_naive))
    print("Correct:", naive_kmers == expected_naive)

    print("\nBifrost graph:")
    print("Expected k-mers:", len(expected_bifrost))
    print("Actual k-mers:", len(bifrost_kmers))
    print("Missing:", len(expected_bifrost - bifrost_kmers))
    print("Extra:", len(bifrost_kmers - expected_bifrost))
    print("Correct:", bifrost_kmers == expected_bifrost)

    print("\nGraph structure:")
    print("Naive unitigs:", len(naive_graph.unitigs))
    print("Bifrost unitigs:",
          sum(u is not None for u in bifrost_graph.U))
    
def expected_kmer_counts(sequences, k):
    counts = Counter()

    for sequence in sequences.values():
        counts.update(
            iter_canonical_kmers(sequence, k)
        )

    return counts

# timing comparisons between the implementation of build for
# both naive and bifrost
def benchmark_construction(builder, repetitions=5):
    times = []

    for _ in range(repetitions):
        gmer_hash.cache_clear()
        gc.collect()
        start = time.perf_counter()
        graph = builder()             # either naive or bifrost
        end = time.perf_counter()
        times.append(end - start)
        del graph                     # start again

    return {
        "mean": statistics.mean(times),
        "median": statistics.median(times),
        "std": statistics.stdev(times),
        "min": min(times),
        "max": max(times)
    }

def benchmark_memory(builder, repetitions=5):
    retained_memory = []
    peak_memory = []
    post_cache_memory = []

    for _ in range(repetitions):
        gmer_hash.cache_clear()
        gc.collect()

        tracemalloc.start()

        try:
            graph = builder()

            current, peak = tracemalloc.get_traced_memory()

            gmer_hash.cache_clear()
            gc.collect()

            post_cache, _ = tracemalloc.get_traced_memory()

        finally:
            tracemalloc.stop()

        retained_memory.append(current / (1024 ** 2))
        peak_memory.append(peak / (1024 ** 2))
        post_cache_memory.append(
            post_cache / (1024 ** 2)
        )

        del graph

    return {
        "mean_retained_mib":
            statistics.mean(retained_memory),

        "median_retained_mib":
            statistics.median(retained_memory),

        "mean_peak_mib":
            statistics.mean(peak_memory),

        "median_peak_mib":
            statistics.median(peak_memory),

        "std_peak_mib":
            statistics.stdev(peak_memory),

        "median_post_cache_mib":
            statistics.median(post_cache_memory)
    }

# overall performance testing logic
def main():
    random.seed(42)

    k = 31
    g = 23

    dataset = "reads"
    sizes = [1000, 5000, 10000]

    for size in sizes:
        sequences = select_dataset(dataset, size)

        print(f"\nDataset: {dataset}")
        print(f"Reference length: {size} bp")
        print(f"\nReference length: {size} bp per genome")
        print("Number of input sequences:", len(sequences))
        print("Total input bases:",
            sum(len(s) for s in sequences.values()))

        # construction time
        naive_time = benchmark_construction(
            lambda: build_naive(sequences, k)
        )

        bifrost_time = benchmark_construction(
            lambda: build_bifrost(sequences, k, g)
        )

        print("\nConstruction time:")
        print("Naive:", naive_time)
        print("Bifrost:", bifrost_time)

        # memory allocation
        naive_memory = benchmark_memory(
            lambda: build_naive(sequences, k)
        )

        bifrost_memory = benchmark_memory(
            lambda: build_bifrost(sequences, k, g)
        )

        print("\nMemory allocation:")
        print("Naive:", naive_memory)
        print("Bifrost:", bifrost_memory)

        # graph correctness
        naive_graph = build_naive(sequences, k)
        bifrost_graph = build_bifrost(sequences, k, g)

        print("\nGraph comparison:")

        compare_graphs(
            naive_graph,
            bifrost_graph,
            sequences,
            k
        )

        del naive_graph
        del bifrost_graph


if __name__ == "__main__":
    main()