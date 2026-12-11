import time
import random
import gc
import statistics
import tracemalloc
import argparse
import csv

from collections import Counter
from pathlib import Path

from bifrost.algos import (
    build_ccDBG,
    find_ccdbg,
    color_container_index
)

from bifrost.kmer import (
    iter_canonical_kmers,
    reverse_complement,
    canonical,
    gmer_hash
)

from naive.graphs import ColoredCompactedDBG

from benchmarks.datasets import (
    generate_sequences,
    generate_mutated_sequences,
    load_real_sequences,
    load_grouped_real_reads
)

RESULTS_DIR = Path(__file__).resolve().parent / "results" / "ccdbg"

# allows for main to have ease of access to 
# various datasets for testing
def select_dataset(dataset, size):
    if dataset == "synthetic":
        samples = generate_sequences(size)

    elif dataset == "mutated":
        samples = generate_mutated_sequences(size)

    elif dataset == "real":
        samples = load_real_sequences(size)

    elif dataset == "reads":
        samples = load_grouped_real_reads(
            max_bases=size,
            read_len=100,
            coverage=10,
            seed=42
        )

    else:
        raise ValueError("Unknown dataset")
    
    return {
        i: [reads] if isinstance(reads, str) else reads
        for i, reads in enumerate(samples.values())
    }

def build_naive(sequences, k):
    graph = ColoredCompactedDBG(k, sequences)

    return graph

def build_bifrost(samples, k):

    reads = list(samples.values())

    nb_elems = sum(
        max(0, len(read) - k + 1)
        for dataset in reads
        for read in dataset
    )

    bits_per_elem = 16

    return build_ccDBG(
        reads,
        k,
        nb_elems,
        bits_per_elem
    )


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

def verify_graph(graph, implementation, counts):

    if implementation == "naive":
        expected = set(counts)
        actual = get_naive_kmers(graph)
        num_unitigs = len(graph.unitigs)

    elif implementation == "bifrost":
        expected = {
            x for x, count in counts.items()
            if count >= 2
        }
        actual = get_bifrost_kmers(graph)
        num_unitigs = sum(
            u is not None for u in graph.U
        )

    else:
        raise ValueError("Unknown implementation")

    return {
        "expected_kmers": len(expected),
        "actual_kmers": len(actual),
        "missing_kmers": len(expected - actual),
        "extra_kmers": len(actual - expected),
        "correct": actual == expected,
        "num_unitigs": num_unitigs
    }
    
def expected_kmer_counts(samples, k):
    counts = Counter()

    for reads in samples.values():
        for read in reads:
            counts.update(
                iter_canonical_kmers(read, k)
            )

    return counts

def expected_kmer_colors(samples, k):

    colors = {}
    for sample_id, reads in samples.items():
        for read in reads:
            for x in iter_canonical_kmers(read, k):
                if x not in colors:
                    colors[x] = set()
                colors[x].add(sample_id)

    return colors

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

def query_naive(graph, x):
    return (
        x in graph.kmer_index
        or reverse_complement(x) in graph.kmer_index
    )

def query_naive_colors(graph, x):

    colors = graph.get_colors(x)
    colors.update(
        graph.get_colors(reverse_complement(x))
    )
    return colors

def query_bifrost(graph, x):
    return find_ccdbg(x, graph) != (-1, -1)

def query_bifrost_colors(graph, x):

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

def generate_queries(sequences, k, n=10000, seed=42):
    rng = random.Random(seed)

    counts = expected_kmer_counts(sequences, k)

    repeated = sorted(
        x for x, count in counts.items()
        if count >= 2
    )

    singletons = sorted(
        x for x, count in counts.items()
        if count == 1
    )

    # Existing k-mers
    positive = (
        rng.choices(repeated, k=n)
        if repeated else []
    )

    # Reverse complements of existing k-mers
    reverse = [
        reverse_complement(x)
        for x in positive
    ]

    # Nonexistent k-mers
    negative = []

    while len(negative) < n:
        x = "".join(rng.choices("ACGT", k=k))

        if canonical(x) not in counts:
            negative.append(x)

    # K-mers that occur only once
    singleton_queries = (
        rng.choices(singletons, k=n)
        if singletons else []
    )

    return {
        "positive": positive,
        "reverse_complement": reverse,
        "negative": negative,
        "singleton": singleton_queries
    }

def benchmark_queries(
    graph,
    query_function,
    queries,
    expected,
    repetitions=5,
    warm_cache=False
):
    if not queries:
        return None

    times = []
    accuracies = []

    for _ in range(repetitions):
        gmer_hash.cache_clear()
        gc.collect()

        # populate cache before timing if requested
        if warm_cache:
            for x in queries:
                query_function(graph, x)

        start = time.perf_counter()

        results = [
            query_function(graph, x)
            for x in queries
        ]

        end = time.perf_counter()

        times.append(end - start)

        # check correctness outside timed section
        correct = sum(
            result == expected
            for result in results
        )

        accuracies.append(
            correct / len(queries)
        )

    median_time = statistics.median(times)

    return {
        "num_queries": len(queries),
        "mean_seconds": statistics.mean(times),
        "median_seconds": median_time,
        "std_seconds": statistics.stdev(times),
        "min_seconds": min(times),
        "max_seconds": max(times),

        "latency_us":
            median_time / len(queries) * 1e6,

        "queries_per_second":
            len(queries) / median_time,

        "accuracy":
            statistics.mean(accuracies)
    }

def benchmark_color_queries(
    graph,
    query_function,
    queries,
    expected_colors,
    repetitions=5
):
    if not queries:
        return None
    times = []
    accuracies = []
    expected = [
        expected_colors.get(canonical(x), set())
        for x in queries
    ]

    for _ in range(repetitions):
        gmer_hash.cache_clear()
        gc.collect()
        start = time.perf_counter()
        results = [
            query_function(graph, x)
            for x in queries
        ]
        end = time.perf_counter()
        times.append(end - start)
        correct = sum(
            actual == truth
            for actual, truth in zip(results, expected)
        )
        accuracies.append(
            correct / len(queries)
        )

    median_time = statistics.median(times)

    return {
        "num_queries": len(queries),
        "mean_seconds":
            statistics.mean(times),
        "median_seconds":
            median_time,
        "std_seconds":
            statistics.stdev(times),
        "latency_us":
            median_time / len(queries) * 1e6,
        "queries_per_second":
            len(queries) / median_time,
        "accuracy":
            statistics.mean(accuracies)
    }

# csv result saving
def save_result(filename, result):
    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    path = RESULTS_DIR / filename
    write_header = (
        not path.exists()
        or path.stat().st_size == 0
    )
    with path.open("a", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(result.keys())
        )
        if write_header:
            writer.writeheader()
        writer.writerow(result)

def get_args():

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--dataset",
        choices=["synthetic", "mutated", "real", "reads"],
        default="reads"
    )
    parser.add_argument(
        "--sizes",
        nargs="+",
        type=int,
        default=[1000, 5000, 10000]
    )
    parser.add_argument(
        "--repetitions",
        type=int,
        default=5
    )
    parser.add_argument(
        "--queries",
        type=int,
        default=10000
    )
    parser.add_argument(
        "--implementation",
        choices=["naive", "bifrost", "both"],
        default="both"
    )

    args = parser.parse_args()
    if args.repetitions < 2:
        parser.error("Use at least two repetitions")
    if args.queries < 1:
        parser.error("Use at least one query")
    if any(size < 31 for size in args.sizes):
        parser.error("Reference sizes must be at least 31")

    return args

# overall performance testing logic
def main():
    args = get_args()
    random.seed(42)
    k = 31

    for size in args.sizes:
        samples = select_dataset(args.dataset, size)
        num_reads = sum(
            len(reads)
            for reads in samples.values()
        )
        total_bases = sum(
            len(read)
            for reads in samples.values()
            for read in reads
        )

        print("\n" + "=" * 60)

        print("Dataset:", args.dataset)
        print("Reference size:", size, "bp")
        print("Number of colors:", len(samples))
        print("Number of reads:", num_reads)
        print("Total input bases:", total_bases)

        # ground truth
        counts = expected_kmer_counts(samples, k)
        expected_colors = expected_kmer_colors(samples, k)
        queries = generate_queries(samples, k, n=args.queries)
        num_singletons = sum(
            count == 1
            for count in counts.values()
        )

        print("\nInput statistics:")
        print("Distinct canonical k-mers:", len(counts))
        print("Singleton k-mers:", num_singletons)
        print("Repeated k-mers:", len(counts) - num_singletons)

        metadata = {
            "dataset": args.dataset,
            "reference_size": size,
            "total_bases": total_bases,
            "num_reads": num_reads,
            "num_colors": len(samples),
            "k": k,
            "repetitions": args.repetitions
        }

        implementations = [
            (
                "naive",
                lambda: build_naive(samples, k),
                query_naive,
                query_naive_colors
            ),
            (
                "bifrost",
                lambda: build_bifrost(samples, k),
                query_bifrost,
                query_bifrost_colors
            )
        ]

        for name, builder, query_fn, color_fn in implementations:
            if args.implementation not in ("both", name):
                continue

            print("\n" + "-" * 60)
            print("Implementation:", name)

            info = {**metadata, "implementation": name}

            # construction
            construction = benchmark_construction(builder, repetitions=args.repetitions)

            print("\nConstruction:", construction)
            save_result("construction.csv",{**info, **construction})

            # memory allocation
            memory = benchmark_memory(builder, repetitions=args.repetitions)

            print("\nMemory:", memory)
            save_result("memory.csv", {**info, **memory})

            # graph correctness
            graph = builder()
            correctness = verify_graph(graph, name, counts)
            print("\nCorrectness:", correctness)
            save_result("correctness.csv", {**info, **correctness})

            if not correctness["correct"]:
                raise RuntimeError(
                    f"{name} graph correctness failed"
                )

            # membership queries
            for query_type, query_set in queries.items():
                if not query_set:
                    continue
                if name == "naive":
                    expected = query_type != "negative"
                else:
                    expected = query_type not in {
                        "negative",
                        "singleton"
                    }

                result = benchmark_queries(
                    graph,
                    query_fn,
                    query_set,
                    expected,
                    repetitions=args.repetitions
                )

                print(f"\nMembership query: {query_type}", result)
                save_result("queries.csv", {**info, "query_type": query_type, **result})

            # color queries
            # singleton queries are excluded because
            # bifrost intentionally removes singletons.
            for query_type in [
                "positive",
                "reverse_complement",
                "negative"
            ]:
                result = benchmark_color_queries(
                    graph,
                    color_fn,
                    queries[query_type],
                    expected_colors,
                    repetitions=args.repetitions
                )
                if result is None:
                    continue
                print(f"\nColor query: {query_type}", result)
                save_result("colors.csv",{**info, "query_type": query_type, **result})

            # release graph before next implementation
            del graph

            gmer_hash.cache_clear()
            gc.collect()

if __name__ == "__main__":
    main()