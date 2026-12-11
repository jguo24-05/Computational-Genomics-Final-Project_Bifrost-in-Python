## Computational Genomics Final Project

### Repository Structure

- `bifrost/` — Python implementation of the Bifrost algorithms and associated data structures.
- `naive/` — Naive implementation of the Colored-Compacted de Bruijn Graph (ccDBG).
- `tests/` — Unit tests for both implementations.
- `data/` — Bacterial reference genomes in FASTA format.
- `benchmarks/` — Dataset preparation, performance evaluation, and plotting scripts.
- `benchmarks/results/ccdbg/` — Benchmarking results and generated figures.

### Reproduce Results

All commands should be run from the root directory of the repository.

Install the dependencies required for testing and plotting:

```bash
pip install pytest pandas matplotlib
```

#### Tests

##### Naive Implementation Tests

```bash
python -m pytest tests/test_naive_ccdbg.py -v
```

##### Bifrost Implementation Tests

```bash
python -m pytest tests/test_algorithms.py tests/test_bbf.py -v
```

##### All Tests

```bash
python -m pytest tests/ -v
```

A total of 160 unit tests were conducted to evaluate graph
construction, individual algorithms, Blocked Bloom Filters,
k-mer preservation, and color associations.

#### Colored-Compacted de Bruijn Graph Implementation

The Python implementation follows the eight algorithms described
in the Bifrost paper to construct a compacted de Bruijn Graph,
a minimizer-based hash index, and associated color containers.

#### Performance Benchmarking

The benchmarking script compares the naive and Python Bifrost
implementations based on:

- Graph construction time
- Peak and retained memory allocation
- Canonical k-mer preservation and graph correctness
- K-mer membership and color query latency
- Query throughput and accuracy

Sequencing reads were simulated from the Salmonella Enteritidis
and Salmonella Typhimurium reference genomes located in `data/`.

The experimental parameters were:

| Parameter | Value |
|---|---|
| K-mer length | 31 |
| Minimizer length | 23 |
| Read length | 100 bp |
| Coverage | 10x |
| Number of colors | 2 |
| Reference size per genome | 1,000–500,000 bp |
| Total input bases | 20,000–10,000,000 bp |
| Repetitions | 5 |
| Queries per category | 10,000 |

To reproduce the benchmarking experiments:

```bash
python -u -m benchmarks.benchmark \
    --dataset reads \
    --sizes 1000 5000 10000 50000 250000 500000 \
    --repetitions 5 \
    --queries 10000
```

For a smaller and faster benchmarking experiment:

```bash
python -m benchmarks.benchmark \
    --sizes 1000 \
    --repetitions 2 \
    --queries 1000
```

Note that the larger benchmarking experiments may take several
hours to complete, for our team testing 250,000 and 500,000 bp 
took ~ 3 hours. Results are appended to the existing CSVfiles 
in `benchmarks/results/ccdbg/`.

#### Results and Visualization

The benchmarking results are stored in the following files:

- `construction.csv`
- `memory.csv`
- `correctness.csv`
- `queries.csv`
- `colors.csv`

To regenerate the figures from the existing results without
rerunning the benchmarking experiments:

```bash
python -m benchmarks.plot_results
```

The generated figures are stored in
`benchmarks/results/ccdbg/figures/`.

#### Interpretation of Results

Both implementations use a k-mer length of 31. However, the
naive implementation retains all canonical k-mers, whereas
the Bifrost implementation removes singleton k-mers.
This difference is accounted for in the correctness evaluation.

Memory allocation is measured using Python's `tracemalloc`.
The performance comparison is between the two Python
implementations naive and Python based implementation of Bifrost.
