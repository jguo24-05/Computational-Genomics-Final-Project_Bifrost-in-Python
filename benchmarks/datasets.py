import random
import re
from pathlib import Path

from bifrost.kmer import load_sequences, simulate_reads

DATA_DIR = Path(__file__).resolve().parent.parent / "data"

GENOME_FILES = {
    "enteritidis": DATA_DIR / "refseq_enteritidis.fna",
    "typhimurium": DATA_DIR / "refseq_typhimurium.fna"
}

# generates two identical sequences -> helpful since naive
# implementation doesn't remove k-mers that occur fewer than twice
def generate_sequences(length, num_samples=2, seed=42):
    rng = random.Random(seed)
    reference = "".join(
        rng.choices("ACGT", k=length)
    )

    sequences = {}

    for i in range(num_samples):
        sequences[f'sample{i + 1}'] = reference
    
    return sequences

# each nucleotide have a 1% probability of being subsituted
def generate_mutated_sequences(
    length,
    num_samples=2,
    mutation_rate=0.01,
    seed=42
):
    rng = random.Random(seed)

    reference = "".join(
        rng.choices("ACGT", k=length)
    )

    sequences = {"sample1": reference}

    for i in range(1, num_samples):
        sequence = list(reference)

        for j in range(len(sequence)):
            if rng.random() < mutation_rate:
                alternatives = [
                    base for base in "ACGT"
                    if base != sequence[j]
                ]

                sequence[j] = rng.choice(alternatives)

        sequences[f"sample{i + 1}"] = "".join(sequence)

    return sequences

# load real fna genomic sequences into naive and bifrost
# this uses kmer.py load_sequences
def load_real_sequences(max_bases=None):
    sequences = {}

    for sample, path in GENOME_FILES.items():
        records = load_sequences(
            path,
            max_bases=max_bases
        )

        for i, sequence in enumerate(records):
            sequences[f"{sample}_{i}"] = sequence

    return sequences

# load real reads from fna genomic sequences
# uses kmer.py load_sequences and simulate_reads
def load_real_reads(
    max_bases=None,
    read_len=100,
    coverage=10,
    seed=42
):
    sequences = {}

    for sample, path in GENOME_FILES.items():
        records = load_sequences(
            path,
            max_bases=max_bases
        )

        reads = simulate_reads(
            records,
            read_len=read_len,
            coverage=coverage,
            seed=seed
        )

        for i, read in enumerate(reads):
            sequences[f"{sample}_read_{i}"] = read

    return sequences

def load_grouped_real_reads(
    max_bases=None,
    read_len=100,
    coverage=10,
    seed=42
):
    samples = {}

    for i, (sample, path) in enumerate(GENOME_FILES.items()):

        sequences = load_sequences(
            path,
            max_bases=max_bases
        )

        reads = simulate_reads(
            sequences,
            read_len=read_len,
            coverage=coverage,
            seed=seed + i
        )

        # remove ambiguous nucleotide regions
        samples[sample] = [
            part
            for read in reads
            for part in re.split(r"[^ACGT]+", read.upper())
            if part
        ]

    return samples

