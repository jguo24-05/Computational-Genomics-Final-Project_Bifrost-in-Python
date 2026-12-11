from bifrost import BBF, algos
from bifrost.kmer import canonical
from itertools import product
import random
import pytest

def generate_kmers(k: int, num_kmers: int):
    rng = random.Random(42)

    return [
        "".join(rng.choices("ACGT", k=k))
        for _ in range(num_kmers)
    ]


def dna_sequences(n: int):
    return [
        "".join(chars) 
        for chars in product("ACGT", repeat=n)
    ]

@pytest.mark.parametrize(
    "k,g,nb_elem,bits_per_elem",
    [
        (7, 5, 500, 16),
        (7, 5, 500, 32),
        (7, 5, 1000, 16),
        (7, 5, 1000, 32)
    ]
)

def test_false_positive_rate(k, g, nb_elem, bits_per_elem):
    bbf = BBF.BlockedBloomFilter(g=g, nb_elem=nb_elem, bits_per_elem=bits_per_elem)
    kmers = generate_kmers(k, nb_elem)
    inserted = {
        canonical(x) for x in kmers
    }
    for kmer in inserted:
        algos.insert(bbf, kmer)

    # bloom filters should not produce false negatives
    for kmer in inserted:
        assert BBF.may_contain(bbf, kmer)

    # find canonical k-mers that were not inserted
    all_kmers = {
        canonical(x) for x in dna_sequences(k)
    }

    absent_kmers = all_kmers - inserted

    fp_counter = 0

    for sequence in absent_kmers:

        if BBF.may_contain(bbf, sequence):
            fp_counter += 1

    fp_rate = fp_counter / len(absent_kmers)

    print(
        f"\nk={k}, g={g}, "
        f"nb_elem={nb_elem}, "
        f"bits_per_elem={bits_per_elem}, "
        f"false_positive_rate={fp_rate:.6f}"
    )

    # conservative upper bound for these configurations
    assert fp_rate < 0.05

