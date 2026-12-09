from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bifrost import BBF, algos
from itertools import product
import random

def generate_kmers(k: int, num_kmers: int):
    kmers = []
    for i in range(num_kmers):
        kmer = ''
        for j in range(k):
            c = random.randint(1, 4)
            if (c == 1):
                kmer += 'A'
            elif (c == 2):
                kmer += 'C'
            elif (c == 3):
                kmer += 'G'
            else:
                kmer += 'T'
        kmers.append(kmer)
    return kmers

def dna_sequences(n: int):
    return ["".join(chars) for chars in product("ACGT", repeat=n)]

def test_false_positive_rate(k, g, nb_elem, bits_per_elem):
    bbf = BBF.BlockedBloomFilter(g=g, nb_elem=nb_elem, bits_per_elem=bits_per_elem)
    kmers = generate_kmers(k, nb_elem)
    for kmer in kmers:
        algos.insert(bbf, kmer)

    all_kmers = dna_sequences(k)
    fp_counter = 0
    for sequence in all_kmers:
        if (BBF.may_contain(bbf, sequence) and sequence not in kmers):
            fp_counter += 1

    return fp_counter / len(all_kmers)

