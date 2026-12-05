from .construct import BlockedBloomFilter
from .insert import insert
from .may_contain import may_contain
from ..utils.kmer import MINIMIZER_LEN, iter_canonical_kmers

# algorithm 1: construct blocked bloom filters
# bbf1 gets every k-mer seem more than or equal to once
# bbf2 gets every k-mer seen more than or equal to twice
# nb_elem is the estimated number of distinct k-mers
# this returns bbf2 and discards bbf1
def filter_reads(reads, k, nb_elems, bits_per_elem, g = MINIMIZER_LEN):
    bbf1 = BlockedBloomFilter(nb_elems, bits_per_elem, g)
    bbf2 = BlockedBloomFilter(nb_elems, bits_per_elem, g)

    for r in reads:
        for x in iter_canonical_kmers(r, k):
            b = may_contain(bbf1, x)
            if b:
                insert(bbf2, x)
            else:
                insert(bbf1, x)
    return bbf2