from .construct import BlockedBloomFilter, fpp
from .insert import insert
from .may_contain import may_contain
from .filter import filter_reads
from ..utils.kmer import (canonical, reverse_complement, encode_2bit, mix64,
                   iter_canonical_kmers, minimizer_positions, kmer_hashes,
                   load_sequences, simulate_reads)

# so both work for insert(bbf, x)  and  bbf.insert(x)
BlockedBloomFilter.insert = insert
BlockedBloomFilter.may_contain = may_contain