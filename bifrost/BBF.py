import math
import random

from .kmer import (MASK64, MINIMIZER_LEN, canonical, kmer_hashes, mix64)

BBF_NB_BITS_BLOCK = 2048
BBF_MASK_BITS_BLOCK = 2047
BBF_NB_ELEM_BLOCK = 32
BBF_OVERLOAD_RATIO = 0.55    # not used yet (only needed for Bifrost's overflow chain)

class BlockedBloomFilter:

    class BBFblock:
        def __init__(self):
            self.block = [0] * BBF_NB_ELEM_BLOCK
            self.bits_occupancy = 0
        
        def may_contain(self, kmh, step, k):
            h = kmh
            for _ in range(k):
                pos = h & BBF_MASK_BITS_BLOCK
                if not (self.block[pos >> 6] >> (pos & 63)) & 1:
                    return False              # any missing bit -> definitely absent
                h = (h + step) & MASK64 
            return True 

        def clear(self):
            self.bits_occupancy = 0
            for i in range(BBF_NB_ELEM_BLOCK):
                self.block[i] = 0

        def insert(self, kmh, step, k):
            h = kmh
            for _ in range(k):
                pos = h & BBF_MASK_BITS_BLOCK
                w, m = pos >> 6, 1 << (pos & 63)
                if not (self.block[w] & m):
                    self.block[w] |= m
                    self.bits_occupancy += 1         # count only newly set bits
                h = (h + step) & MASK64

    def __init__(self, g, nb_elem, bits_per_elem):
        self.blocks = 0
        self.k = 0                # number of bits set per k-mer (not k-mer length)
        self.g = g                # minimizer length
        self.seed1 = 0
        self.seed2 = 0
        self.nb_bits_per_elem = 0
        self.table = None

        if (nb_elem != 0) and (bits_per_elem != 0):
            self.blocks = (bits_per_elem * nb_elem + BBF_MASK_BITS_BLOCK) // BBF_NB_BITS_BLOCK
            self.k = int(bits_per_elem * math.log(2))
            self.nb_bits_per_elem = bits_per_elem

            #fpp is a function defined at the bottom of this file
            if (fpp(bits_per_elem, self.k) >= fpp(bits_per_elem, self.k + 1)):
                self.k += 1
                
            self.seed1 = random.getrandbits(64)
            self.seed2 = random.getrandbits(64)

            self.table = [self.BBFblock() for _ in range(self.blocks)]
    
    def clear(self):
        self.blocks = 0
        self.k = 0
        self.seed1 = 0
        self.seed2 = 0
        self.nb_bits_per_elem = 0
        self.table = None

    def reset(self):
        if self.table is not None:
            for i in self.table:
                i.clear()
    
    # everything that insert() and may_contain() need to know about a k-mer x
    # kmh is the hask of the canonical k-mer, the first bit to test/set
    # step is the distance between th ek probe bits (kept odd so the k bits are all different)
    # b1, b2 are the two canidate blocaks, chosen from the hash of the minimizer (y)
    def get_hash_values(self, x):
        kmh, minh = kmer_hashes(canonical(x), self.g)
        step = mix64(kmh, self.seed2) | 1
        if (self.table is not None):
            b1 = self.table[minh % self.blocks]
            b2 = self.table[((minh + mix64(minh, self.seed2)) & MASK64) % self.blocks]
            return kmh, step, b1, b2
        return None

# fpp computes the standard false positive rate 
def fpp(bits_per_elem: int, k: int) -> float:
    return (1.0 - math.exp(-k / bits_per_elem)) ** k

# may_contain(x, BBF) -> false means definitely absent 
# and true means present (or could be a false positive)
def may_contain(bbf, x):
        if bbf.table is None:
             return False
        kmh, step, b1, b2 = bbf.get_hash_values(x)
        # insert() may have used either block so both need to be checked
        return b1.may_contain(kmh, step, bbf.k) or b2.may_contain(kmh, step, bbf.k)