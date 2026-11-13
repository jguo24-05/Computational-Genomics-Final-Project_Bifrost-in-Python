import math
import random

BBF_NB_BITS_BLOCK = 2048
BBF_MASK_BITS_BLOCK = 2047
BBF_NB_ELEM_BLOCK = 32
BBF_OVERLOAD_RATIO = 0.55

class BlockedBloomFilter:

    class BBFblock:
        def __init__(self):
            self.block = [0] * BBF_NB_ELEM_BLOCK
            self.bits_occupancy = 0

        def clear(self):
            self.bits_occupancy = 0
            for i in range(BBF_NB_ELEM_BLOCK):
                self.block[i] = 0

        def insert(self, x, hash_values):
            for i in range(len(hash_values)):
                # TODO: do bit insertion logic here
                return

    def __init__(self, nb_elem, bits_per_elem):
        self.blocks = 0
        self.k = 0
        self.seed1 = 0
        self.seed2 = 0
        self.nb_bits_per_elem = 0
        self.table = None

        if (nb_elem != 0) and (bits_per_elem != 0):
            self.blocks = (bits_per_elem * nb_elem + BBF_MASK_BITS_BLOCK) // BBF_NB_BITS_BLOCK
            self.k = int(bits_per_elem * math.log(2))
            self.nb_bits_per_elem = bits_per_elem

            #fpp is a function imported from somewhere idk i'll find it later
            if (fpp(bits_per_elem, self.k) >= fpp(bits_per_elem, self.k + 1)):
                self.k += 1
                
            self.seed1 = random.getrandbits(64)
            self.seed2 = random.getrandbits(64)

            self.init_arrays()
    
    def init_arrays(self):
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