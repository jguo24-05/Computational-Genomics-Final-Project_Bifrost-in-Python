def insert(self, x):
    y = getMinimizer(x)
    blocks = self.num_blocks
    block1 = self.h1(y) % blocks 
    block2 = self.h2(y) % blocks 
    if (block2 < block1):
        tmp = block1 
        block1 = block2
        block2 = tmp 
    # TODO: add locking mechanism with threads 
    blocks = self.blocks
    if not self.may_contain(x, blocks[block1]):
        if not self.may_contain(x, blocks[block2]):
            w1 = blocks[block1].bits_occupancy 
            w2 = blocks[block2].bits_occupancy
            hash_values = self.get_hash_values()    # TODO: figure this out
            if (w1 < w2):
                blocks[block1].insert(x, hash_values)
            else: 
                blocks[block2].insert(x, hash_values)

def getMinimizer(x):
    # TODO: implement
    return ""
