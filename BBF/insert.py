# algorithm 2: insert k-mer x into the BBF
# this returns true if x was added and false if it was (probably) there already
def insert(bbf, x):
    if bbf.table is None:
        return False
    kmh, step, b1, b2 = bbf.get_hash_values(x)

    if b1.may_contain(kmh, step, bbf.k):
        return False
    if b2.may_contain(kmh, step, bbf.k):
        return False

    w1 = b1.bits_occupancy
    w2 = b2.bits_occupancy
    if w1 < w2:
        b1.insert(kmh, step, bbf.k)
    else:
        b2.insert(kmh, step, bbf.k)
    return True



    # the paper locks b1, b2 and swap so b1 < b2 -> this is only needed with threads
    """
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
    """