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