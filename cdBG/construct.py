from BBF.construct import BlockedBloomFilter
from cdBG.graph import CompactedDBG
from cdBG.search import find
from cdBG.extract import extend
from cdBG.insert import insert_unitig

# algorithm 6: build initial cdBG
def insert_cdbg(F: set, BBF: BlockedBloomFilter, D: CompactedDBG) -> int:
    for read in F:
        i = 1
        # for all k-mer positions in read
        while i <= len(read) - D.k + 1:
            # get k-mer starting at position i in read
            x = read[i, D.k]
            if BBF.contains(x):
                # search unitig associated to x
                t = find(x, D)
                if t == (-1, -1):
                    u = extend(x, BBF)
                    insert_unitig(D, u)
                    t = find(x, D)
                p, id = t
                # suffix of read starting at x
                suffix_read = read[i + D.k, len(read) - (i + D.k)]
                # suffix of unitig starting at x
                suffix_u = D.U[id][p + D.k, len(D.U[id]) - (p + D.k)]
                # longest common prefix of suffix_read and suffix_u
                lcp = LCP(suffix_read, suffix_u)
                i = i + len(lcp)
            else:
                i = i + 1

def LCP(suffix_read: str, suffix_u: str) -> str:
    min_len = min(len(suffix_read), len(suffix_u))
    for i in range(min_len):
        if suffix_read[i] != suffix_u[i]:
            return suffix_read[:i]
    return suffix_read[:min_len]