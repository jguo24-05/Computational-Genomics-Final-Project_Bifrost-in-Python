from .graph import CompactedDBG
from ..utils.kmer import minimizer_info

# algorithm 4: query/search k-mer x in D using minimizers
def find(x: str, D: CompactedDBG):
    minh, rel_positions = minimizer_info(x, D.g)
    for i in D.M[minh]: # i is the tuple
        for j in rel_positions: # j is m_pos we are looking for
            if j == i[1]:
                return i;            

    return (-1, -1)