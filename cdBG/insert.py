from .graph import CompactedDBG
from ..utils.kmer import minimizer_info

# algorithm 3: insert unitig u into D = (U, M)
def insert_unitig(D: CompactedDBG, u: str) -> int:
    if len(u) < D.k:
        raise ValueError(f"Unitig length ({len(u)}) must be >= k ({D.k})")

    # unitig u is inserted into the unitig array U
    # and gets unique identifier id_u = len(U) before insertion
    id_u = len(D.U)
    D.U.append(u)

    seen_m_pos = set()  # tracks 0-based minimizer positions already indexed in u

    # iterate over k-mer positions of u
    for i in range(len(u) - D.k + 1):
        # k-mer starting at position i in u
        kmer = u[i : i + D.k]
        minh, rel_positions = minimizer_info(kmer, D.g)

        for rel_pos in rel_positions:
            m_pos = i + rel_pos
            if m_pos not in seen_m_pos:
                seen_m_pos.add(m_pos)
                # if this minimizer hash has never been seen 
                # anywhere in D yet, create its list
                if minh not in D.M:
                    D.M[minh] = []
                # store the pointer: "minimizer `minh` can be 
                # found in unitig `id_u` at index `m_pos`"
                D.M[minh].append((id_u, m_pos))

    return id_u