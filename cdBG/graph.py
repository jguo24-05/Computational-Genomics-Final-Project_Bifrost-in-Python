# data structure - D = (U, M)
# unitig array U and minimizer array M

from ..utils.kmer import MINIMIZER_LEN, reverse_complement

class CompactedDBG:
    def __init__(self, k: int, g: int = MINIMIZER_LEN):
        self.k = k
        self.g = g
        self.U: list[str | None] = []  # unitig array indexed by id_u
        self.M: dict[int, list[tuple[int, int]]] = {}  # minh (64-bit int) -> [(id_u, m_pos), ...]
        self.kmer_counts: dict[str, int] = {} # occurence counter for each k-mer

    def remove(self, u: str):
        if u not in self.U:
            raise ValueError(f"Unitig {u} not found in the unitig array.")
        id_u = self.U.index(u)
        self.U[id_u] = None

        # remove minimizer entries associated with this unitig
        for minh in list(self.M):
            self.M[minh] = [
                (uid, m_pos)
                for uid, m_pos in self.M[minh]
                if uid != id_u
            ]

            if not self.M[minh]:
                del self.M[minh]
    
    def increment_counter(self, kmer: str):
        canonical = min(kmer, reverse_complement(kmer))
        self.kmer_counts[canonical] = (
            self.kmer_counts.get(canonical, 0) + 1
        )

    def get_counter(self, i: int, u: str) -> int:
        kmer = u[i : i + self.k]
        canonical = min(kmer, reverse_complement(kmer))
        return self.kmer_counts.get(canonical, 0)