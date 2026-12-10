# D = (U, M, O, H, K)
# U: unitig array
# M: minimizer hash table
# O: array of colors containers corresponding to U
# H: array of hash functions corresponding to U
# K: kmer hash table

class ccDBG:
    def __init__(self, k: int, U: list[str | None], M: dict[int, list[tuple[int, int]]]):
        self.k = k
        self.U = U  # unitig array indexed by id_u
        self.M = M  # minh (64-bit int) -> [(id_u, m_pos), ...]
        self.O: list[list[list[int]]] = [[] for _ in range(len(U))]
        self.H = []
        self.K: dict[str, int] = {}
    