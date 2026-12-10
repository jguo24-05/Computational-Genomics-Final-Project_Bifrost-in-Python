# D = (U, M, O, H, K)
# U: unitig array
# M: minimizer hash table
# O: array of colors containers corresponding to U
# H: array of hash functions corresponding to U
# K: kmer hash table

class ccDBG:
    def __init__(self, U: list[str | None], M: dict[int, list[tuple[int, int]]]):
        self.U = U
        self.M = M
        self.O: list[list[list]] = []
        self.H = []
        self.K: dict[str, int] = {}
    