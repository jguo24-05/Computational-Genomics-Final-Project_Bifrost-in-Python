# data structure - D = (U, M)
# unitig array U and minimizer array M

from ..utils.kmer import MINIMIZER_LEN

class CompactedDBG:
    def __init__(self, k: int, g: int = MINIMIZER_LEN):
        self.k = k
        self.g = g
        self.U: list[str | None] = []  # unitig array indexed by id_u
        self.M: dict[int, list[tuple[int, int]]] = {}  # minh (64-bit int) -> [(id_u, m_pos), ...]
