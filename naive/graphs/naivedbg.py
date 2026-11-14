# naive de bruijn graph implementation
import math

class DBG:
     def __init__(self, k):
        self.k = k
        self.nodes = set()
        self.edges = {}