# compacted dbg
from .naivedbg import DBG

class CompactedDBG(DBG):
    def __init__(self, k):
        super().__init__(k)
        self.unitigs = {}

    # functions: