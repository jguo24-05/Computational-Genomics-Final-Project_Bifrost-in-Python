# coloured
from .naivedbg import DBG

class ColoredDBG(DBG):
    def __init__(self, k):
        super().__init__(k)
        self.colors = {}

    # functions: