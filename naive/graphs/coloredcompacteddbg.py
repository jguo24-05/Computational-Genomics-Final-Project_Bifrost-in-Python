# colored compacted
from .coloreddbg import ColoredDBG

class ColoredCompactedDBG(ColoredDBG):
    def __init__(self, colored_graph: ColoredDBG):
        self.graph = colored_graph
        self.unitigs = {}
        self.unitig_colors = {}