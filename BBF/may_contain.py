def may_contain(self, elem):
        if self.table is None:
            return False
        block, positions = self._locate(elem)
        for pos in positions:
            if not block.block[pos >> 6] & (1 << (pos & 63)):
                return False                        # any missing bit -> definitely absent
        return True 