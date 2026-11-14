# may_contain(x, BBF) -> false means definitely absent 
# and true means present (or could be a false positive)
def may_contain(bbf, x):
        if bbf.table is None:
             return False
        kmh, step, b1, b2 = bbf.get_hash_values(x)
        # insert() may have used either block so both need to be checked
        return b1.may_contain(kmh, step, bbf.k) or b2.may_contain(kmh, step, bbf.k)