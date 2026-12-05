from ..BBF.construct import BlockedBloomFilter
from ..BBF.may_contain import may_contain
from ..utils.kmer import reverse_complement

# algorithm 5: extract unitig from bbf
def extend(x: str, bbf: BlockedBloomFilter):
    return reverse_complement(extendforward(reverse_complement(x), bbf)) + x + extendforward(x, bbf)

def extendforward(x: str, bbf: BlockedBloomFilter):
    s = ''
    xe = x
    xpe = extendkmer(x, bbf)
    while xpe:
        if xpe == x or xpe == xe or xpe == reverse_complement(xe):
            xpe = '' # cycle or self loop
        else:
            s = s + xpe[-1:] # append last element of xpe
            xe = xpe
            xpe = extendkmer(xe, bbf)
    return s

def extendkmer(x: str, bbf: BlockedBloomFilter):
    i = []
    xp = ''
    for a in 'ACTG':
        xp = x[1:] + a # suffix of x = prefix of successor
        if may_contain(bbf, xp):
            i.append(xp)
    if len(i) == 1:
        return i[0]
    return ''