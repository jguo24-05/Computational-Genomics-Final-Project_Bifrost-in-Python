# algorithm 7: remove false-positive tips or branches to then join unitigs
from cdBG.graph import CompactedDBG
from cdBG.search import find
from cdBG.insert import insert_unitig
from cdBG.extract import extendkmer

def remove_fp(D: CompactedDBG):
    # set of all false positives
    false_positives = set()

    for unitig in D.U:
        if unitig is None:
            continue

        i = 0 # python is zero-indexed

        while i <= len(unitig) - D.k:
            # k-mer is a false positive
            if D.get_counter(unitig[i : i + D.k]) == 0:
                false_positives.add(unitig[i : D.k])
            i = i + 1

        for x in false_positives:
            p, id = find(x, D)

            if p == -1:
                continue

            u = D.U[id]
            D.remove(u, D)
            
            if p == 0:
                # fix false connection
                join(u(1, D.k), D)
            else:
                # insert prefix of u
                insert_unitig(D, u(1, p + D.k - 2))
            
            if p == len(u) - D.k + 1:
                join(u(len(u) - D.k + 1, D.k), D)
            else: 
                # insert suffix of u
                insert_unitig(D, u(p + 1, len(u) - p))


def join(x: str, D: CompactedDBG):
    for a in A: # what's A?
        # possible successor of x
        xs = x[2, D.k -1] # xor a?
        sp, id_s = find(s_x, D)

        # successor is found
        if sp != -1:
            xp = extendkmer(xs, D) # line above s_x

            # unitigs of xs and xp can be joined
            if xp != # epsilon:
                pp, id_p = find(xp, D)
                up = D.U[id_p]
                us = D.U[id_s]
                if xp != u(len(u) 0 D.k, D.K):
                    up = up # line over up
                if xs != us(1, D.k):
                    us = us # line over us
                
                u = up + us(D.k, len(us) - D.k)
                D.remove(up, D)
                D.remove(us, D)
                insert_unitig(u, D)