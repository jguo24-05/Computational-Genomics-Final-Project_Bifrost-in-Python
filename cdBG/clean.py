# algorithm 7: remove false-positive tips or branches to then join unitigs
from cdBG.graph import CompactedDBG
from cdBG.search import find
from cdBG.insert import insert_unitig
from cdBG.extract import extendkmer
from utils.kmer import reverse_complement

def remove_fp(D: CompactedDBG):
    # set of all false positives
    false_positives = set()

    for unitig in D.U:
        if unitig is None:
            continue

        i = 0 # python is zero-indexed

        while i <= len(unitig) - D.k:
            # k-mer is a false positive
            if D.get_counter(i, unitig) < 2:
                false_positives.add(unitig[i : i + D.k])
            i = i + 1

        for x in false_positives:
            p, id = find(x, D)

            if p == -1:
                continue

            u = D.U[id]
            D.remove(u, D)
            
            if p == 0:
                # fix false connection
                join(reverse_complement(u[:D.k]), D)
            else:
                # insert prefix of u
                insert_unitig(D, u[:p + D.k - 1])
            
            if p == len(u) - D.k:
                join(u[-D.k:], D)
            else: 
                # insert suffix of u
                insert_unitig(D, u[p + 1:])


def join(x: str, D: CompactedDBG):
    for a in "ACGT":
        # possible successor of x
        xs = x[1:] + a
        sp, id_s = find(xs, D)

        # successor is found
        if sp != -1:
            xp = extendkmer(reverse_complement(xs), D)

            # unitigs of xs and xp can be joined
            if xp:
                pp, id_p = find(xp, D)

                if pp == -1 or id_p == id_s:
                    continue

                up = D.U[id_p]
                us = D.U[id_s]
                
                # orient the predecessor and successor unitigs to match the orientation of the k-mers
                if xp != up[-D.k:]:
                    up = reverse_complement(up)

                if xs != us[:D.k]:
                    us = reverse_complement(us)

                # join unitigs without duplicating overlap
                u = up + us[D.k - 1:]

                D.remove(D.U[id_p])
                D.remove(D.U[id_s])
                insert_unitig(D, u)