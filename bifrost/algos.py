from . import BBF
from . import cDBG
from . import ccDBG
from . import kmer
from functools import partial
import secrets

# algorithm 1: construct blocked bloom filters
# bbf1 gets every k-mer seem more than or equal to once
# bbf2 gets every k-mer seen more than or equal to twice
# nb_elem is the estimated number of distinct k-mers
# this returns bbf2 and discards bbf1
def filter_reads(list_of_reads, k, nb_elems, bits_per_elem, g = kmer.MINIMIZER_LEN):
    bbf1 = BBF.BlockedBloomFilter(g, nb_elems, bits_per_elem)
    bbf2 = BBF.BlockedBloomFilter(g, nb_elems, bits_per_elem)

    for dataset in list_of_reads:
        for read in dataset:
            for x in kmer.iter_canonical_kmers(read, k):
                b = BBF.may_contain(bbf1, x)
                if b:
                    insert(bbf2, x)
                else:
                    insert(bbf1, x)
    return bbf2

#############################################################################################################################################

# algorithm 2: insert k-mer x into the BBF
# this returns true if x was added and false if it was (probably) there already
def insert(bbf, x):
    if bbf.table is None:
        return False
    kmh, step, b1, b2 = bbf.get_hash_values(x)

    if b1.may_contain(kmh, step, bbf.k):
        return False
    if b2.may_contain(kmh, step, bbf.k):
        return False

    w1 = b1.bits_occupancy
    w2 = b2.bits_occupancy
    if w1 < w2:
        b1.insert(kmh, step, bbf.k)
    else:
        b2.insert(kmh, step, bbf.k)
    return True


#############################################################################################################################################

# algorithm 3: insert unitig u into D = (U, M)
def insert_unitig(D: cDBG, u: str) -> int:
    if len(u) < D.k:
        raise ValueError(f"Unitig length ({len(u)}) must be >= k ({D.k})")

    # unitig u is inserted into the unitig array U
    # and gets unique identifier id_u = len(U) before insertion
    id_u = len(D.U)
    D.U.append(u)

    seen_m_pos = set()  # tracks 0-based minimizer positions already indexed in u

    # iterate over k-mer positions of u
    for i in range(len(u) - D.k + 1):
        # k-mer starting at position i in u
        curr_kmer = u[i : i + D.k]
        minh, rel_positions = kmer.minimizer_info(curr_kmer, D.g)

        for rel_pos in rel_positions:
            m_pos = i + rel_pos
            if m_pos not in seen_m_pos:
                seen_m_pos.add(m_pos)
                # if this minimizer hash has never been seen 
                # anywhere in D yet, create its list
                if minh not in D.M:
                    D.M[minh] = []
                # store the pointer: "minimizer `minh` can be 
                # found in unitig `id_u` at index `m_pos`"
                D.M[minh].append((id_u, m_pos))

    return id_u

#############################################################################################################################################

# algorithm 4: query/search k-mer x in D using minimizers
def find(x: str, D: cDBG):
    return find_logic(x, D.k, D.g, D.U, D.M)


def find_logic(x: str, k: int, g:int, U, M):
    if len(x) != k:
        return (-1, -1)
    for query in (x, kmer.reverse_complement(x)):
        minh, rel_positions = kmer.minimizer_info(query, g)
        for uid, m_pos in M.get(minh, []):
            u = U[uid]

            if u is None:
                continue

            for rel_pos in rel_positions:
                p = m_pos - rel_pos

                if 0 <= p <= len(u) - k:
                    if u[p:p + k] == query:
                        return (p, uid)
    return (-1, -1)


def find_ccdbg(x: str, D: ccDBG.ccDBG):
    return find_logic(x, D.k, kmer.MINIMIZER_LEN, D.U, D.M)



#############################################################################################################################################

# algorithm 5: extract unitig from bbf
def extend(x: str, bbf: BBF.BlockedBloomFilter):
    return kmer.reverse_complement(extendforward(kmer.reverse_complement(x), bbf)) + x + extendforward(x, bbf)

def extendforward(x: str, bbf: BBF.BlockedBloomFilter):
    s = ''
    xe = x
    xpe = extendkmer(x, bbf)
    while xpe:
        if xpe == x or xpe == xe or xpe == kmer.reverse_complement(xe):
            xpe = '' # cycle or self loop
        else:
            s = s + xpe[-1:] # append last element of xpe
            xe = xpe
            xpe = extendkmer(xe, bbf)
    return s

def extendkmer(x: str, bbf: BBF.BlockedBloomFilter):
    i = []
    xs = ''
    for a in 'ACTG':
        xs = x[1:] + a # suffix of x = prefix of successor
        if BBF.may_contain(bbf, xs):
            i.append(xs)
    j = []
    if len(i) == 1:
        xe = i[0]
        for a in 'ACTG':
            xp = a + xe[:-1]
            if BBF.may_contain(bbf, xp):
                j.append(xp)
        if (len(j) == 1):
            return xe 
    return ''

#############################################################################################################################################

# algorithm 6: build initial cdBG
def insert_cdbg(F: list[list[str]], bbf: BBF.BlockedBloomFilter, D: cDBG):
    for dataset in F:
        for read in dataset:
            i = 0

            # for all k-mer positions in read
            while i <= len(read) - D.k:

                # get k-mer starting at position i in read
                x = read[i: i + D.k]

                if BBF.may_contain(bbf, x):

                    # search unitig associated to x
                    t = find(x, D)

                    if t == (-1, -1):
                        u = extend(x, bbf)
                        insert_unitig(D, u)
                        t = find(x, D)

                    p, id_u = t

                    # suffix of read starting at x
                    suffix_read = read[i + D.k:]

                    # suffix of unitig starting at x
                    unitig = D.U[id_u]
                    if unitig is None:
                        raise ValueError(f"No unitig stored for id_u={id_u}")
                    suffix_u = unitig[p + D.k:]

                    # longest common prefix of suffix_read and suffix_u
                    lcp = LCP(suffix_read, suffix_u)

                    # update counters for x and matching k-mers
                    # work on setting up a list to limit deduplication of k-mers
                    for j in range(len(lcp) + 1):
                        D.increment_counter(read[i + j: i + j + D.k])

                    i += len(lcp) + 1
                
                else:
                    i += 1

def LCP(suffix_read: str, suffix_u: str) -> str:
    min_len = min(len(suffix_read), len(suffix_u))

    for i in range(min_len):
        if suffix_read[i] != suffix_u[i]:
            return suffix_read[:i]
        
    return suffix_read[:min_len]

#############################################################################################################################################

def remove_fp(D: cDBG):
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
            if (u is not None):
                D.remove(u)
            
                if p == 0:
                    # fix false connection
                    join(kmer.reverse_complement(u[:D.k]), D)
                else:
                    # insert prefix of u
                    insert_unitig(D, u[:p + D.k - 1])
                
                if p == len(u) - D.k:
                    join(u[-D.k:], D)
                else: 
                    # insert suffix of u
                    insert_unitig(D, u[p + 1:])


def join(x: str, D: cDBG):
    for a in "ACGT":
        # possible successor of x
        xs = x[1:] + a
        sp, id_s = find(xs, D)

        # successor is found
        if sp != -1:
            xp = extendkmerDBG(kmer.reverse_complement(xs), D)

            # unitigs of xs and xp can be joined
            if xp:
                pp, id_p = find(xp, D)

                if pp == -1 or id_p == id_s:
                    continue

                up = D.U[id_p]
                us = D.U[id_s]

                if (up is not None and us is not None):
                
                    # orient the predecessor and successor unitigs to match the orientation of the k-mers
                    if xp != up[-D.k:]:
                        up = kmer.reverse_complement(up)

                    if xs != us[:D.k]:
                        us = kmer.reverse_complement(us)

                    # join unitigs without duplicating overlap
                    u = up + us[D.k - 1:]

                    unitig_p = D.U[id_p]
                    unitig_s = D.U[id_s]

                    if (isinstance(unitig_p, str) and isinstance(unitig_s, str)):
                        D.remove(unitig_p)
                        D.remove(unitig_s)
                        insert_unitig(D, u)

def extendkmerDBG(x: str, D: cDBG):
    i = []

    for a in 'ACTG':
        xs = x[1:] + a # suffix of x = prefix of successor
        if find(xs, D) != (-1, -1):
            i.append(xs)
    j = []
    if len(i) == 1:
        xe = i[0]
        for a in 'ACTG':
            xp = a + xe[:-1]
            if find(xp, D) != (-1, -1):
                j.append(xp)
        if (len(j) == 1):
            return xe 
    return ''
    


#############################################################################################################################################

# algorithm 8: ccdBG construction
# associates unitigs to container indices in ccDBG.O
def associate_colors(color_graph, k, hash_set, num_colors):
    num_unitigs = len(color_graph.U)
    B = [0] * num_unitigs
    h_e = lambda x: None
    color_graph.H = [h_e for _ in range(num_unitigs)]
    color_graph.O = [None for _ in range(num_unitigs)]
    color_graph.K = {}

    ib = 0  # next free index
    for iu in range(num_unitigs):
        unitig = color_graph.U[iu]
        if (unitig is None):
            continue
        x = unitig[:k]

        for h in hash_set:
            v = h(x) % num_unitigs 

            if (B[v] == 0):
                B[v] = 1
                color_graph.H[iu] = h
                color_graph.O[v] = [
                    [0] * num_colors
                    for _ in range(len(unitig) - k + 1)
                ]
                break 

        if (color_graph.H[iu] == h_e):
            # search for next free position
            while(ib < num_unitigs):
                if (B[ib] == 0):
                    break 
                ib = ib + 1

            B[ib] = 1
            color_graph.O[ib] = [
                    [0] * num_colors
                    for _ in range(len(unitig) - k + 1)
                ]
            color_graph.K[x] = ib


# finds the index of the color container associated to a given unitig
#   first query the hash function at H[uid] on the first kmer in the unitig
#   if none, looks at K[unitig]
def color_container_index(color_graph: ccDBG.ccDBG, uid: int):
    if uid < 0 or uid >= len(color_graph.U):
        return None
    
    unitig = color_graph.U[uid]
    
    if (unitig is None):
        return 
    
    x = unitig[:color_graph.k]
    hash_fx = color_graph.H[uid]
    container_idx = hash_fx(x)

    if (container_idx is None):
        return color_graph.K.get(x)
    
    return container_idx % len(color_graph.U)


def populate_color_containers(list_of_reads: list[list[str]], k: int, color_graph: ccDBG.ccDBG):
    for d_idx, dataset in enumerate(list_of_reads):
        for read in dataset:
            for i in range(len(read) - k + 1):
                x = read[i:i + k]
                if not set(x).issubset("ACGT"):
                    continue
                (pos, uid) = find_ccdbg(x, color_graph)
                if pos == -1 or uid == -1:
                    continue
                container_idx = color_container_index(color_graph, uid)
                if (container_idx is None):
                    continue
                color_graph.O[container_idx][pos][d_idx] = 1


def read_fna(filename: str):
        reads = []
        with open(filename, "r") as f:
            f.readline()
            line = f.readline()
            while (line):
                reads.append(line.rstrip())
                line = f.readline()
        return reads

def color_hash(x, seed):
    return kmer.mix64(
        kmer.encode_2bit(x),
        seed=seed
    )

def build_ccDBG(list_of_reads, k, nb_elems, bits_per_elem):
    bbf = filter_reads(list_of_reads, k, nb_elems, bits_per_elem, g = kmer.MINIMIZER_LEN)
    cdbg = cDBG(k, g = kmer.MINIMIZER_LEN)
    insert_cdbg(list_of_reads, bbf, cdbg)
    remove_fp(cdbg)
    color_graph = ccDBG.ccDBG(k, cdbg.U, cdbg.M)

    hash_set = []
    for i in range(len(cdbg.U)):
        seed = secrets.randbits(64)
        hash_set.append(partial(color_hash, seed=seed))

    associate_colors(color_graph, k, hash_set, len(list_of_reads))
    populate_color_containers(list_of_reads, k, color_graph)

    return color_graph

            