import gzip
import random
from functools import lru_cache

MASK64 = (1 << 64) - 1
MINIMIZER_LEN = 23
MINIMIZER_SEED = 0x2545F4914F6CDD1D

_TO_DIGITS = str.maketrans("ACGT", "0123")
_COMP = str.maketrans("ACGT", "TGCA")
_ACGT = frozenset("ACGT")

# splitmix64 is a cheap integer hash
def mix64(v, seed = 0):
    z = (v + seed + 0x9E3779B97F4A7C15) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return z ^ (z >> 31)

# A=0 C=1 G=2 T=3 packed into one int (k <= 32 fits in 64 bits)
def encode_2bit(s):
    return int(s.translate(_TO_DIGITS), 4)

def reverse_complement(s):
    return s.translate(_COMP)[::-1]

# canonical k-mer is the smaller of the k-mer and its reverse complement
def canonical(s):
    rc = reverse_complement(s)
    return s if s <= rc else rc

# canonical k-mers of a read, skipping k-mers that don't contain (AGCT)
def iter_canonical_kmers(read, k):
    read = read.upper()
    for i in range(len(read) - k + 1):
        x = read[i:i + k]
        if _ACGT.issuperset(x):
            yield canonical(x)

# hash of a g-mer; uses the canonical g-mer so a k-mer and its reverse complement agree
@lru_cache(maxsize=1 << 18)
def gmer_hash(gmer):
    return mix64(encode_2bit(canonical(gmer)), MINIMIZER_SEED)

# minimizer of x = its g-mer (canonical) with the smallest hash
# returns (hash of the minimizer, list of its 0-based positions in x)
# there is more than one position only if the same canonical g-mer repeats inside x
def minimizer_info(x, g=MINIMIZER_LEN):
    g = min(g, len(x))
    hs = [gmer_hash(x[i:i + g]) for i in range(len(x) - g + 1)]
    m = min(hs)
    return m, [i for i, h in enumerate(hs) if h == m]

def minimizer_positions(x, g=MINIMIZER_LEN):
    return minimizer_info(x, g)[1]

# the two hashes of a CANONICAL k-mer x:
#   kmh  = hash of the k-mer      -> which bits to set inside a block
#   minh = hash of its minimizer  -> which blocks to use
def kmer_hashes(x, g=MINIMIZER_LEN):
    return mix64(encode_2bit(x)), minimizer_info(x, g)[0]

# one uppercase sequence per FASTA record (.fna / .fa, optionally .gz)
def read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    seq = []
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    yield "".join(seq).upper()
                    seq = []
            elif line:
                seq.append(line)
    if seq:
        yield "".join(seq).upper()

# read records from a FASTA file, stopping after max_bases total bases
def load_sequences(path, max_bases=None):
    seqs, total = [], 0
    for s in read_fasta(path):
        if max_bases is not None:
            s = s[:max_bases - total]
        if s:
            seqs.append(s)
            total += len(s)
        if max_bases is not None and total >= max_bases:
            break
    return seqs

# chop sequences into random reads (half of them reverse-complemented)
# a raw assembly has almost no repeated k-mers, so BBF2 would stay empty;
# simulated coverage makes k-mers repeat like real sequencing data
def simulate_reads(seqs, read_len=100, coverage=10, seed=1):
    rng = random.Random(seed)
    reads = []
    for s in seqs:
        if len(s) <= read_len:
            reads.append(s)
            continue
        for _ in range(max(1, coverage * len(s) // read_len)):
            i = rng.randrange(0, len(s) - read_len + 1)
            r = s[i:i + read_len]
            if rng.random() < 0.5:
                r = reverse_complement(r)
            reads.append(r)
    return reads