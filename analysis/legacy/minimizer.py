from collections import deque

_ENC = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}
_DEC = "ACGT"

# Hash 64 function that minimap2 uses in its minimizer
def _hash64(x: int, mask: int) -> int:
    """Invertible integer hash (as used in minimap2) -> pseudo-random k-mer order."""
    x = (~x + (x << 21)) & mask
    x ^= x >> 24
    x = (x + (x << 3) + (x << 8)) & mask
    x ^= x >> 14
    x = (x + (x << 2) + (x << 4)) & mask
    x ^= x >> 28
    x = (x + (x << 31)) & mask
    return x
 
 
def _decode(v: int, k: int) -> str:
    return "".join(_DEC[(v >> (2 * (k - 1 - i))) & 3] for i in range(k))
 
 
def minimizers(seq: str, k: int, w: int, canonical: bool = True):
    """Return the minimizers of `seq` as a list of (position, kmer, hash).
 
    k         k-mer length
    w         window size, measured in k-mers (window spans w + k - 1 bases)
    canonical use min(kmer, reverse complement) so both strands agree
 
    Hash values are masked to 2k bits (as in minimap2), so the hash is a
    permutation of the k-mer space and fits in the same number of bits.
 
    T and U are equivalent; output uses ACGT. Other characters (e.g. N) break the sequence: no window may span them.
    Ties are broken by taking the leftmost k-mer. Each minimizer is reported once,
    even though it is the minimum of many consecutive windows.
    """
    if k < 1 or k > 32:
        raise ValueError("k must be between 1 and 32")
    if w < 1:
        raise ValueError("w must be >= 1")
 
    seq = seq.upper()
    kmask = (1 << (2 * k)) - 1
    hmask = kmask          # hash is a permutation of the 2k-bit k-mer space
    shift = 2 * (k - 1)
 
    fwd = rev = 0          # rolling forward / reverse-complement k-mer values
    valid = 0              # consecutive valid bases ending at current position
    run_kmers = 0          # consecutive valid k-mers since last reset
    dq = deque()           # monotonic deque of (pos, hash, kmer_value), hash increasing
    last_pos = -1
    out = []
 
    for i, ch in enumerate(seq):
        c = _ENC.get(ch)
        if c is None:      # ambiguous base: reset everything
            valid = run_kmers = 0
            fwd = rev = 0
            dq.clear()
            continue
 
        fwd = ((fwd << 2) | c) & kmask
        rev = (rev >> 2) | ((3 - c) << shift)
        valid += 1
        if valid < k:
            continue
 
        pos = i - k + 1
        kmer = min(fwd, rev) if canonical else fwd
        h = _hash64(kmer, hmask)
        run_kmers += 1
 
        # Maintain sliding-window minimum
        while dq and dq[-1][1] > h:
            dq.pop()
        dq.append((pos, h, kmer))
        while dq[0][0] <= pos - w:
            dq.popleft()
 
        # Emit once the first full window is available
        if run_kmers >= w:
            mpos, mh, mkmer = dq[0]
            if mpos != last_pos:
                out.append((mpos, _decode(mkmer, k), mh))
                last_pos = mpos
 
    return out
