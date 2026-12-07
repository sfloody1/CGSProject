"""Open syncmers with the seed format and Wang hash used by minimizer.py."""

from collections import deque

from minimizer import _decode, _hash64


_ENC = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}


def syncmers(
    seq: str, k: int, s: int, t: int = 0, canonical: bool = True
) -> list[tuple[int, str, int]]:
    """Return open syncmers as (position, kmer, hash), ordered by position.

    k: seed length, 1 <= k <= 32.
    s: internal submer length, 1 <= s <= k.
    t: ZERO-BASED offset of the minimum-hash s-mer, 0 <= t <= k-s.
       Equal minima are resolved by choosing the leftmost s-mer.
    canonical: apply the selection rule to min(kmer, reverse_complement(kmer)).
       Both t and tie-breaking refer to that orientation. If False, apply the
       rule to the forward k-mer. Internal s-mers are not canonicalized.

    Input accepts DNA (T), RNA (U), and lowercase. Output uses ACGT, matching
    minimizer.py. Other characters break valid runs; no seed spans them.
    Positions always refer to zero-based starts in the original input, even
    when the returned k-mer is reverse complemented. Repeated occurrences
    are retained. Hashes use 2s bits for selection and 2k bits for output.

    s == k is allowed as a degenerate case: t must be 0 and every valid k-mer
    is selected. Short inputs return an empty list after parameter validation.

    Rolling encodings and monotonic queues take O(n) selection work and
    O(k-s+1) auxiliary space. Decoding m returned seeds adds O(m*k) work and
    output space. Selection depends only on the seed's own sequence.
    """
    for name, value in (("k", k), ("s", s), ("t", t)):
        if not isinstance(value, int) or isinstance(value, bool):
            raise TypeError(f"{name} must be an integer")
    if not 1 <= k <= 32:
        raise ValueError("k must be between 1 and 32")
    if not 1 <= s <= k:
        raise ValueError("s must be between 1 and k")
    if not 0 <= t <= k - s:
        raise ValueError("t must be between 0 and k-s (zero-based)")
    if not isinstance(canonical, bool):
        raise TypeError("canonical must be a bool")
    if not isinstance(seq, str):
        raise TypeError("seq must be a string")

    kmask = (1 << (2 * k)) - 1
    smask = (1 << (2 * s)) - 1
    kshift = 2 * (k - 1)
    sshift = 2 * (s - 1)
    fwd = rev = sfwd = srev = valid = 0
    forward_min = deque()  # (input s-mer start, hash); leftmost on ties
    reverse_min = deque()  # rightmost input start = leftmost reverse offset
    out = []

    for i, ch in enumerate(seq):
        c = _ENC.get(ch.upper())
        if c is None:
            fwd = rev = sfwd = srev = valid = 0
            forward_min.clear()
            reverse_min.clear()
            continue

        fwd = ((fwd << 2) | c) & kmask
        sfwd = ((sfwd << 2) | c) & smask
        if canonical:
            rev = (rev >> 2) | ((3 - c) << kshift)
            srev = (srev >> 2) | ((3 - c) << sshift)
        valid += 1
        if valid < s:
            continue

        spos = i - s + 1
        pos = i - k + 1
        h = _hash64(sfwd, smask)
        while forward_min and forward_min[-1][1] > h:
            forward_min.pop()
        forward_min.append((spos, h))
        while forward_min[0][0] < pos:
            forward_min.popleft()

        if canonical:
            rh = _hash64(srev, smask)
            # Keep the newest equal minimum: it is leftmost when reversed.
            while reverse_min and reverse_min[-1][1] >= rh:
                reverse_min.pop()
            reverse_min.append((spos, rh))
            while reverse_min[0][0] < pos:
                reverse_min.popleft()

        if valid < k:
            continue

        if canonical and rev < fwd:
            kmer = rev
            offset = spos - reverse_min[0][0]
        else:
            kmer = fwd
            offset = forward_min[0][0] - pos

        if offset == t:
            out.append((pos, _decode(kmer, k), _hash64(kmer, kmask)))

    return out


def select_positions(
    seq: str, k: int, s: int, t: int = 0, canonical: bool = True
) -> list[int]:
    """Position-only adapter for a shared evaluation harness."""
    return [pos for pos, _, _ in syncmers(seq, k, s, t, canonical)]
