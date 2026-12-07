from collections import Counter

_ALPH = set("ACGT")

def _acgu_spans(seq: str):
    """Yield (start, text) for each maximal ACGT run.

    Any other character (N, gaps, whitespace) is a hard boundary, matching the
    minimizer: a token is never learned or applied across it.
    """
    seq = seq.upper().replace("U", "T")
    i, n = 0, len(seq)
    while i < n:
        if seq[i] not in _ALPH:
            i += 1
            continue
        j = i + 1
        while j < n and seq[j] in _ALPH:
            j += 1
        yield i, seq[i:j]
        i = j


def _apply_merge(tokens: list, pair: tuple) -> list:
    """Replace non-overlapping leftmost occurrences of `pair` with one token."""
    a, b = pair
    out = []
    i = 0
    while i < len(tokens):
        if i + 1 < len(tokens) and tokens[i] == a and tokens[i + 1] == b:
            out.append(a + b)
            i += 2
        else:
            out.append(tokens[i])
            i += 1
    return out


def train(seqs, num_merges: int, min_count: int = 2) -> list:
    """Learn BPE merge rules from nucleotide sequences; T and U are equivalent.

    seqs       one sequence, or an iterable of sequences
    num_merges maximum number of pair merges to learn
    min_count  stop once the most common pair occurs fewer times than this
               (pairs seen once are memorized, not generalized)

    Returns merges as (left, right) pairs in the order they were learned.
    The alphabet is ACGT. `U` is normalized to `T`. Training counts pairs
    inside each ACGT run separately, so ambiguous bases never become part of
    a merge.

    Frequency ties are broken by the lexicographically smaller pair, so the
    same corpus always yields the same rules. There is no reverse-complement
    canonicalization: a merge learned on one strand is not automatically
    valid on the other.
    """
    if isinstance(seqs, str):
        seqs = [seqs]
    if num_merges < 0:
        raise ValueError("num_merges must be >= 0")
    if min_count < 1:
        raise ValueError("min_count must be >= 1")

    corpus = [list(text) for _, text in (
        span for seq in seqs for span in _acgu_spans(seq)
    )]

    merges = []
    for _ in range(num_merges):
        counts = Counter()
        for tokens in corpus:
            counts.update(zip(tokens, tokens[1:]))
        if not counts:
            break
        best = min(counts, key=lambda pair: (-counts[pair], pair))
        if counts[best] < min_count:
            break
        merges.append(best)
        corpus = [_apply_merge(tokens, best) for tokens in corpus]
    return merges


def encode(seq: str, merges: list) -> list:
    """Segment `seq` with `merges` learned by train().

    Returns (position, token) in order. Tokens partition the sequence: they
    do not overlap, and concatenating them reproduces `seq.upper().replace("U", "T")`. ACGT
    runs are merged by always applying the earliest learned pair still
    present; every other character is emitted as its own token.
    """
    seq = seq.upper().replace("U", "T")
    rank = {pair: i for i, pair in enumerate(merges)}
    out = []
    i, n = 0, len(seq)
    while i < n:
        if seq[i] not in _ALPH:
            out.append((i, seq[i]))
            i += 1
            continue
        j = i + 1
        while j < n and seq[j] in _ALPH:
            j += 1
        out.extend(_encode_span(seq[i:j], i, rank))
        i = j
    return out


def _encode_span(span: str, base: int, rank: dict) -> list:
    tokens = list(span)
    while len(tokens) > 1:
        best = None
        best_rank = len(rank)
        for pair in zip(tokens, tokens[1:]):
            r = rank.get(pair)
            if r is not None and r < best_rank:
                best = pair
                best_rank = r
        if best is None:
            break
        tokens = _apply_merge(tokens, best)

    out = []
    pos = base
    for token in tokens:
        out.append((pos, token))
        pos += len(token)
    return out


def decode(tokens: list) -> str:
    """Inverse of encode(): join tokens back into a sequence."""
    return "".join(token for _, token in tokens)
