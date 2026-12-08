"""
Diagnostic evaluator using corrected full-span, forward-sequence retention.

AI assistance (2026-12-07): Codex repaired coordinate checks, orientation,
invalid-token filtering and undefined cases. Original code is in legacy/.
This still uses full-reference BPE training and historical maps: it is NOT the
approved held-out downstream experiment. See research/ai_usage.md.

Assume that every method follows the same rule as minimizers():
    method(seq) -> list of tuples whose FIRST item is a 0-based position
    e.g. (position, kmer, hash) for minimizers and syncmers,
         (position, token) for BPE, where position = token start
"""

from itertools import groupby

import numpy as np

import bpe
from minimizer import minimizers
from syncmer import syncmers
from study import load_study_sequences, full_span_match

FASTA = "covid_genomes/ncbi_dataset/data/genomic.fna"
REF = "NC_045512.2"
BPE_MERGES = 512


def build_methods(ref):
    """name -> function that takes a sequence and returns the list of tuples.

    BPE has to be trained first. It is trained on the reference only, so the
    variants it is evaluated on are never seen during training.
    """
    merges = bpe.train(ref, BPE_MERGES)
    return {
        "minimizers k=21 w=10": lambda s: minimizers(s, 21, 10, canonical=False),
        "syncmers k=21 s=11 t=5": lambda s: syncmers(s, 21, 11, 5, canonical=False),
        f"BPE merges={len(merges)}": lambda s: [
            (p, token) for p, token in bpe.encode(s, merges)
            if token and all(base in "ACGT" for base in token)
        ],
    }


def read_fasta(path):
    """Read sequences using uppercase ACGT notation (U -> T)."""
    seqs = {}
    with open(path) as f:
        for header, grp in groupby(f, lambda line: line.startswith(">")):
            if header:
                name = next(grp).split()[0][1:]
            else:
                seq = "".join(line.strip() for line in grp).upper()
                seqs[name] = seq.replace("U", "T")
    return seqs


def density(pos, seq_len):
    if seq_len < 0:
        raise ValueError("Sequence length must be nonnegative")
    return len(pos) / seq_len if seq_len else None


def gap_stats(pos):
    if len(pos) < 2:
        return None, None
    gaps = np.diff(pos)
    if np.any(gaps <= 0):
        raise ValueError("Seed starts must be strictly increasing")
    return gaps.std() / gaps.mean(), gaps.max()   # coefficient of variation, max gap


def selections_by_position(selections):
    """Map position -> k-mer (or token for BPE) string."""
    return {t[0]: t[1] for t in selections}


def robustness(ref_sel, variant_sel, query_to_ref):
    """Exact forward selected-seed retention, requiring every base to correspond.

    Inputs map starts to forward strings. No baseline selections gives None (NA).
    Unlike the legacy evaluator, matching starts alone do not establish retention.
    """
    if not ref_sel:
        return None
    kept = set()
    for q, token in variant_sel.items():
        if q < 0 or q >= len(query_to_ref):
            raise ValueError("Query seed start outside coordinate map")
        r = int(query_to_ref[q])
        if (ref_sel.get(r) == token and
                full_span_match(query_to_ref, q, r, len(token))):
            kept.add(r)
    return len(kept) / len(ref_sel)


def main():
    print("DIAGNOSTIC ONLY: forward seeds, full-span retention; full-reference BPE fitting and historical maps.")
    seqs = load_study_sequences(FASTA)
    ref = seqs[REF]
    variants = [name for name in seqs if name != REF]

    for method_name, method in build_methods(ref).items():
        ref_sel = selections_by_position(method(ref))
        ref_pos = sorted(ref_sel)
        cv, max_gap = gap_stats(ref_pos)

        print(f"\n=== {method_name} ===")
        print(f"density   {density(ref_pos, len(ref)):.4f}")
        print(f"gap CV    {cv:.3f}")
        print(f"max gap   {max_gap}")
        print(f"same result twice: {selections_by_position(method(ref)) == ref_sel}")

        print("robustness (fraction of reference selections preserved):")
        for name in variants:
            q2r = np.load(f"maps/{name}.npz")["query_to_ref"]
            
            var_sel = selections_by_position(method(seqs[name]))
            print(f"  {name:<13} {robustness(ref_sel, var_sel, q2r):.3f}")


if __name__ == "__main__":
    main()
