"""
Run any sampling method on the genomes and report metrics.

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
        "minimizers k=21 w=10": lambda s: minimizers(s, 21, 10),
        "syncmers k=21 s=11 t=5": lambda s: syncmers(s, 21, 11, 5),
        f"BPE merges={len(merges)}": lambda s: bpe.encode(s, merges),
    }


def read_fasta(path):
    """Read sequences as uppercase RNA (T -> U).

    bpe.py only accepts ACGU; minimizer.py and syncmer.py accept either, and
    all three return strings in ACGU, so converting here keeps everything
    in one alphabet.
    """
    seqs = {}
    with open(path) as f:
        for header, grp in groupby(f, lambda line: line.startswith(">")):
            if header:
                name = next(grp).split()[0][1:]
            else:
                seq = "".join(line.strip() for line in grp).upper()
                seqs[name] = seq.replace("T", "U")
    return seqs


def density(pos, seq_len):
    return len(pos) / seq_len


def gap_stats(pos):
    gaps = np.diff(pos)
    return gaps.std() / gaps.mean(), gaps.max()   # coefficient of variation, max gap


def selections_by_position(selections):
    """Map position -> k-mer (or token for BPE) string."""
    return {t[0]: t[1] for t in selections}


def robustness(ref_sel, variant_sel, query_to_ref):
    """Fraction of reference selections found at the same place w/ the same k-mer."""
    mapped = {query_to_ref[p]: kmer for p, kmer in variant_sel.items()
              if query_to_ref[p] != -1}
    kept = sum(1 for p, kmer in ref_sel.items() if mapped.get(p) == kmer)
    return kept / len(ref_sel)


def main():
    seqs = read_fasta(FASTA)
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
        print(f"same result twice: {sorted(selections_by_position(method(ref))) == ref_pos}") # determinisim making sure that the hash function isn't actually changing

        print("robustness (fraction of reference selections preserved):")
        for name in variants:
            q2r = np.load(f"maps/{name}.npz")["query_to_ref"]
            
            var_sel = selections_by_position(method(seqs[name]))
            print(f"  {name:<13} {robustness(ref_sel, var_sel, q2r):.3f}")


if __name__ == "__main__":
    main()