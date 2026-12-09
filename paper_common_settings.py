"""
Shared settings and helpers for the scripts that reproduce the paper.

The experiments that import this file save their results to results/paper/:
    paper_natural.py    Tables 1-2, data for Figures 1 (retention) and 2 (sweep)
    paper_spatial.py    data for Figure 3 (where seeds are lost) and its numbers
    paper_recovery.py   data for Figure 4 (fragment recovery) and its numbers
plot_figures.py then draws all four figures from those saved results.
Run everything with:  bash make_paper.sh

Conventions used throughout the paper:
  * Forward orientation: seeds are selected on the given strand only
    (canonical=False). This keeps the closed-syncmer gap guarantee.
  * A seed is a (start, sequence) pair, sequences written with A/C/G/T.
  * BPE is trained once on the Wuhan-Hu-1 reference (it learns 950 merge
    rules).
"""

import csv
from collections import Counter

import numpy as np

import bpe
from minimizer import minimizers
from syncmer import syncmers

FASTA = "covid_genomes/ncbi_dataset/data/genomic.fna"
REF = "NC_045512.2"
DIVERGENCE_TSV = "divergence.tsv"
MAPS_DIR = "maps"
OUT = "results/paper"
K = 21

# Matched configurations used in the paper (chosen by the density calibration;
# the full sweep in natural.py shows the alternatives).
CONFIGS = {
    # Target density 0.21: matched to BPE, the lowest density BPE can reach
    "BPE":        dict(method="bpe", merges=950),
    "Min. 5":     dict(method="minimizer", k=5, w=9),
    "Min. 7":     dict(method="minimizer", k=7, w=9),
    "Min. 9":     dict(method="minimizer", k=9, w=9),
    "Min. 11":    dict(method="minimizer", k=11, w=9),
    "Min. 21":    dict(method="minimizer", k=21, w=9),
    "Open 21":    dict(method="open_syncmer", k=21, s=17, t=2),
    "Closed 21":  dict(method="closed_syncmer", k=21, s=12),
    # Target density 0.18 (21-base methods only)
    "Min. 21 (0.18)":    dict(method="minimizer", k=21, w=10),
    "Open 21 (0.18)":    dict(method="open_syncmer", k=21, s=16, t=2),
    "Closed 21 (0.18)":  dict(method="closed_syncmer", k=21, s=10),
}
PRIMARY = ["BPE", "Min. 5", "Min. 7", "Min. 9", "Min. 11", "Min. 21", "Open 21", "Closed 21"]

# Data: 

def read_fasta(path=FASTA):
    seqs, name, parts = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts).upper().replace("U", "T")
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name:
        seqs[name] = "".join(parts).upper().replace("U", "T")
    return seqs


def read_divergence(path=DIVERGENCE_TSV):
    """accession -> (group label, percent divergence)"""
    with open(path) as f:
        return {r["accession"]: (r["label"], float(r["percent_divergence"]))
                for r in csv.DictReader(f, delimiter="\t")}


def divergence(ref, var, r2q, q2r):
    """Percent difference from the reference: substitutions plus inserted and
    deleted bases, over aligned bases plus indel bases (ends not counted).
    Same formula as align_to_reference.py, but without rounding."""
    support = aligned_support(r2q)
    paired = np.flatnonzero(r2q >= 0)
    subs = sum(ref[i] != var[r2q[i]] for i in paired)
    dels = int(((r2q < 0) & support).sum())
    aligned_q = np.flatnonzero(q2r >= 0)
    ins = int((q2r[aligned_q[0]:aligned_q[-1] + 1] < 0).sum())
    return 100 * (subs + ins + dels) / (len(paired) + ins + dels)


def load_map(accession):
    d = np.load(f"{MAPS_DIR}/{accession}.npz")
    return d["ref_to_query"], d["query_to_ref"]


# Seeds

_MERGES = None


def bpe_merges(reference):
    """Train BPE once on the reference (deterministic: always the same 950 rules)."""
    global _MERGES
    if _MERGES is None:
        _MERGES = bpe.train([reference.replace("T", "U")], 4096)
    return _MERGES


def select(seq, cfg, reference):
    """Seeds chosen by one configuration: sorted list of (start, sequence)."""
    m = cfg["method"]
    if m == "minimizer":
        raw = minimizers(seq, cfg["k"], cfg["w"], canonical=False)
    elif m == "open_syncmer":
        raw = syncmers(seq, cfg["k"], cfg["s"], cfg["t"], canonical=False)
    elif m == "closed_syncmer":
        # Closed = smallest s-mer at the first OR last position of the k-mer
        raw = (syncmers(seq, cfg["k"], cfg["s"], 0, canonical=False)
               + syncmers(seq, cfg["k"], cfg["s"], cfg["k"] - cfg["s"], canonical=False))
    elif m == "bpe":
        merges = bpe_merges(reference)[:cfg["merges"]]
        raw = bpe.encode(seq.replace("T", "U"), merges)
    else:
        raise ValueError(m)
    seeds = {(int(x[0]), x[1].replace("U", "T")) for x in raw}
    return sorted(s for s in seeds if set(s[1]) <= set("ACGT"))


def gap_stats(seeds):
    starts = np.array(sorted({p for p, _ in seeds}))
    gaps = np.diff(starts)
    return float(gaps.std() / gaps.mean()), int(gaps.max())


class ReferenceCounts:
    """How often a sequence occurs anywhere in the reference (overlaps allowed)."""

    def __init__(self, reference):
        self.reference = reference
        self.tables = {}

    def count(self, text):
        n = len(text)
        if n not in self.tables:
            r = self.reference
            self.tables[n] = Counter(r[i:i + n] for i in range(len(r) - n + 1))
        return self.tables[n][text]


def uniqueness(seeds, counts):
    """Fraction of selected seeds whose sequence occurs exactly once in the reference."""
    return sum(counts.count(t) == 1 for _, t in seeds) / len(seeds)


# REtention: fraction of reference seeds that are preserved in the variant, by position.

def aligned_support(r2q):
    """Reference positions between the first and last aligned base.

    Seeds outside this span fall where the other genome simply wasn't
    sequenced (trimmed ends), so they are left out of every denominator.
    """
    support = np.zeros(len(r2q), dtype=bool)
    paired = np.flatnonzero(r2q >= 0)
    if len(paired):
        support[paired[0]:paired[-1] + 1] = True
    return support


def seed_status(ref_seeds, var_seeds, var, r2q, q2r, support):
    """One status per eligible reference seed.

    "content"  the seed's bases map, one-to-one and in order, to the other
               genome, and the sequence there is identical
    "selected" content survives AND the method selects that same seed there
    """
    chosen = set(var_seeds)
    rows = []
    for p, text in ref_seeds:
        n = len(text)
        if not support[p:p + n].all():
            continue
        q = int(r2q[p])
        content = (q >= 0 and q + n <= len(var)
                   and np.array_equal(q2r[q:q + n], np.arange(p, p + n))
                   and var[q:q + n] == text)
        selected = content and (q, text) in chosen
        rows.append((p, p + n, content, selected))
    return rows


def retention(rows):
    n = len(rows)
    content = sum(r[2] for r in rows)
    selected = sum(r[3] for r in rows)
    return dict(eligible=n, content=content, selected=selected,
                content_retention=content / n, selected_retention=selected / n)


def mutation_events(ref, var, r2q, q2r):
    """Differences between the reference and another genome, in reference coordinates."""
    support = aligned_support(r2q)
    events = []
    for a, b in _blocks(~support):
        events.append(("terminal_unaligned", int(a), int(b)))
    for a, b in _blocks((r2q < 0) & support):
        events.append(("deletion", int(a), int(b)))
    paired = np.flatnonzero(r2q >= 0)
    for i in paired:
        if ref[i] != var[r2q[i]]:
            events.append(("substitution", int(i), int(i) + 1))
    aligned_q = np.flatnonzero(q2r >= 0)
    for a, b in _blocks(q2r < 0):
        if len(aligned_q) and aligned_q[0] < a and b <= aligned_q[-1]:
            anchor = int(q2r[a - 1]) + 1          # insertion sits after this reference base
            events.append(("insertion", anchor, anchor))
    return events


def _blocks(mask):
    edges = np.diff(np.r_[False, mask, False].astype(np.int8))
    return list(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)))