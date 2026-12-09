"""
Data for Figure 4 of the paper (fragment_recovery) and the recovery numbers
quoted in the text.

Ground truth: fragments are cut from KNOWN positions of the Wuhan-Hu-1
reference, mutated, and placed back using only each method's seeds.

  1. 1,000 fragment sources (250 bases) are drawn at random positions with a
     fixed random seed, so the same fragments are used every run. Shorter
     fragments (50, 150 bases) are prefixes of the same sources.
  2. Each base is substituted when a pre-drawn random number is below the
     rate p, always to the same alternative base. A base mutated at 4% is
     therefore also mutated at 10% and 20% (paired comparisons).
  3. Seed voting: every fragment seed at position i that matches a reference
     seed at position r votes for the fragment starting at r - i. Only starts
     where the whole fragment fits on the reference are "feasible".
  4. RECOVERED means the true start has the most votes and no other start
     ties with it. CANDIDATES is the number of feasible starts with any vote.

Run from the project folder:   python paper_recovery.py
Output: results/paper/fragment_recovery.csv (takes a few minutes).
Draw the figure with plot_figures.py.
"""

import csv
import os
from collections import Counter, defaultdict

import numpy as np

import paper_common_settings as pc

N_FRAGMENTS = 1000
SOURCE_LENGTH = 250
LENGTHS = [50, 150, 250]
RATES = [0, 0.005, 0.04, 0.10, 0.20]
FRAGMENT_SEED = 9412073101
BOOTSTRAP_SEED = 771934


def make_fragments(reference):
    """Fixed random fragment sources with pre-drawn substitution decisions."""
    rng = np.random.Generator(np.random.PCG64(FRAGMENT_SEED))
    out = []
    for _ in range(N_FRAGMENTS):
        while True:
            start = int(rng.integers(0, len(reference) - SOURCE_LENGTH + 1))
            source = reference[start:start + SOURCE_LENGTH]
            if set(source) <= set("ACGT"):
                break
        draws = rng.random(SOURCE_LENGTH)                    # mutate base i if draws[i] < p
        choices = rng.integers(0, 3, size=SOURCE_LENGTH)
        alts = "".join([x for x in "ACGT" if x != b][int(c)] for b, c in zip(source, choices))
        out.append((start, source, draws, alts))
    return out


def mutate(source, draws, alts, length, p):
    return "".join(alts[i] if draws[i] < p else source[i] for i in range(length))


def vote(fragment_seeds, index, ref_len, length):
    """Returns (number of feasible candidate starts, top start or None if tied/none)."""
    votes = Counter()
    for q, text in fragment_seeds:
        for r in index.get(text, ()):
            d = r - q
            if 0 <= d <= ref_len - length:
                votes[d] += 1
    if not votes:
        return 0, None
    (best, top), *rest = votes.most_common(2)
    if rest and rest[0][1] == top:
        return len(votes), None
    return len(votes), best


def wilson(k, n, z=1.959963984540054):
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return centre - half, centre + half


def main():
    os.makedirs(pc.OUT, exist_ok=True)
    ref = pc.read_fasta()[pc.REF]
    fragments = make_fragments(ref)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    boot = rng.integers(0, N_FRAGMENTS, size=(1000, N_FRAGMENTS))

    summary = []
    for name in pc.PRIMARY:
        cfg = pc.CONFIGS[name]
        index = defaultdict(list)
        for p, text in pc.select(ref, cfg, ref):
            index[text].append(p)
        for length in LENGTHS:
            for rate in RATES:
                recovered, candidates, density = [], [], []
                base_n = content_n = selected_n = 0
                for start, source, draws, alts in fragments:
                    original = source[:length]
                    frag = mutate(source, draws, alts, length, rate)
                    seeds = pc.select(frag, cfg, ref)
                    n_cand, best = vote(seeds, index, len(ref), length)
                    recovered.append(best == start)
                    candidates.append(n_cand)
                    density.append(len(seeds) / length)
                    # retention positions do not shift
                    chosen = set(seeds)
                    for q, text in pc.select(original, cfg, ref):
                        base_n += 1
                        if frag[q:q + len(text)] == text:
                            content_n += 1
                            selected_n += (q, text) in chosen
                rec, cand = np.array(recovered), np.array(candidates, dtype=float)
                lo, hi = wilson(rec.sum(), len(rec))
                cand_boot = cand[boot].mean(axis=1)
                summary.append(dict(method=name, length=length, p=rate, recovered=int(rec.sum()),
                                    fragments=len(rec), recovery=rec.mean(), recovery_lo=lo, recovery_hi=hi,
                                    mean_candidates=cand.mean(),
                                    candidates_lo=np.percentile(cand_boot, 2.5),
                                    candidates_hi=np.percentile(cand_boot, 97.5),
                                    query_density=float(np.mean(density)),
                                    content_retention=content_n / base_n,
                                    selected_retention=selected_n / base_n,
                                    reselection=selected_n / content_n if content_n else float("nan")))
        r20 = next(x for x in summary if x["method"] == name and x["length"] == 150 and x["p"] == .2)
        print(f"{name:<10} 150 bases, 20%: recovered {r20['recovered']}/1000, "
              f"mean candidates {r20['mean_candidates']:.3f}, query density {r20['query_density']:.3f}, "
              f"content {100 * r20['content_retention']:.2f}%, reselected {100 * r20['reselection']:.2f}%")

    with open(f"{pc.OUT}/fragment_recovery.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    print("\nRecovery by fragment length at 20% (BPE):")
    for length in LENGTHS:
        r = next(x for x in summary if x["method"] == "BPE" and x["length"] == length and x["p"] == .2)
        print(f"  {length} bases: {100 * r['recovery']:.1f}% recovered, {r['mean_candidates']:.0f} candidates")

    print(f"\nSaved fragment_recovery.csv to {pc.OUT}/  (figure: python plot_figures.py)")


if __name__ == "__main__":
    main()