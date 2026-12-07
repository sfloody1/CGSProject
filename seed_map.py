""" Map seed survival along the SARS-CoV-2 genome.

For each method at matched density, marks every reference seed as preserved or
lost in one variant genome (default: the first Omicron genome), and plots:
  top:    whole genome: genes, the variant's mutations, and the fraction of
          seeds lost in each 500-base bin, one strip per method
  bottom: zoom on the spike gene, every seed shown as preserved (grey) or
          lost (red), with the 6-base deletion behind the PCR S-gene dropout

It also prints, per method: seeds lost inside vs outside the spike gene, and
the longest read that would contain no preserved seed at all (and so could
not be placed by seed lookup), with where in the genome it falls.

Run from the project folder (needs maps/ and divergence.tsv):
    python seed_map.py
    python seed_map.py --genome MN996532.2      # any other genome
"""

import argparse
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

import evaluate_matched_density as md

# NC_045512.2 gene coordinates (1-based, inclusive)
GENES = [("ORF1ab", 266, 21555), ("S", 21563, 25384), ("ORF3a", 25393, 26220),
         ("E", 26245, 26472), ("M", 26523, 27191), ("ORF6", 27202, 27387),
         ("ORF7a", 27394, 27759), ("ORF7b", 27756, 27887), ("ORF8", 27894, 28259),
         ("N", 28274, 29533), ("ORF10", 29558, 29674)]
SPIKE = (21563, 25384)
DEL_69_70 = (21765, 21770)      # deletion behind S-gene target failure
BIN = 500

# Methods at density ~0.18 (settings from matched.csv).
METHODS = {
    "Minimizers (w=10)": md.minimizer_method(10),
    "Closed syncmers (s=11)": md.closed_syncmer_method(11),
    "Open syncmers (s=16)": md.open_syncmer_method(16),
    "BPE (1024 merges, density 0.21)": None,      
}


def mutation_sites(ref, var, r2q, q2r):
    """Reference positions that are substituted, deleted, or next to an insertion."""
    sites = set()
    for i, j in enumerate(r2q):
        if j < 0 or var[j] != ref[i]:
            sites.add(i)
    for j, i in enumerate(q2r):
        if i < 0:                               # mark the reference base before it
            k = j - 1
            while k >= 0 and q2r[k] < 0:
                k -= 1
            if k >= 0:
                sites.add(int(q2r[k]))
    return np.array(sorted(sites))


def seed_status(method, ref, var, q2r):
    ref_sel = md.by_position(method(ref))
    var_sel = md.by_position(method(var))
    mapped = {int(q2r[p]): u for p, u in var_sel.items() if q2r[p] != -1}
    pos = np.array(sorted(ref_sel))
    kept = np.array([mapped.get(p) == ref_sel[p] for p in pos])
    lens = np.array([len(ref_sel[p]) for p in pos])
    return pos, kept, lens


def longest_seedless_read(pos, kept, lens, ref_len):
    """Longest read (in reference coordinates) that contains no whole preserved seed.

    Between consecutive preserved seeds starting at a and b (b ending at e),
    a read from a+1 to e-1 contains neither, so its length is e - a - 2.
    """
    starts = pos[kept]
    ends = starts + lens[kept]
    if len(starts) == 0:
        return ref_len, 0, ref_len
    cand = [(int(ends[0] - 1), 0, int(ends[0] - 1)),
            (int(ref_len - starts[-1] - 1), int(starts[-1] + 1), ref_len)]
    if len(starts) > 1:
        lengths = ends[1:] - starts[:-1] - 2
        i = int(np.argmax(lengths))
        cand.append((int(lengths[i]), int(starts[i] + 1), int(ends[i + 1] - 1)))
    return max(cand)


def gene_at(x):
    for name, a, b in GENES:
        if a - 1 <= x < b:
            return name
    return "intergenic"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", help="accession to compare (default: first Omicron)")
    ap.add_argument("--out", default="results/seed_map.png")
    a = ap.parse_args()

    seqs = md.read_fasta(md.FASTA)
    labels, divergence = md.read_labels(md.DIVERGENCE_TSV)
    name = a.genome or next(n for n, l in labels.items() if l == "Omicron")
    ref, var = seqs[md.REF], seqs[name]
    maps = np.load(os.path.join(md.MAPS_DIR, f"{name}.npz"))
    q2r, r2q = maps["query_to_ref"], maps["ref_to_query"]
    L = len(ref)

    md.BPE_TRAIN = ref
    md.SWEEPS["BPE"] = (md.bpe_method, "merges", [1024])
    METHODS["BPE (1024 merges, density 0.21)"] = md.bpe_method(1024)

    muts = mutation_sites(ref, var, r2q, q2r)
    in_spike = (muts >= SPIKE[0] - 1) & (muts < SPIKE[1])
    spike_len = SPIKE[1] - SPIKE[0] + 1
    print(f"{name} ({labels[name]}): {len(muts)} mutated reference sites, "
          f"{in_spike.sum()} in spike = {1000 * in_spike.sum() / spike_len:.1f}/kb "
          f"vs {1000 * (~in_spike).sum() / (L - spike_len):.1f}/kb elsewhere\n")

    results = {}
    print(f"{'method':<42}{'lost in S':>11}{'lost outside S':>16}{'longest read with no seed':>32}")
    for label, method in METHODS.items():
        pos, kept, lens = seed_status(method, ref, var, q2r)
        s_mask = (pos >= SPIKE[0] - 1) & (pos < SPIKE[1])
        d, d0, d1 = longest_seedless_read(pos, kept, lens, L)
        results[label] = (pos, kept)
        print(f"{label:<42}{100 * (~kept[s_mask]).mean():>10.1f}%"
              f"{100 * (~kept[~s_mask]).mean():>15.1f}%"
              f"{d:>12} bases at {d0 + 1:,}-{d1:,} ({gene_at(d0)})")
        win = (pos >= DEL_69_70[0] - 60) & (pos < DEL_69_70[1] + 40)
        print(f"{'':<42}around the 69/70 deletion: {int(kept[win].sum())} of "
              f"{int(win.sum())} seeds preserved")

    # ---------------- plot ----------------
    cmap = LinearSegmentedColormap.from_list("loss", ["#f4f4f4", "#c8102e"])
    n = len(METHODS)
    fig = plt.figure(figsize=(13, 3.2 + 1.1 * n), dpi=200)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.6 + 0.35 * n, 0.9 + 0.45 * n], hspace=0.45)
    top, bot = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    # top: genes, mutations, binned loss per method
    for gname, g0, g1 in GENES:
        color = "#2a6fb0" if gname == "S" else "#9db7d5"
        top.add_patch(plt.Rectangle((g0, n + 1.15), g1 - g0, 0.6, color=color, lw=0))
        if g1 - g0 > 900:
            top.text((g0 + g1) / 2, n + 1.45, gname, ha="center", va="center",
                     fontsize=9, color="white", fontweight="bold")
    top.vlines(muts + 1, n + 0.25, n + 0.95, color="#333333", lw=0.8)
    top.text(-300, n + 0.6, f"{labels[name]} mutations", ha="right", va="center", fontsize=9)
    bins = np.arange(0, L + BIN, BIN)
    for row, (label, (pos, kept)) in enumerate(results.items()):
        y = n - 1 - row
        lost, _ = np.histogram(pos[~kept], bins)
        total, _ = np.histogram(pos, bins)
        frac = np.divide(lost, total, out=np.zeros(len(lost)), where=total > 0)
        for b, f in enumerate(frac):
            top.add_patch(plt.Rectangle((bins[b], y + 0.1), BIN, 0.8,
                                        color=cmap(min(1.0, f / 0.5)), lw=0))
        top.text(-300, y + 0.5, label, ha="right", va="center", fontsize=9)
    top.axvspan(SPIKE[0], SPIKE[1], color="#2a6fb0", alpha=0.06, lw=0)
    top.set_xlim(0, L)
    top.set_ylim(0, n + 1.9)
    top.set_yticks([])
    top.set_xlabel("Position in Wuhan-Hu-1 reference")
    top.set_title(f"Where seeds are lost in {labels[name]} ({name}): fraction of seeds lost "
                  f"per {BIN}-base bin (white 0%, red 50%+)", loc="left", fontsize=11)
    for sp in ["top", "right", "left"]:
        top.spines[sp].set_visible(False)

    # bottom: spike zoom, one tick per seed
    for row, (label, (pos, kept)) in enumerate(results.items()):
        y = n - 1 - row
        m = (pos >= SPIKE[0] - 1) & (pos < SPIKE[1])
        bot.vlines(pos[m & kept] + 1, y + 0.15, y + 0.85, color="#c9c9c9", lw=0.4)
        bot.vlines(pos[m & ~kept] + 1, y + 0.15, y + 0.85, color="#c8102e", lw=0.9)
        bot.text(SPIKE[0] - 60, y + 0.5, label, ha="right", va="center", fontsize=9)
    sm = muts[(muts >= SPIKE[0] - 1) & (muts < SPIKE[1])] + 1
    bot.vlines(sm, n + 0.15, n + 0.75, color="#333333", lw=0.8)
    bot.text(SPIKE[0] - 60, n + 0.45, "mutations", ha="right", va="center", fontsize=9)
    if labels[name] in ("Omicron", "Alpha"):
        bot.axvspan(*DEL_69_70, color="#f2b705", alpha=0.6, lw=0)
        bot.annotate("69/70 deletion\n(PCR S-gene dropout)", xy=(DEL_69_70[0], n + 0.8),
        xytext=(DEL_69_70[0] + 120, n + 1.0), fontsize=8.5,
        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8))
    bot.set_xlim(SPIKE[0], SPIKE[1])
    bot.set_ylim(0, n + 1.9)
    bot.set_yticks([])
    bot.set_xlabel("Position in spike gene (reference coordinates); grey = seed preserved, red = seed lost")
    bot.set_title("Spike gene, seed by seed", loc="left", fontsize=11, pad=10)
    for sp in ["top", "right", "left"]:
        bot.spines[sp].set_visible(False)

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, bbox_inches="tight")
    print(f"\nSaved {a.out}")


if __name__ == "__main__":
    main()