"""
This script compares minimizers, syncmers and BPE at MATCHED DENSITY.

  1. Calibrate: sweep each method's density knob (w, s or number of merges),
     run it on every genome, and record density, spacing, specificity and
     robustness for every setting.
  2. Match: for each target density, pick each method's setting whose density
     on the reference is closest to the target.
  3. Report: a table and plots of the matched settings

Outputs in results/:
    calibration.csv            every setting of every method
    matched.csv                the setting chosen for each target density
    matched_robustness_<d>.png robustness vs genome, one line per method
    tradeoff.png               trade-off curves across all settings
"""

import csv
import os
from collections import Counter, defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from minimizer import minimizers
from syncmer import syncmers
import bpe

FASTA = "covid_genomes/ncbi_dataset/data/genomic.fna"
REF = "NC_045512.2"
DIVERGENCE_TSV = "divergence.tsv"
MAPS_DIR = "maps"
OUT = "results"
_ALL_MERGES = None
BPE_TRAIN = None      

K = 21                    # k-mer length for minimizers and syncmers
TARGETS = [0.21, 0.18, 0.10]    
TOLERANCE = 0.10          # a setting "matches" if within 10% of the target

ORDER = ["Delta", "Alpha", "Beta", "Omicron", "BANAL-20-52 (bat)", "RaTG13 (bat)",
         "RpYN06 (bat)", "Pangolin CoV", "ZC45 (bat)", "SARS-CoV-1"]


# Methods: Each takes one parameter and returns seq -> list of tuples
# whose first item is a 0-based position and second item is the k-mer/token.

def minimizer_method(w):
    return lambda seq: minimizers(seq, K, w)

def closed_syncmer_method(s):
    # Closed = smallest s-mer at the start OR the end of the k-mer, which is
    # exactly the union of open syncmers at t=0 and t=K-s.
    def run(seq):
        return sorted(set(syncmers(seq, K, s, t=0)) | set(syncmers(seq, K, s, t=K - s)))
    return run

def open_syncmer_method(s):
    t = (K - s) // 2      # smallest s-mer in the middle: the best open setting
    return lambda seq: syncmers(seq, K, s, t=t)    

def to_rna(seq):
    return seq.replace("T", "U")

def bpe_method(num_merges):
    "Train once with the largest merge count, then use the first n merges."
    global _ALL_MERGES
    if _ALL_MERGES is None:
        largest = max(SWEEPS["BPE"][2])
        print(f"  training BPE once with up to {largest} merges...")
        _ALL_MERGES = bpe.train(to_rna(BPE_TRAIN), largest)
        print(f"  learned {len(_ALL_MERGES)} merges")
    merges = _ALL_MERGES[:num_merges]
    return lambda seq: bpe.encode(to_rna(seq), merges)


# name -> (method, parameter name, values to sweep)
SWEEPS = {
    "Minimizers":      (minimizer_method, "w", [2, 3, 4, 5, 6, 8, 10, 12, 15, 19, 25]),
    "Closed syncmers": (closed_syncmer_method, "s", list(range(2, K - 2))),
    "Open syncmers":   (open_syncmer_method, "s", list(range(5, K))),
    "BPE":             (bpe_method, "merges", [64, 128, 256, 512, 1024, 2048, 4096]),
    "Minimizers k=5":  (lambda w: (lambda seq: minimizers(seq, 5, w)), "w", [4, 5, 6, 7, 8, 9, 10, 12]),
}

STYLE = {
    "Minimizers":      ("#2a6fb0", "o", "-"),
    "Closed syncmers": ("#d1762b", "s", "-"),
    "Open syncmers":   ("#3a9d5d", "D", "-"),
    "BPE":             ("#7a7a7a", "^", "--"),
    "Minimizers k=5":  ("#9b59b6", "v", ":"),
}


def read_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name:
        seqs[name] = "".join(parts).upper()
    return seqs


def read_labels(path):
    labels, divergence = {}, defaultdict(list)
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            labels[row["accession"]] = row["label"]
            divergence[row["label"]].append(float(row["percent_divergence"]))
    return labels, {k: float(np.mean(v)) for k, v in divergence.items()}


def by_position(selections):
    return {t[0]: t[1] for t in selections}


def robustness(ref_sel, var_sel, query_to_ref):
    """Fraction of reference selections found at the same place with the same sequence."""
    mapped = {int(query_to_ref[p]): u for p, u in var_sel.items()
              if p < len(query_to_ref) and query_to_ref[p] != -1}
    return sum(1 for p, u in ref_sel.items() if mapped.get(p) == u) / len(ref_sel)


def evaluate(method, seqs, maps, labels):
    ref = seqs[REF]
    ref_sel = by_position(method(ref))
    pos = np.array(sorted(ref_sel))
    gaps = np.diff(pos)
    counts = Counter(ref_sel.values())
    row = {
        "density": len(pos) / len(ref),
        "mean_len": float(np.mean([len(u) for u in ref_sel.values()])),
        "gap_cv": float(gaps.std() / gaps.mean()),
        "max_gap": int(gaps.max()),
        "specificity": sum(counts[u] == 1 for u in ref_sel.values()) / len(ref_sel),
    }
    per_group = defaultdict(list)
    for name, q2r in maps.items():
        r = robustness(ref_sel, by_position(method(seqs[name])), q2r)
        row[f"rob_{name}"] = r
        per_group[labels[name]].append(r)
    for group in ORDER:
        if group in per_group:
            row[f"rob[{group}]"] = float(np.mean(per_group[group]))
    return row


def plot_matched(chosen, target, divergence, path):
    groups = [g for g in ORDER if g in divergence]
    fig, ax = plt.subplots(figsize=(13, 5.2), dpi=200)
    x = range(len(groups))
    for row in chosen:
        c, m, ls = STYLE[row["method"]]
        label = (f"{row['method']} ({row['param']}={row['value']}), "
                 f"density {row['density']:.3f}, mean length {row['mean_len']:.1f}")
        ax.plot(x, [row[f"rob[{g}]"] for g in groups], marker=m, linestyle=ls,
                color=c, lw=2.2, ms=7, label=label)
    ax.set_xticks(list(x))
    ax.set_xticklabels([f"{g}\n{divergence[g]:.2g}%" for g in groups], fontsize=10)
    ax.set_xlabel("Genome (difference from Wuhan-Hu-1 reference)", fontsize=11)
    ax.set_ylabel("Fraction of reference seeds preserved", fontsize=11)
    ax.set_ylim(0, 1.03)
    ax.grid(axis="y", alpha=0.3)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    ax.set_title(f"Seed robustness at matched density (target {target})", fontsize=13, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_tradeoff(rows, path):
    panels = [("rob[Omicron]", "Seeds preserved: Omicron"),
              ("rob[Pangolin CoV]", "Seeds preserved: Pangolin CoV"),
              ("specificity", "Specificity (seeds unique in reference)")]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), dpi=200)
    for ax, (key, title) in zip(axes, panels):
        for method in SWEEPS:
            pts = sorted((r["density"], r[key]) for r in rows
                         if r["method"] == method and key in r)
            if not pts:
                continue
            c, m, ls = STYLE[method]
            ax.plot(*zip(*pts), marker=m, linestyle=ls, color=c, lw=1.8, ms=5, label=method)
        for t in TARGETS:
            ax.axvline(t, color="#bbbbbb", lw=1, ls=":")
        ax.set_title(title, fontsize=11, loc="left")
        ax.set_xlabel("Density (selected positions per base)")
        ax.set_ylim(0, 1.03)
        ax.grid(alpha=0.3)
        for s in ["top", "right"]:
            ax.spines[s].set_visible(False)
    axes[0].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    global BPE_TRAIN
    os.makedirs(OUT, exist_ok=True)
    seqs = read_fasta(FASTA)
    labels, divergence = read_labels(DIVERGENCE_TSV)
    maps = {name: np.load(os.path.join(MAPS_DIR, f"{name}.npz"))["query_to_ref"]
            for name in seqs if name != REF and name in labels}
    BPE_TRAIN = seqs[REF]   

    # 1. Calibrate
    rows = []
    for method, (factory, param, values) in SWEEPS.items():
        print(f"\n{method}: sweeping {param} = {values}")
        for v in values:
            try:
                row = evaluate(factory(v), seqs, maps, labels)
            except Exception as e:   
                print(f"  {param}={v}: FAILED ({e!r})")
            row.update(method=method, param=param, value=v)
            rows.append(row)
            print(f"  {param}={v:<5} density={row['density']:.3f}  "
                  f"len={row['mean_len']:.1f}  spec={row['specificity']:.3f}  "
                  f"RaTG13={row.get('rob[RaTG13 (bat)]', float('nan')):.3f}")

    write_csv(rows, os.path.join(OUT, "calibration.csv"))

    # 2. Match
    matched = []
    for target in TARGETS:
        print(f"\n=== Target density {target} ===")
        chosen = []
        for method in SWEEPS:
            cands = [r for r in rows if r["method"] == method]
            if not cands:
                continue
            best = min(cands, key=lambda r: abs(np.log(r["density"] / target)))
            err = best["density"] / target - 1
            ok = abs(err) <= TOLERANCE
            print(f"  {method:<16} {best['param']}={best['value']:<5} "
                  f"density={best['density']:.3f} ({err:+.0%})"
                  + ("" if ok else "  NOT MATCHED, excluded from plot"))
            if ok:
                chosen.append(best)
            matched.append(dict(best, target=target, within_tolerance=ok))
        if chosen:
            plot_matched(chosen, target, divergence,
                         os.path.join(OUT, f"matched_robustness_{target}.png"))
            print("  " + "  ".join(f"{g}" for g in ORDER))
            for r in chosen:
                print(f"  {r['method']:<16}" + "".join(
                    f"{r.get(f'rob[{g}]', float('nan')):>9.3f}" for g in ORDER))

    write_csv(matched, os.path.join(OUT, "matched.csv"))
    plot_tradeoff(rows, os.path.join(OUT, "tradeoff.png"))


def write_csv(rows, path):
    if not rows:
        return
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    first = ["target", "within_tolerance", "method", "param", "value", "density",
             "mean_len", "gap_cv", "max_gap", "specificity"]
    keys = [k for k in first if k in keys] + [k for k in keys if k not in first]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()