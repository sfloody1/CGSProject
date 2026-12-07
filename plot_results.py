"""
Plot evaluate.py's results: one figure per method, saved to plots/.

Each figure shows, for every variant genome, the fraction of the reference's
selections it preserves (robustness). The method's reference-genome stats
(density, gap CV, max gap) go in the subtitle.

"""

import os
import re

import matplotlib.pyplot as plt
import numpy as np

from evaluate import (FASTA, REF, build_methods, density, gap_stats,
                      read_fasta, robustness, selections_by_position)

OUT_DIR = "plots"
BAR = "#2a78d6"
TEXT = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e4e3df"
LABEL_BELOW = 0.9   # print the value only on bars that stand out


def evaluate_all():
    """Return {method: {"density", "cv", "max_gap", "robustness": {variant: value}}}."""
    seqs = read_fasta(FASTA)
    ref = seqs[REF]
    variants = [name for name in seqs if name != REF]
    q2r = {name: np.load(f"maps/{name}.npz")["query_to_ref"] for name in variants}

    results = {}
    for method_name, method in build_methods(ref).items():
        ref_sel = selections_by_position(method(ref))
        ref_pos = sorted(ref_sel)
        cv, max_gap = gap_stats(ref_pos)
        results[method_name] = {
            "density": density(ref_pos, len(ref)),
            "cv": cv,
            "max_gap": max_gap,
            "robustness": {
                name: robustness(ref_sel,
                                 selections_by_position(method(seqs[name])),
                                 q2r[name])
                for name in variants
            },
        }
    return results


def plot_method(method_name, r, path):
    names = list(r["robustness"])
    values = [r["robustness"][n] for n in names]
    y = np.arange(len(names))

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.barh(y, values, height=0.6, color=BAR)

    # Same 0-1 scale on every figure so the methods can be compared by eye.
    ax.set_xlim(0, 1.08)
    ax.set_yticks(y, names)
    ax.invert_yaxis()                      # keep the FASTA order top to bottom
    ax.set_xlabel("Fraction of reference selections preserved", color=MUTED)

    for yi, v in zip(y, values):
        if v < LABEL_BELOW:
            ax.text(v + 0.01, yi, f"{v:.2f}", va="center", fontsize=9, color=TEXT)

    ax.set_title(method_name, loc="left", fontsize=13, color=TEXT, pad=22)
    ax.text(0, 1.02, f"density {r['density']:.3f}   ·   gap CV {r['cv']:.2f}   ·   "
                     f"max gap {r['max_gap']}",
            transform=ax.transAxes, fontsize=9, color=MUTED)

    ax.grid(axis="x", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=MUTED, length=0)

    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    for method_name, r in evaluate_all().items():
        slug = re.sub(r"[^a-z0-9]+", "_", method_name.lower()).strip("_")
        path = f"{OUT_DIR}/{slug}.png"
        plot_method(method_name, r, path)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
