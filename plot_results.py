"""
Draw the four figures of the paper from the saved results.

Run the experiments first (or use make_paper.sh), then:
    python plot_figures.py

Reads from results/paper/:
    retention_all_genomes.csv   (paper_natural.py)   -> Figure 1 coronavirus_conservation
    density_sweep.csv           (paper_natural.py)   -> Figure 2 density_sweep
    spatial_bins.csv, spatial_events.csv, deletion_seeds.csv
                                (paper_spatial.py)   -> Figure 3 spatial_conservation
    fragment_recovery.csv       (paper_recovery.py)  -> Figure 4 fragment_recovery
Writes each figure as .pdf and .png to the same folder.
"""

import csv

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

OUT = "results/paper"
REF_LENGTH = 29903                  # Wuhan-Hu-1
SHOWN = ["BPE", "Min. 5", "Min. 21", "Open 21", "Closed 21"]
ALL_METHODS = ["BPE", "Min. 5", "Min. 7", "Min. 9", "Min. 11", "Min. 21", "Open 21", "Closed 21"]
COLORS = {"BPE": "#222222", "Min. 5": "#D55E00", "Min. 7": "#B38400", "Min. 9": "#009E73",
          "Min. 11": "#56B4E9", "Min. 21": "#0072B2", "Open 21": "#8451A1", "Closed 21": "#CC79A7"}
MARKERS = {"BPE": "o", "Min. 5": "s", "Min. 7": "v", "Min. 9": "^",
           "Min. 11": "P", "Min. 21": "D", "Open 21": "X", "Closed 21": "*"}

# NC_045512.2 genes (zero-based, end-exclusive), from the NCBI GenBank record
GENES = [("ORF1ab", 265, 21555), ("S", 21562, 25384), ("ORF3a", 25392, 26220),
         ("E", 26244, 26472), ("M", 26522, 27191), ("ORF6", 27201, 27387),
         ("ORF7a", 27393, 27759), ("ORF7b", 27755, 27887), ("ORF8", 27893, 28259),
         ("N", 28273, 29533), ("ORF10", 29557, 29674)]
DELETION = (21764, 21770)           # Omicron/Alpha deletion behind S-gene target failure
DETAIL = (21735, 21800)             # window shown in Figure 3C
SPATIAL_GENOMES = {"PZ765866.1": "A  Omicron", "MN996532.2": "B  RaTG13"}
SPATIAL_ROWS = ["Min. 21", "Open 21", "Closed 21", "BPE", "Min. 5"]
SWEEP_GENOMES = {"PZ765866.1": "A  Omicron", "MN996532.2": "B  RaTG13"}
RECOVERY_LENGTH = 150

plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 8.5, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "pdf.fonttype": 42, "ps.fonttype": 42})


def read(name):
    with open(f"{OUT}/{name}") as f:
        return list(csv.DictReader(f))


def tidy(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2, pad=2)
    ax.grid(axis="y", alpha=0.18)


def handles(names):
    return [Line2D([], [], color=COLORS[n], marker=MARKERS[n], lw=0.8, ms=3, label=n) for n in names]


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf")
    fig.savefig(f"{OUT}/{name}.png", dpi=200)
    plt.close(fig)
    print(f"Saved {OUT}/{name}.pdf")


# ------------------------------------------------------------- Figure 1

def figure_retention():
    rows = read("retention_all_genomes.csv")
    sel = {(r["config"], r["accession"]): 100 * float(r["selected_retention"]) for r in rows}
    div, groups = {}, {}
    for r in rows:
        div[r["accession"]] = float(r["divergence_pct"])
        groups.setdefault(r["group"].replace(" (bat)", ""), set()).add(r["accession"])
    order = sorted(groups, key=lambda g: np.mean([div[a] for a in groups[g]]))
    labels = []
    for g in order:
        ds = [div[a] for a in groups[g]]
        name = g.replace("Pangolin CoV", "Pangolin")
        labels.append(f"{name} ({len(ds)})\n{min(ds):.3f}–{max(ds):.3f}%" if len(ds) > 1
                      else f"{name}\n{ds[0]:.2f}%")

    fig, ax = plt.subplots(figsize=(6.5, 2.25))
    fig.subplots_adjust(left=.08, right=.99, top=.82, bottom=.43)
    for name in SHOWN:
        vals = [[sel[name, a] for a in groups[g]] for g in order]
        y = np.array([np.mean(v) for v in vals])
        err = [y - [min(v) for v in vals], [max(v) for v in vals] - y]
        ax.errorbar(range(len(order)), y, yerr=err, color=COLORS[name], marker=MARKERS[name],
                    ms=3, lw=.8, capsize=2)
    n_variants = sum(1 for g in order if len(groups[g]) > 1)
    ax.axvline(n_variants - .5, ls=":", color="gray", lw=.7)      # variants | relatives
    ax.set_ylim(-2, 103)
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel("Selected (%)", labelpad=2)
    ax.set_xticks(range(len(order)), labels, fontsize=8, rotation=30, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", pad=5)
    ax.set_xlim(-.8, len(order) - .35)
    tidy(ax)
    fig.legend(handles=handles(SHOWN), loc="upper center", bbox_to_anchor=(.53, 1), ncol=5,
               frameon=False, columnspacing=1, handlelength=1.1, handletextpad=.35)
    save(fig, "coronavirus_conservation")


# ------------------------------------------------------------- Figure 2

def figure_sweep():
    rows = read("density_sweep.csv")
    for r in rows:
        r["density"] = float(r["density"])
    fig, axs = plt.subplots(1, 3, figsize=(6.5, 1.85))
    fig.subplots_adjust(left=.07, right=.99, top=.73, bottom=.25, wspace=.32)

    def curve(ax, name, column):
        r = sorted((x for x in rows if x["method"] == name), key=lambda x: x["density"])
        ax.plot([x["density"] for x in r], [100 * float(x[column]) for x in r],
                color=COLORS[name], marker=MARKERS[name], ms=2.7, lw=.75)

    for ax, (acc, title) in zip(axs[:2], SWEEP_GENOMES.items()):
        for name in SHOWN:
            curve(ax, name, acc)
        ax.set_title(title, loc="left", fontsize=9, pad=3)
        if acc == "PZ765866.1":
            ax.set_ylim(94, 100.4)
            ax.set_yticks([94, 97, 100])
            ax.text(.98, .06, "expanded scale", ha="right", transform=ax.transAxes, fontsize=8)
        else:
            ax.set_ylim(-2, 102)
            ax.set_yticks([0, 50, 100])
        ax.set_ylabel("Selected (%)", labelpad=1)
    for name in SHOWN:
        curve(axs[2], name, "unique")
    axs[2].set_title("C  Unique in reference", loc="left", fontsize=9, pad=3)
    axs[2].set_ylim(-2, 102)
    axs[2].set_yticks([0, 50, 100])
    axs[2].set_ylabel("Unique (%)", labelpad=1)
    for ax in axs:
        ax.set_xlabel("Reference density", labelpad=2)
        ax.set_xticks([0, .3, .6])
        tidy(ax)
    fig.legend(handles=handles(SHOWN), loc="upper center", bbox_to_anchor=(.53, 1.02), ncol=5,
               frameon=False, columnspacing=1, handlelength=1.1, handletextpad=.35)
    save(fig, "density_sweep")


# ------------------------------------------------------------- Figure 3

def figure_spatial():
    bins = read("spatial_bins.csv")
    events = read("spatial_events.csv")
    seeds = read("deletion_seeds.csv")
    edges = sorted({int(b["bin_start"]) for b in bins}) + [REF_LENGTH]
    width_bin = edges[1] - edges[0]
    focus = max((b for b in bins if b["method"] == "Min. 21" and b["accession"] == "PZ765866.1"
                 and int(b["eligible"])), key=lambda b: float(b["loss"]))["bin_start"]
    focus = int(focus)

    fig = plt.figure(figsize=(6.5, 2.65))
    left, width = .095, .535
    gene = fig.add_axes([left, .86, width, .09])
    gene.set_xlim(0, REF_LENGTH)
    gene.set_ylim(0, 1)
    gene.axis("off")
    for g, a, b in GENES:
        gene.add_patch(Rectangle((a, .05), b - a, .24, color="#237eab" if g == "S" else "#9cb5c5", lw=0))
        if g in ("ORF1ab", "S", "N"):
            gene.text((a + b) / 2, .39, g, ha="center", fontsize=8)
    gene.text(0, .9, "Reference genes", fontsize=9, va="center")

    cmap = plt.get_cmap("YlOrRd").copy()
    cmap.set_bad("#b0b0b0")
    for acc, y in zip(SPATIAL_GENOMES, [.52, .19]):
        ax = fig.add_axes([left, y, width, .21])
        track = fig.add_axes([left, y + .215, width, .05])
        track.set_xlim(0, REF_LENGTH)
        track.set_ylim(0, 2)
        track.axis("off")
        grid = []
        for name in SPATIAL_ROWS:
            row = sorted((b for b in bins if b["accession"] == acc and b["method"] == name),
                         key=lambda b: int(b["bin_start"]))
            grid.append([float(b["loss"]) if int(b["eligible"]) else np.nan for b in row])
        mesh = ax.pcolormesh(edges, range(len(SPATIAL_ROWS) + 1), np.ma.masked_invalid(grid),
                             cmap=cmap, vmin=0, vmax=1)
        for e in events:
            if e["accession"] != acc:
                continue
            kind, s, t = e["kind"], int(e["start"]), int(e["end"])
            if kind == "terminal_unaligned":
                track.axvspan(s, t, color="#b0b0b0")
                ax.axvspan(s, t, color="#b0b0b0", zorder=3)
            elif kind == "substitution":
                track.vlines(s, 0, .8, color="#222222", lw=.35)
            elif kind == "insertion":
                track.vlines(s, 1, 1.9, color="#009E73", lw=.6)
            elif kind == "deletion":
                track.add_patch(Rectangle((s, 1), max(t - s, 6), .9, color="#D55E00", lw=0))
        ax.add_patch(Rectangle((focus, 0), width_bin, len(SPATIAL_ROWS), fill=False, lw=.8,
                               edgecolor="black", linestyle="--", zorder=4))
        ax.set_ylim(len(SPATIAL_ROWS), 0)
        ax.set_xlim(0, REF_LENGTH)
        ax.set_yticks(np.arange(len(SPATIAL_ROWS)) + .5, SPATIAL_ROWS, fontsize=8)
        ax.tick_params(length=0, pad=2)
        ax.set_xticks([0, 10000, 20000, REF_LENGTH], ["0", "10", "20", f"{REF_LENGTH / 1000:.1f}"])
        last = acc == list(SPATIAL_GENOMES)[-1]
        ax.tick_params(axis="x", labelbottom=last)
        if last:
            ax.set_xlabel("Reference position (kb)", labelpad=1)
        ax.text(0, 1.32, SPATIAL_GENOMES[acc], transform=ax.transAxes, fontsize=9,
                weight="bold", va="bottom")
    cax = fig.add_axes([.65, .22, .012, .48])
    cb = fig.colorbar(mesh, cax=cax, ticks=[0, .5, 1])
    cb.ax.tick_params(labelsize=8, length=2, pad=1)
    cb.ax.set_title("Loss", fontsize=8, pad=3)

    colors = {"selected": "#666666", "content only": "#0072B2", "content lost": "#D55E00"}
    ax = fig.add_axes([.79, .24, .195, .55])
    lo, hi = DETAIL
    ax.axvspan(*DELETION, color="#f6cfb7", zorder=0)
    for i, name in enumerate(SPATIAL_ROWS):
        lanes = []                                  # stack overlapping seeds in separate lanes
        for r in sorted((r for r in seeds if r["method"] == name), key=lambda r: int(r["start"])):
            s, t = int(r["start"]), int(r["end"])
            lane = next((j for j, end in enumerate(lanes) if end <= s), len(lanes))
            if lane == len(lanes):
                lanes.append(t)
            else:
                lanes[lane] = t
            ax.hlines(i + .15 + lane * .10, max(s, lo), min(t, hi), color=colors[r["status"]], lw=1.15)
    ax.set_ylim(len(SPATIAL_ROWS), 0)
    ax.set_xlim(lo, hi)
    ax.set_yticks(np.arange(len(SPATIAL_ROWS)) + .4, SPATIAL_ROWS, fontsize=8)
    ax.set_xticks([21740, 21790], ["21,740", "21,790"])
    ax.tick_params(length=2, pad=2)
    ax.set_xlabel("Reference base", labelpad=2)
    ax.set_title("C  Deletion detail", fontsize=9, pad=6)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(.10, .018, "Seed intervals: ", fontsize=8)
    fig.legend(handles=[Line2D([], [], color=c, lw=2, label=k) for k, c in colors.items()],
               loc="lower center", bbox_to_anchor=(.64, -.01), ncol=3, frameon=False, fontsize=8,
               handlelength=1, columnspacing=.8)
    save(fig, "spatial_conservation")


# ------------------------------------------------------------- Figure 4

def figure_recovery():
    rows = [r for r in read("fragment_recovery.csv") if int(r["length"]) == RECOVERY_LENGTH]
    for r in rows:
        for k in ("p", "recovery", "recovery_lo", "recovery_hi", "mean_candidates",
                  "candidates_lo", "candidates_hi"):
            r[k] = float(r[k])
    fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.05))
    fig.subplots_adjust(left=.08, right=.99, bottom=.24, top=.70, wspace=.30)
    for name in ALL_METHODS:
        r = sorted((x for x in rows if x["method"] == name), key=lambda x: x["p"])
        y = np.array([x["recovery"] for x in r])
        err = np.maximum(0, [y - [x["recovery_lo"] for x in r], [x["recovery_hi"] for x in r] - y])
        axs[0].errorbar([100 * x["p"] for x in r], 100 * y, yerr=100 * err, color=COLORS[name],
                        marker=MARKERS[name], ms=3, lw=.75, capsize=1)
        last = r[-1]                                  # highest substitution rate (20%)
        x, yy = last["mean_candidates"], 100 * last["recovery"]
        axs[1].errorbar(x, yy, xerr=[[x - last["candidates_lo"]], [last["candidates_hi"] - x]],
                        yerr=[[yy - 100 * last["recovery_lo"]], [100 * last["recovery_hi"] - yy]],
                        color=COLORS[name], marker=MARKERS[name], ms=4, lw=.6, capsize=1)
    for ax in axs:
        ax.set_ylim(-3, 104)
        ax.set_yticks([0, 50, 100])
        ax.set_ylabel("Recovery (%)", labelpad=2)
        tidy(ax)
    axs[0].set_xlim(-.5, 20.5)
    axs[0].set_xticks([0, 5, 10, 15, 20])
    axs[0].set_xlabel("Substitutions (%)", labelpad=2)
    axs[0].set_title(f"A  {RECOVERY_LENGTH}-base fragments", loc="left", fontsize=9, pad=3)
    axs[1].set_xscale("log")
    axs[1].set_xlim(.07, 1700)
    axs[1].set_xticks([.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1,000"])
    axs[1].set_xlabel("Mean feasible offsets (log scale)", labelpad=2)
    axs[1].set_title("B  At 20% substitutions", loc="left", fontsize=9, pad=3)
    fig.legend(handles=handles(ALL_METHODS), loc="upper center", bbox_to_anchor=(.53, 1.03), ncol=4,
               frameon=False, columnspacing=1.5, handlelength=1.1, handletextpad=.4)
    save(fig, "fragment_recovery")


if __name__ == "__main__":
    figure_retention()
    figure_sweep()
    figure_spatial()
    figure_recovery()