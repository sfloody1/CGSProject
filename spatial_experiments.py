"""
Data for Figure 3 of the paper (spatial_conservation): where along the genome
seeds are lost in Omicron and RaTG13, plus a close-up of the Omicron spike
deletion. Also prints the spike-versus-elsewhere numbers quoted in the text.

Run from the project folder:   python paper_spatial.py
Outputs go to results/paper/:
    spatial_bins.csv     fraction of seeds lost per 500-base bin
    spatial_events.csv   substitutions, insertions, deletions, unaligned ends
    deletion_seeds.csv   every seed overlapping the Omicron deletion window
Draw the figure with plot_figures.py.
"""

import csv
import os

import numpy as np

import paper_common_settings as pc

GENOMES = {"PZ765866.1": "A  Omicron", "MN996532.2": "B  RaTG13"}
ROWS = ["Min. 21", "Open 21", "Closed 21", "BPE", "Min. 5"]
BIN = 500
SPIKE = (21562, 25384)
DETAIL = (21735, 21800)            # window around the Omicron deletion (Figure 3C)


def main():
    os.makedirs(pc.OUT, exist_ok=True)
    seqs = pc.read_fasta()
    ref = seqs[pc.REF]
    L = len(ref)
    edges = list(range(0, L, BIN)) + [L]

    status, events = {}, {}
    for a in GENOMES:
        r2q, q2r = pc.load_map(a)
        support = pc.aligned_support(r2q)
        events[a] = pc.mutation_events(ref, seqs[a], r2q, q2r)
        for name in ROWS:
            cfg = pc.CONFIGS[name]
            status[a, name] = pc.seed_status(pc.select(ref, cfg, ref), pc.select(seqs[a], cfg, ref),
                                             seqs[a], r2q, q2r, support)

    # 
    bins_out = []
    for a, title in GENOMES.items():
        print(title.split()[-1])
        for name in ROWS:
            rows = status[a, name]
            spike = [r for r in rows if SPIKE[0] <= r[0] < SPIKE[1]]
            rest = [r for r in rows if not SPIKE[0] <= r[0] < SPIKE[1]]
            kept_s, kept_r = sum(r[3] for r in spike), sum(r[3] for r in rest)
            ctx = sum(r[2] and not r[3] for r in spike)
            total = pc.retention(rows)
            print(f"  {name:<10} lost genome-wide {100 * (1 - total['selected_retention']):5.2f}%   "
                  f"spike kept {kept_s}/{len(spike)} ({100 * kept_s / len(spike):.2f}%)   "
                  f"elsewhere kept {kept_r}/{len(rest)} ({100 * kept_r / len(rest):.2f}%)   "
                  f"spike content-but-not-selected {ctx}")
            for lo, hi in zip(edges[:-1], edges[1:]):
                inbin = [r for r in rows if lo <= r[0] < hi]
                lost = sum(not r[3] for r in inbin)
                bins_out.append(dict(accession=a, method=name, bin_start=lo, eligible=len(inbin), lost=lost,
                                     loss=lost / len(inbin) if inbin else float("nan")))
    with open(f"{pc.OUT}/spatial_bins.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(bins_out[0]))
        w.writeheader()
        w.writerows(bins_out)
    worst = max((b for b in bins_out if b["method"] == "Min. 21" and b["accession"] == "PZ765866.1"),
                key=lambda b: b["loss"] if b["eligible"] else -1)
    print(f"Highest-loss Omicron Min. 21 bin starts at {worst['bin_start']}: "
          f"{worst['lost']}/{worst['eligible']} lost")

    #  data for the figure
    with open(f"{pc.OUT}/spatial_events.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["accession", "kind", "start", "end"])
        for a in GENOMES:
            for kind, s, e in events[a]:
                w.writerow([a, kind, s, e])
    lo, hi = DETAIL
    with open(f"{pc.OUT}/deletion_seeds.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["method", "start", "end", "status"])
        for name in ROWS:
            for s, e, content, selected in sorted(r for r in status["PZ765866.1", name] if r[0] < hi and r[1] > lo):
                w.writerow([name, s, e, "selected" if selected else "content only" if content else "content lost"])
    print(f"\nSaved spatial_bins.csv, spatial_events.csv and deletion_seeds.csv to {pc.OUT}/")


if __name__ == "__main__":
    main()