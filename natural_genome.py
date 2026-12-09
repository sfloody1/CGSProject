"""
Natural-genome results of the paper:

  Table 1   matched configurations: density, mean seed length, spacing
  Table 2   selected-seed retention in the six divergent relatives
  and the data behind
  Figure 1  selected-seed retention across all genomes  -> retention_all_genomes.csv
  Figure 2  parameter sweep: retention and uniqueness   -> density_sweep.csv

Run from the project folder:   python paper_natural.py
Outputs go to results/paper/
"""

import csv
import os

import numpy as np

import paper_common_settings as pc

# Parameter sweep for Figure 2 (same grid as evaluate_matched_density.py)
SWEEP = {
    "BPE":       [dict(method="bpe", merges=min(m, 950)) for m in [64, 128, 256, 512, 1024, 2048, 4096]],
    "Min. 5":    [dict(method="minimizer", k=5, w=w) for w in [4, 5, 6, 7, 8, 9, 10, 12]],
    "Min. 21":   [dict(method="minimizer", k=21, w=w) for w in [2, 3, 4, 5, 6, 8, 10, 12, 15, 19, 25]],
    "Open 21":   [dict(method="open_syncmer", k=21, s=s, t=(21 - s) // 2) for s in range(5, 21)],
    "Closed 21": [dict(method="closed_syncmer", k=21, s=s) for s in range(2, 19)],
}
SWEEP_GENOMES = {"PZ765866.1": "A  Omicron", "MN996532.2": "B  RaTG13"}


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    os.makedirs(pc.OUT, exist_ok=True)
    seqs = pc.read_fasta()
    ref = seqs[pc.REF]
    labels = pc.read_divergence()
    maps = {a: pc.load_map(a) for a in labels}
    # group label from divergence.tsv, exact divergence recomputed from the maps
    div = {a: (labels[a][0], pc.divergence(ref, seqs[a], *maps[a])) for a in labels}
    genomes = sorted(div, key=lambda a: div[a][1])
    support = {a: pc.aligned_support(maps[a][0]) for a in genomes}
    counts = pc.ReferenceCounts(ref)

    # Table 1: configuration properties on the reference
    table1 = []
    for name in pc.PRIMARY:
        seeds = pc.select(ref, pc.CONFIGS[name], ref)
        cv, max_gap = pc.gap_stats(seeds)
        table1.append(dict(method=name, config=pc.CONFIGS[name],
                           density=round(len(seeds) / len(ref), 5),
                           mean_length=round(float(np.mean([len(t) for _, t in seeds])), 2),
                           gap_cv=cv, max_gap=max_gap,
                           unique_in_reference=round(pc.uniqueness(seeds, counts), 4)))
    write_csv(f"{pc.OUT}/table1_configurations.csv", table1)
    print("Table 1")
    for r in table1:
        print(f"  {r['method']:<10} density {r['density']:.3f}  length {r['mean_length']:5.2f}  "
              f"gap CV {r['gap_cv']:.2f}  max gap {r['max_gap']}")

    # retention of every configuration in every genome
    rows = []
    for name, cfg in pc.CONFIGS.items():
        ref_seeds = pc.select(ref, cfg, ref)
        for a in genomes:
            r2q, q2r = maps[a]
            status = pc.seed_status(ref_seeds, pc.select(seqs[a], cfg, ref), seqs[a], r2q, q2r, support[a])
            rows.append(dict(config=name, accession=a, group=div[a][0], divergence_pct=div[a][1],
                             **pc.retention(status)))
        print(f"  retention done: {name}")
    write_csv(f"{pc.OUT}/retention_all_genomes.csv", rows)

    def sel(name, a):
        return next(r["selected_retention"] for r in rows if r["config"] == name and r["accession"] == a)

    #  Table 2: divergent relatives at both densities
    relatives = [a for a in genomes if div[a][1] > 1]
    cols = ["Min. 21", "Open 21", "Closed 21", "Min. 21 (0.18)", "Open 21 (0.18)", "Closed 21 (0.18)"]
    tex = [r"\begin{tabular}{lrrrrrrr}", r"\toprule",
           r" & & \multicolumn{3}{c}{Target 0.21} & \multicolumn{3}{c}{Target 0.18} \\",
           r"\cmidrule(lr){3-5}\cmidrule(lr){6-8}",
           r"Genome & Div. (\%) & Min. & Open & Closed & Min. & Open & Closed \\", r"\midrule"]
    print("\nTable 2 (selected retention)")
    for a in relatives:
        vals = [f"{sel(c, a):.3f}" for c in cols]
        label = div[a][0].replace(" (bat)", "")
        tex.append(f"{label} & {div[a][1]:.2f} & " + " & ".join(vals) + r" \\")
        print(f"  {label:<13} {div[a][1]:6.2f}  " + "  ".join(vals))
    tex += [r"\bottomrule", r"\end{tabular}"]
    with open(f"{pc.OUT}/table2_robustness.tex", "w") as f:
        f.write("\n".join(tex) + "\n")

    sweep_rows = []
    for name, cfgs in SWEEP.items():
        for cfg in cfgs:
            ref_seeds = pc.select(ref, cfg, ref)
            row = dict(method=name, config=cfg, density=len(ref_seeds) / len(ref),
                       unique=pc.uniqueness(ref_seeds, counts))
            for a in SWEEP_GENOMES:
                r2q, q2r = maps[a]
                status = pc.seed_status(ref_seeds, pc.select(seqs[a], cfg, ref), seqs[a], r2q, q2r, support[a])
                row[a] = pc.retention(status)["selected_retention"]
            sweep_rows.append(row)
        print(f"  sweep done: {name}")
    write_csv(f"{pc.OUT}/density_sweep.csv", sweep_rows)

    print(f"\nSaved tables and CSVs to {pc.OUT}/  (figures: python plot_figures.py)")


if __name__ == "__main__":
    main()