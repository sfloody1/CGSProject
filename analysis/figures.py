"""Generate the evidence-linked results package from saved CSVs only.

AI assistance: Codex wrote this aggregation/plotting script. It does not import
the experiment's metric functions, rerun selectors, or alter experimental data.
Run: MPLCONFIGDIR=/tmp/cgs-mpl python3 figures.py --results results/final --output figures/final
"""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "cgs-mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
import numpy as np


ORDER = ["minimizer_low", "syncmer_low", "bpe_low", "minimizer_short"]
STYLES = {
    "minimizer_low": ("Minimizer (k=21)", "#0077BB", "o"),
    "syncmer_low": ("Open syncmer (k=21)", "#009988", "s"),
    "bpe_low": ("BPE (128 merges)", "#EE7733", "^"),
    "minimizer_short": ("Minimizer (k=3)", "#000000", "D"),
}
CONDITION_LABELS = {0: "None", 1: "S 0.5%", 2: "S 4%", 3: "S 20%", 4: "I 1%", 5: "D 1%"}
SKILL_ROOT = "/Users/kurtisyoon/.codex/plugins/cache/ars-codex/ars-codex/3.24.5+codex.1/skills/academic-research-suite"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    def value(s):
        if s == "":
            return None
        try:
            return int(s)
        except ValueError:
            try:
                return float(s)
            except ValueError:
                return s
    with Path(path).open() as handle:
        return [{k: value(v) for k, v in row.items()} for row in csv.DictReader(handle)]


def write_csv(path, rows):
    if not rows:
        raise ValueError(f"Empty figure source: {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def group(rows, keys):
    grouped = defaultdict(list)
    for row in rows:
        grouped[tuple(row[k] for k in keys)].append(row)
    return grouped


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def summarize_queries(rows, keys):
    result = []
    for key, members in sorted(group(rows, keys).items()):
        row = dict(zip(keys, key))
        n = len(members)
        row.update(query_count=n, query_seed_count=sum(x["query_seed_count"] for x in members),
                   callable_bases=sum(x["callable_bases"] for x in members))
        row["query_density"] = ratio(row["query_seed_count"], row["callable_bases"])
        for metric in ("informative", "any_correct", "no_seed", "no_hit"):
            row[f"{metric}_numerator"] = sum(x[metric] for x in members)
            row[f"{metric}_fraction"] = row[f"{metric}_numerator"] / n
        for metric in ("hit_pairs", "candidate_positions"):
            values = [x[metric] for x in members]
            row[f"{metric}_sum"] = sum(values)
            row[f"{metric}_mean"] = float(np.mean(values))
            row[f"{metric}_median"] = float(np.median(values))
            row[f"{metric}_p95"] = float(np.percentile(values, 95, method="linear"))
        row["correct_hits"] = sum(x["correct_hits"] for x in members)
        row["informative_hits"] = sum(x["informative_hits"] for x in members)
        if "baseline_count" in members[0]:
            for metric in ("baseline_count", "content_surviving", "selected_surviving", "start_preserved"):
                row[metric] = sum(x[metric] for x in members)
            row["content_retention"] = ratio(row["content_surviving"], row["baseline_count"])
            row["selected_retention"] = ratio(row["selected_surviving"], row["baseline_count"])
            row["conditional_reselection"] = ratio(row["selected_surviving"], row["content_surviving"])
        for field in ("kind", "p", "divergence", "whole_divergence", "method", "budget"):
            if field in members[0]:
                if len({x[field] for x in members}) != 1:
                    raise ValueError(f"Inconsistent group field {field}")
                row[field] = members[0][field]
        result.append(row)
    return result


def survival_by_length(rows):
    result = []
    keys = ("config_id", "replicate_seed", "condition_id", "length")
    for key, members in sorted(group(rows, keys).items()):
        rec = dict(zip(keys, key))
        rec.update(kind=members[0]["kind"], p=members[0]["p"])
        for field in ("baseline_count", "content_surviving", "selected_surviving", "start_preserved"):
            rec[field] = sum(x[field] for x in members)
        rec["content_retention"] = ratio(rec["content_surviving"], rec["baseline_count"])
        rec["selected_retention"] = ratio(rec["selected_surviving"], rec["baseline_count"])
        rec["conditional_reselection"] = ratio(rec["selected_surviving"], rec["content_surviving"])
        rec["content_expectation"] = ((1 - rec["p"]) ** rec["length"]
                                      if rec["kind"] in ("none", "substitution") else None)
        result.append(rec)
    return result


def length_anchor_recovery(query_length_rows, query_summaries):
    """Missing length rows are zero hits; the denominator is ALL group queries."""
    groups = group(query_length_rows, ("config_id", "replicate_seed", "condition_id", "length"))
    lengths = sorted({row["length"] for row in query_length_rows if row["config_id"] == "bpe_low"})
    result = []
    for summary in query_summaries:
        if summary["config_id"] != "bpe_low":
            continue
        for length in lengths:
            members = groups.get((summary["config_id"], summary["replicate_seed"], summary["condition_id"], length), [])
            query_ids = [r["query_id"] for r in members]
            if len(query_ids) != len(set(query_ids)):
                raise ValueError("Repeated query/length row would inflate fragment recovery")
            any_n = sum(r["correct_hits"] > 0 for r in members)
            informative_n = sum(r["informative_hits"] > 0 for r in members)
            n = summary["query_count"]
            result.append(dict(config_id=summary["config_id"], replicate_seed=summary["replicate_seed"],
                condition_id=summary["condition_id"], p=summary["p"], length=length,
                query_count=n, queries_with_this_length=len(members), any_correct_numerator=any_n,
                informative_numerator=informative_n, any_correct_fraction=any_n / n,
                informative_fraction=informative_n / n,
                query_seed_count=sum(r["query_seed_count"] for r in members),
                full_frequency_sum=sum(r["full_frequency_sum"] for r in members),
                index_frequency_sum=sum(r["index_frequency_sum"] for r in members)))
    return result


def reference_frequency_summary(rows):
    result = []
    for (config, length), members in sorted(group(rows, ("config_id", "length")).items()):
        counts = np.array([r["selected_occurrences"] for r in members], dtype=int)
        row = dict(config_id=config, length=length, selected_occurrences=int(counts.sum()),
                   unique_occurrences=sum(r["selected_occurrences"] for r in members if r["full_frequency"] == 1))
        for metric in ("full_frequency", "index_frequency"):
            values = np.repeat([r[metric] for r in members], counts)
            row[f"{metric}_sum"] = int(values.sum())
            row[f"{metric}_mean"] = float(values.mean())
            for pct in (10, 50, 90):
                row[f"{metric}_p{pct}"] = float(np.percentile(values, pct, method="linear"))
        result.append(row)
    return result


def setup_style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
        "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 8,
        "ytick.labelsize": 8, "legend.fontsize": 8, "figure.dpi": 150,
        "savefig.dpi": 300, "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "lines.linewidth": 1.2})


def save_figure(fig, out, name):
    fig.savefig(out / f"{name}.pdf", metadata={"Creator": "CGSProject figures.py", "CreationDate": None, "ModDate": None})
    fig.savefig(out / f"{name}.png", dpi=300)
    plt.close(fig)


def method_legend(fig, ids):
    handles = [Line2D([], [], color=STYLES[c][1], marker=STYLES[c][2], markersize=4,
                      markerfacecolor="none" if STYLES[c][2] in ("s", "D") else STYLES[c][1],
                      label=STYLES[c][0]) for c in ids]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0),
               ncol=2, frameon=False, handlelength=1.5, columnspacing=1.6)


def replicated(ax, rows, xkey, ykey, color, marker, linestyle="-", label=None):
    groups = group(rows, (xkey,))
    xs = sorted(key[0] for key in groups)
    means = []
    for x in xs:
        values = [r[ykey] for r in groups[(x,)] if r[ykey] is not None]
        center = float(np.mean(values))
        means.append(center)
        ax.plot([x] * len(values), values, linestyle="none", marker=marker,
                markersize=2.8, alpha=0.4, color=color,
                markerfacecolor="none" if marker in ("s", "D") else color)
        ax.errorbar(x, center, yerr=[[center - min(values)], [max(values) - center]],
                    fmt="none", ecolor=color, capsize=2, linewidth=0.9)
    ax.plot(xs, means, marker=marker, color=color, linestyle=linestyle,
            markersize=4, label=label,
            markerfacecolor="none" if marker in ("s", "D") else color)


def fraction_axis(ax, label):
    ax.set_ylim(-0.025, 1.045)
    ax.set_yticks([0, 0.5, 1])
    ax.set_ylabel(label)


def real_axis(ax, rows):
    xs = [r["divergence"] * 100 for r in rows]
    ax.set_xscale("log")
    ax.set_xlim(min(xs) * 0.7, max(xs) * 1.25)
    ticks = [x for x in (0.03, 0.1, 0.3, 1, 3, 10, 30) if min(xs) * 0.7 <= x <= max(xs) * 1.25]
    ax.set_xticks(ticks, [str(x) for x in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Alignment divergence (%) · log")


def figure_one(out, sim, real, ids):
    fig, axes = plt.subplots(2, 2, figsize=(6.5, 4.8))
    method_legend(fig, ids)
    for i, metric in enumerate(("content_retention", "selected_retention")):
        title = "content" if i == 0 else "selected seeds"
        axes[i, 0].set_title(f"{'AC'[i]}. Simulated {title}", loc="left")
        axes[i, 1].set_title(f"{'BD'[i]}. Real {title}", loc="left")
        for config in ids:
            label, color, marker = STYLES[config]
            s = [dict(r, mutation_percent=r["p"] * 100) for r in sim if r["config_id"] == config and r["kind"] in ("none", "substitution")]
            replicated(axes[i, 0], s, "mutation_percent", metric, color, marker)
            r = [r for r in real if r["config_id"] == config and r["view"] == "all"]
            axes[i, 1].scatter([x["divergence"] * 100 for x in r], [x[metric] for x in r],
                               facecolors="none" if marker in ("s", "D") else color,
                               edgecolors=color, marker=marker, s=19, alpha=0.85)
        axes[i, 0].set_xscale("symlog", linthresh=0.5)
        axes[i, 0].set_xticks([0, 0.5, 4, 20], ["0", "0.5", "4", "20"])
        axes[i, 0].minorticks_off()
        axes[i, 0].set_xlabel("Substitution probability (%) · symlog")
        real_axis(axes[i, 1], real)
        for ax in axes[i]:
            fraction_axis(ax, "Retained baseline seeds (fraction)")
    fig.subplots_adjust(left=0.095, right=0.985, bottom=0.105, top=0.83, wspace=0.33, hspace=0.52)
    save_figure(fig, out, "figure01_retention")


def figure_two(out, sim, real, ids):
    fig, axes = plt.subplots(3, 2, figsize=(6.5, 6.3))
    method_legend(fig, ids)
    fields = [("informative_fraction", "Informative anchor", "Query recovery (fraction)"),
              ("any_correct_fraction", "Any correct anchor", "Query recovery (fraction)"),
              ("hit_pairs_mean", "Exact candidate burden", "Exact pair hits / query")]
    for i, (field, title, ylabel) in enumerate(fields):
        axes[i, 0].set_title(f"{'ACE'[i]}. Simulation: {title.lower()}", loc="left")
        axes[i, 1].set_title(f"{'BDF'[i]}. Real: {title.lower()}", loc="left")
        for j, config in enumerate(ids):
            _, color, marker = STYLES[config]
            members = [r for r in sim if r["config_id"] == config]
            for condition in range(6):
                vals = [r[field] for r in members if r["condition_id"] == condition]
                x = condition + (j - (len(ids) - 1) / 2) * 0.13
                mean = float(np.mean(vals))
                face = "none" if marker in ("s", "D") else color
                axes[i, 0].plot([x] * len(vals), vals, marker=marker, linestyle="none", markersize=2.5, alpha=0.4, color=color, markerfacecolor=face)
                axes[i, 0].errorbar(x, mean, yerr=[[mean-min(vals)], [max(vals)-mean]], fmt=marker, color=color, markerfacecolor=face, markersize=4, capsize=2)
            members = [r for r in real if r["config_id"] == config and r["view"] == "all"]
            axes[i, 1].scatter([r["divergence"] * 100 for r in members], [r[field] for r in members], facecolors="none" if marker in ("s", "D") else color, edgecolors=color, marker=marker, s=19, alpha=0.85)
        axes[i, 0].set_xticks(range(6), [CONDITION_LABELS[k] for k in range(6)], rotation=25, ha="right")
        axes[i, 0].set_xlabel("Mutation condition (S / I / D)")
        real_axis(axes[i, 1], real)
        for ax in axes[i]:
            if i < 2:
                fraction_axis(ax, ylabel)
            else:
                ax.set_yscale("symlog", linthresh=1)
                ax.set_ylabel(ylabel + " · symlog")
                ax.set_ylim(0, max(r[field] for r in sim + real) * 2)
    fig.subplots_adjust(left=0.10, right=0.985, bottom=0.12, top=0.87, wspace=0.36, hspace=0.85)
    save_figure(fig, out, "figure02_anchor_usefulness")


def figure_three(out, survival, frequencies, sim, length_recovery, ids):
    fig, axes = plt.subplots(2, 2, figsize=(6.5, 6.4))
    a, b, c, d = axes.flat
    conditions = [(0.04, "#0077BB", "o"), (0.20, "#EE7733", "s")]
    a.set_title("A. BPE preservation by token length", loc="left")
    for p, color, marker in conditions:
        members = [r for r in survival if r["config_id"] == "bpe_low" and r["p"] == p and r["kind"] == "substitution"]
        for field, style, label in (("content_retention", "-", "content"), ("selected_retention", "--", "selected")):
            replicated(a, members, "length", field, color, marker, style, f"{p*100:g}% {label}")
        lengths = sorted({r["length"] for r in members})
        a.plot(lengths, [(1-p)**length for length in lengths], ":", color=color, label=f"{p*100:g}% theory")
    fraction_axis(a, "Retained baseline seeds (fraction)")
    a.set_xlabel("BPE token length (nt)")
    a.legend(fontsize=8, ncol=2, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.29), handlelength=1.4, columnspacing=0.8)
    b.set_title("B. BPE full-reference specificity", loc="left")
    members = [r for r in frequencies if r["config_id"] == "bpe_low"]
    for field, color, marker, label in (("full_frequency", "#0077BB", "o", "All reference occurrences"), ("index_frequency", "#009988", "s", "Selected-index occurrences")):
        x = [r["length"] for r in members]
        y = [r[f"{field}_p50"] for r in members]
        b.errorbar(x, y, yerr=[[r[f"{field}_p50"]-r[f"{field}_p10"] for r in members], [r[f"{field}_p90"]-r[f"{field}_p50"] for r in members]], fmt=marker+"-", color=color, markersize=4, capsize=3, label=label)
    b.set_yscale("log")
    b.set_xlabel("BPE token length (nt)")
    b.set_ylabel("Occurrence frequency (median; log)")
    b.legend(fontsize=8, frameon=False, loc="upper right", handlelength=1.4)
    c.set_title("C. Retention and lookup burden", loc="left")
    for config in ids:
        label, color, _ = STYLES[config]
        for p, _, marker in conditions:
            members = [r for r in sim if r["config_id"] == config and r["kind"] == "substitution" and r["p"] == p]
            c.scatter([r["selected_retention"] for r in members], [r["hit_pairs_mean"] for r in members], color=color, marker=marker, s=20, alpha=0.65)
    c.set_xlim(-0.025, 1.025)
    c.set_yscale("symlog", linthresh=1)
    c.set_ylim(0, max(r["hit_pairs_mean"] for r in sim if r["p"] in (0.04, 0.20)) * 2)
    c.set_xlabel("Exact selected-seed retention (fraction)")
    c.set_ylabel("Exact pair hits / query · symlog")
    short_labels = {"minimizer_low": "Minimizer k21", "syncmer_low": "Syncmer k21", "bpe_low": "BPE128", "minimizer_short": "Minimizer k3"}
    handles = [Line2D([], [], color=STYLES[x][1], marker="o", linestyle="none", label=short_labels[x], markersize=4) for x in ids]
    handles += [Line2D([], [], color="0.4", marker=marker, linestyle="none", label=f"{100*p:g}% substitutions", markersize=4) for p, _, marker in conditions]
    c.legend(handles=handles, fontsize=8, ncol=2, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.28), handlelength=1.0, columnspacing=0.9)
    d.set_title("D. BPE anchors by token length", loc="left")
    for p, color, marker in conditions:
        members = [r for r in length_recovery if r["p"] == p and r["condition_id"] in (2, 3)]
        for field, style, label in (("any_correct_fraction", "-", "any"), ("informative_fraction", "--", "informative")):
            replicated(d, members, "length", field, color, marker, style, f"{p*100:g}% {label}")
    fraction_axis(d, "All-query anchor recovery (fraction)")
    d.set_xlabel("BPE query-token length (nt)")
    d.legend(fontsize=8, ncol=1, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.28), handlelength=1.3)
    fig.subplots_adjust(left=0.095, right=0.985, bottom=0.23, top=0.95, wspace=0.38, hspace=0.85)
    save_figure(fig, out, "figure03_length_specificity")


def table_one(out, protocol, reference, sim, real, coverage):
    rows = []
    for config in protocol["configs"]:
        cid = config["id"]
        row = dict(config_id=cid, method=config["method"], diagnostic=config["diagnostic"],
                   parameters=", ".join(f"{k}={config[k]}" for k in ("k", "w", "s", "t", "merges") if k in config))
        for part in ("training", "calibration", "held_out", "full_index"):
            r = next(r for r in reference if r["config_id"] == cid and r["split"] == part)
            for field in ("seed_count", "callable_bases", "density", "mean_length", "min_length", "max_length"):
                row[f"{part}_{field}"] = r[field]
            if part == "full_index":
                for field in ("index_bytes", "model_bytes", "total_bytes", "unique_seed_count", "unique_fraction"):
                    row[field] = r[field]
        for dataset, source in (("simulation", sim), ("real", [r for r in real if r["view"] == "all"])):
            members = [r for r in source if r["config_id"] == cid]
            row[f"{dataset}_query_count"] = sum(r["query_count"] for r in members)
            row[f"{dataset}_query_seed_count"] = sum(r["query_seed_count"] for r in members)
            row[f"{dataset}_query_callable_bases"] = sum(r["callable_bases"] for r in members)
            row[f"{dataset}_pooled_query_density"] = ratio(row[f"{dataset}_query_seed_count"], row[f"{dataset}_query_callable_bases"])
            row[f"{dataset}_group_query_density_min"] = min(r["query_density"] for r in members)
            row[f"{dataset}_group_query_density_max"] = max(r["query_density"] for r in members)
        rows.append(row)
    write_csv(out / "table01_configurations.csv", rows)
    write_csv(out / "table01_datasets.csv", coverage)
    write_csv(out / "table01_query_density.csv", [dict(dataset="simulation", **r) for r in sim] + [dict(dataset="real", **r) for r in real])
    lines = ["# Table 1. Configurations and achieved representation costs", "", "Densities count selected occurrences per callable nucleotide. Query ranges are across simulation condition/replicate groups or individual real accessions; all numerators and denominators are retained in the CSVs.", "", "| Method | Parameters | Training | Calibration | Held-out | Full index | Simulation query range | Real query range |", "|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        vals = [f"{r[p+'_density']:.4f}" for p in ("training", "calibration", "held_out", "full_index")]
        lines.append(f"| {STYLES[r['config_id']][0]} | {r['parameters']} | " + " | ".join(vals) + f" | {r['simulation_group_query_density_min']:.4f}–{r['simulation_group_query_density_max']:.4f} | {r['real_group_query_density_min']:.4f}–{r['real_group_query_density_max']:.4f} |")
    lines += ["", "| Method | Mean length (nt) | Length range | Selected occurrences | Unique occurrences | Index bytes | Model bytes |", "|---|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        lines.append(f"| {STYLES[r['config_id']][0]} | {r['full_index_mean_length']:.3f} | {r['full_index_min_length']}–{r['full_index_max_length']} | {r['full_index_seed_count']} | {r['unique_seed_count']} | {r['index_bytes']} | {r['model_bytes']} |")
    lines += ["", "Storage is actual UTF-8 JSON serialization under the same convention; it is not RAM consumption. Uniqueness uses all overlapping occurrences anywhere in the reference. The short-k configuration is diagnostic. No second density budget passed calibration."]
    (out / "table01_configurations.md").write_text("\n".join(lines) + "\n")
    return rows


def endpoint_table(out, sim, real):
    lines = ["# Complete endpoint summaries", "", "Simulation entries show the mean of five replicate values followed by their minimum–maximum; these ranges are not confidence intervals. Each replicate contains 200 paired query instances. Real entries are deterministic accession-specific values. H counts exact occurrence pairs; C counts distinct reference seed positions. All reads, including zero-hit reads, are in every denominator.", "", "| Dataset / condition | Configuration | Queries | Informative | Any correct | Mean H | Mean C | No seeds | No hits |", "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    fields = ("informative_fraction", "any_correct_fraction", "hit_pairs_mean", "candidate_positions_mean", "no_seed_fraction", "no_hit_fraction")
    for (config, condition), members in sorted(group(sim, ("config_id", "condition_id")).items()):
        vals = []
        for field in fields:
            numbers = [r[field] for r in members]
            vals.append(f"{np.mean(numbers):.4g} [{min(numbers):.4g}, {max(numbers):.4g}]")
        lines.append(f"| Simulation {CONDITION_LABELS[condition]} | {config} | 5×{members[0]['query_count']} | " + " | ".join(vals) + " |")
    for r in sorted((r for r in real if r["view"] == "all"), key=lambda r: (r["divergence"], r["accession"], r["config_id"])):
        lines.append(f"| {r['accession']} | {r['config_id']} | {r['query_count']} | " + " | ".join(f"{r[f]:.6g}" for f in fields) + " |")
    (out / "endpoint_summary.md").write_text("\n".join(lines) + "\n")


def verify_inputs(results):
    used = {}
    for name in ("freeze_manifest.json", "simulation_receipt.json", "real_receipt.json"):
        path = results / name
        receipt = json.loads(path.read_text())
        used[str(path)] = sha(path)
        bindings = receipt.get("inputs", receipt.get("outputs", {}))
        for filename, expected in bindings.items():
            if sha(filename) != expected:
                raise ValueError(f"Receipt hash mismatch: {filename}")
    return used


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results/final"))
    parser.add_argument("--output", type=Path, default=Path("figures/final"))
    args = parser.parse_args()
    results, out = args.results, args.output
    bindings = verify_inputs(results)
    out.mkdir(parents=True, exist_ok=True)
    protocol = json.loads((results / "protocol.json").read_text())
    ids = [x for x in ORDER if x in {c["id"] for c in protocol["configs"]}]
    if len(ids) != len(protocol["configs"]):
        raise ValueError("This figure layout must be reviewed before using additional configurations")
    paths = {name: results / path for name, path in {
        "reference": "reference_metrics.csv", "frequency": "reference_frequency.csv",
        "simulation": "simulation/per_query_metrics.csv", "simulation_lengths": "simulation/query_lengths.csv",
        "simulation_survival": "simulation/survival_lengths.csv", "real": "real/per_query_metrics.csv",
        "real_retention": "real/retention.csv", "coverage": "real/coverage.csv"}.items()}
    raw = {name: read_csv(path) for name, path in paths.items()}
    bindings.update({str(path): sha(path) for path in paths.values()})
    sim = summarize_queries(raw["simulation"], ("config_id", "replicate_seed", "condition_id"))
    survival = survival_by_length(raw["simulation_survival"])
    lengths_group = group(survival, ("config_id", "replicate_seed", "condition_id"))
    for r in sim:
        by_length = lengths_group[(r["config_id"], r["replicate_seed"], r["condition_id"])]
        if sum(x["baseline_count"] for x in by_length) != r["baseline_count"]:
            raise ValueError("Per-query and length-stratified baseline denominators disagree")
        r["content_expectation"] = (sum(x["baseline_count"] * x["content_expectation"] for x in by_length) / r["baseline_count"] if r["kind"] in ("none", "substitution") and r["baseline_count"] else None)
    real = []
    for view in ("all", "outside_gap32"):
        selected = raw["real"] if view == "all" else [r for r in raw["real"] if r["gap_mask_eligible"]]
        real.extend(dict(view=view, **r) for r in summarize_queries(selected, ("config_id", "accession")))
    length_recovery = length_anchor_recovery(raw["simulation_lengths"], sim)
    frequencies = reference_frequency_summary(raw["frequency"])
    write_csv(out / "simulation_summary.csv", sim)
    write_csv(out / "real_summary.csv", real)
    write_csv(out / "alignment_sensitivity.csv", [dict(record_type="query_endpoints", **r) for r in real] + [dict(record_type="seed_retention", **r) for r in raw["real_retention"]])
    write_csv(out / "figure01_source.csv", [dict(dataset="simulation", **r) for r in sim] + [dict(dataset="real", **r) for r in raw["real_retention"]])
    write_csv(out / "figure02_source.csv", [dict(dataset="simulation", **r) for r in sim] + [dict(dataset="real", **r) for r in real])
    write_csv(out / "figure03_source.csv", [dict(panel="A", **r) for r in survival if r["config_id"] == "bpe_low" and r["p"] in (0.04, 0.20)] + [dict(panel="B", **r) for r in frequencies if r["config_id"] == "bpe_low"] + [dict(panel="C", **r) for r in sim if r["p"] in (0.04, 0.20)] + [dict(panel="D", **r) for r in length_recovery if r["p"] in (0.04, 0.20)])
    write_csv(out / "bpe_length_anchor_recovery.csv", length_recovery)
    write_csv(out / "reference_frequency_summary.csv", frequencies)
    table_one(out, protocol, raw["reference"], sim, real, raw["coverage"])
    endpoint_table(out, sim, real)
    setup_style()
    figure_one(out, sim, raw["real_retention"], ids)
    figure_two(out, sim, real, ids)
    figure_three(out, survival, frequencies, sim, length_recovery, ids)
    limitations = ["One achievable calibration budget; full-reference densities and query workloads can drift.", "Five simulation replicates are conditional algorithmic repeats, not independent biological samples.", "Real correspondence is alignment-derived; nearby fragments overlap.", "Full-reference uniqueness is a sufficient single-anchor criterion, not full mapping performance.", "BPE dictionary fitting on reference loci with minimum pair count2 makes retained dictionary strings nonunique in this full-reference setup; length alone cannot explain the informative-anchor endpoint."]
    captions = {
        "figure01_retention": "Exact content and selected-seed retention. Simulation panels show each of five replicate pooled seed fractions, their mean, and minimum–maximum range; real panels show all13 accessions individually. Simulation x uses symlog with a0.5% linear threshold; real x uses log scale. Real retention uses alignment-derived correspondence and common terminal support.",
        "figure02_anchor_usefulness": "Strict informative-anchor recovery, any-correct-anchor recovery, and mean exact occurrence-pair burden. Every eligible query, including failures, contributes to denominators and burden. Simulation shows five replicate values and ranges; each real point is one accession. S/I/D designate substitution/insertion/deletion conditions. Burden axes use symlog, including zero. Distinct candidate positions, no-seed/no-hit fractions, and p95 burdens remain in the source tables. BPE informative recovery is structurally zero in this training/full-reference setup because its dictionary strings are nonunique; this does not demonstrate complete alignment failure.",
        "figure03_length_specificity": "Length, preservation, and ambiguity diagnostics. A: BPE content/selected survival by length under4% and20% substitutions, with theoretical content survival(1-p)^length. B: occurrence-weighted median and10th–90th percentiles of full-reference and selected-index frequencies; these intervals describe a distribution, not uncertainty. C: all five replicate retention/burden pairs for each method, circles4% and squares20%. D: recovery from a correct seed of each length, divided by all200 queries per replicate; absent length categories contribute zero. Informative BPE recovery is zero under the measured full-reference dictionary setup, which cannot establish failure of multi-seed alignment.",
    }
    (out / "captions.json").write_text(json.dumps(captions, indent=2, sort_keys=True) + "\n")
    (out / "figure_includes.tex").write_text("% Figure integration only; no manuscript draft. Requires graphicx.\n" + "\n".join(f"\\includegraphics[width=\\linewidth]{{{(out / (name + '.pdf')).as_posix()}}}" for name in captions) + "\n")
    trace = [dict(artifact_id=name, source_data=dict(dataset_id="frozen-coronavirus-seed-study", file=str(out / f"figure0{i+1}_source.csv")), transformation=dict(script="figures.py", hash=sha(__file__)), caption_claim=caption, supported_manuscript_claims=[], limitations=limitations) for i, (name, caption) in enumerate(captions.items())]
    trace.append(dict(artifact_id="table01_configurations", source_data=dict(dataset_id="frozen-coronavirus-seed-study", file=str(out / "table01_configurations.csv")), transformation=dict(script="figures.py", hash=sha(__file__)), caption_claim="Actual achieved regional/query densities, seed lengths, and serialization costs for the frozen configurations.", supported_manuscript_claims=[], limitations=["Query-density ranges refer to the specified condition/replicate or accession groups.", "Index bytes are this JSON storage convention, not peak memory."]))
    manifest = dict(script_sha256=sha(__file__), source_sha256=bindings,
        outputs_sha256={p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file() and p.name != "figure_manifest.json"},
        python=sys.version, numpy=np.__version__, matplotlib=matplotlib.__version__,
        uncertainty="Five replicate values and min-max range; no population CI. Real genomes descriptive.",
        percentile_method="numpy.percentile(method='linear')", figure_width_inches=6.5,
        source_scope="Saved raw CSV aggregation only; no production metric functions imported.",
        skill_instructions_loaded=[SKILL_ROOT + "/ars/academic-paper/WORKFLOW.md (visualization routing sections)", SKILL_ROOT + "/ars/academic-paper/agents/visualization_agent.md", SKILL_ROOT + "/ars/academic-paper/references/statistical_visualization_standards.md (relevant figure guidance)"],
        native_workflow_status="Bounded visualization instructions used; no manuscript phase or independent VLM certificate claimed.",
        figure_table_trace=trace, visual_inspection_status="PENDING render inspection; recorded separately in research/figure_notes.md")
    (out / "figure_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps(dict(output=str(out), simulation_groups=len(sim), real_groups=len(real), figures=3, config_count=len(ids)), indent=2))


if __name__ == "__main__":
    main()
