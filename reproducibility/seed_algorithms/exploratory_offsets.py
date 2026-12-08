"""Post-hoc, user-approved substitution-only offset voting diagnostic.

AI assistance: Codex wrote this module; independent fixtures live in test_offsets.py.
Frozen primary code, indexes, models, queries, and outcomes are read-only inputs.
No truth coordinate enters exact lookup or vote construction. This is not an aligner.
"""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from numbers import Integral
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from experiment_core import select


def vote_offsets(hits):
    """Count distinct query occurrences per r-q offset; deduplicate hit rows.

    A query occurrence is (q, length, text). Negative implied offsets are allowed;
    all observed exact seed hits count, without a full-fragment boundary filter.
    """
    votes = Counter()
    seen = set()
    for q, r, length, text in hits:
        if (not all(isinstance(v, Integral) and not isinstance(v, bool) for v in (q, r, length))
                or q < 0 or r < 0 or length <= 0 or not isinstance(text, str)
                or len(text) != length or set(text) - set("ACGT")):
            raise ValueError("Hit must contain nonnegative integer starts and an exact DNA seed")
        d = int(r - q)
        occurrence = (d, int(q), int(length), text)
        if occurrence not in seen:
            seen.add(occurrence)
            votes[d] += 1
    return dict(sorted(votes.items()))


def score_offsets(votes, true_offset):
    """Rank using votes alone, then compare the complete top set with truth."""
    if not isinstance(true_offset, Integral) or isinstance(true_offset, bool):
        raise ValueError("Truth offset must be an integer")
    if any(not isinstance(d, Integral) or isinstance(d, bool)
           or not isinstance(n, Integral) or isinstance(n, bool) or n <= 0
           for d, n in votes.items()):
        raise ValueError("Offsets must be integers and counts must be positive integers")
    top_score = max(votes.values(), default=0)
    top = {d for d, n in votes.items() if n == top_score}
    unique = len(top) == 1
    return dict(candidate_offsets=len(votes), top_score=int(top_score), top_offset_count=len(top),
                correct_offset_votes=int(votes.get(true_offset, 0)),
                strongest_incorrect_offset_votes=max((int(n) for d, n in votes.items() if d != true_offset), default=0),
                unique_correct=int(unique and true_offset in top),
                correct_among_top=int(true_offset in top), tied=int(len(top) >= 2),
                incorrect_unique=int(unique and true_offset not in top), no_hit=int(not votes))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")


def csv_rows(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check_hashes(hashes):
    for path, expected in hashes.items():
        if sha(path) != expected:
            raise ValueError(f"Input changed after freeze: {path}")


def verify_primary(root):
    manifest = json.loads((root / "freeze_manifest.json").read_text())
    check_hashes(manifest["inputs"])
    receipt = json.loads((root / "simulation_receipt.json").read_text())
    if receipt["status"] != "completed" or receipt["freeze_sha256"] != sha(root / "freeze_manifest.json"):
        raise ValueError("Primary simulation receipt does not bind this freeze")
    check_hashes(receipt["outputs"])


def source_control_metadata(root):
    """Optional checkout provenance; file hashes remain authoritative in archives."""
    def unavailable(reason):
        return dict(git_commit=None, git_status=None,
                    git_provenance=dict(status="unavailable", reason=reason))

    def git(*args):
        return subprocess.run(["git", "-C", str(root), *args],
                              capture_output=True, text=True)

    try:
        top = git("rev-parse", "--show-toplevel")
        if top.returncode:
            return unavailable("not a Git checkout")
        if Path(top.stdout.strip()).resolve() != Path(root).resolve():
            return unavailable("enclosing Git repository is not this project root")
        commit = git("rev-parse", "HEAD")
        status = git("status", "--porcelain")
        if commit.returncode or status.returncode:
            return unavailable("Git commit or status query failed")
    except OSError:
        return unavailable("Git executable unavailable")
    return dict(git_commit=commit.stdout.strip(), git_status=status.stdout,
                git_provenance=dict(status="available", root=str(Path(root).resolve())))


def freeze(args):
    verify_primary(args.primary)
    if args.output.exists():
        raise ValueError("Exploratory output already exists; preserve earlier attempts")
    provenance = source_control_metadata(Path(__file__).resolve().parent)
    test = subprocess.run([sys.executable, "-B", "-m", "unittest", "test_offsets", "-v"],
                          capture_output=True, text=True)
    if test.returncode:
        print(test.stdout + test.stderr, file=sys.stderr)
        raise RuntimeError("Independent offset fixtures failed; no freeze or outcomes created")
    protocol = json.loads((args.primary / "protocol.json").read_text())
    paths = sorted(p for p in args.primary.rglob("*") if p.is_file())
    paths += [Path(__file__), Path("test_offsets.py"), Path("experiment_core.py"),
              Path("minimizer.py"), Path("syncmer.py"), Path("bpe.py"), Path("study.py")]
    args.output.mkdir(parents=True)
    (args.output / "preflight_tests.txt").write_text(test.stdout + test.stderr)
    precommit = dict(status="FROZEN before exploratory outcomes; post-hoc relative to primary results",
        rationale="User approved this diagnostic after the primary structural BPE uniqueness limitation was identified",
        time_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        **provenance,
        python=sys.version, numpy=np.__version__, configs=protocol["configs"],
        conditions=[c for c in protocol["conditions"] if c["kind"] in ("none", "substitution")],
        replicate_seeds=protocol["seeds"], expected_queries=4000, expected_query_config_rows=16000,
        vote="For each observed exact pair (q,r,length,text), offset r-q receives one vote from distinct (q,length,text)",
        search="All offsets from frozen selected-index hits, including negative/out-of-bound whole-fragment offsets; no thresholds",
        ranking="All maximum positive-vote offsets; deterministic complete ties, no truth-informed tie break",
        truth="source_start supplied only to scoring after votes; no insertions/deletions or real-genome offsets",
        outcomes=["unique_correct", "correct_among_top", "tied", "incorrect_unique", "no_hit"],
        partition="unique_correct + incorrect_unique + tied + no_hit = 1 per query",
        burden=["exact occurrence-pair hits", "distinct reference seed positions", "distinct candidate offsets"],
        summaries="All200 queries per replicate/condition/config; mean of5 replicates and minimum-maximum range; no CI",
        figure="Unique-correct/top-inclusion recovery and mean candidate-offset burden versus substitution probability",
        inputs={str(p): sha(p) for p in paths},
        preflight_test_sha256=sha(args.output / "preflight_tests.txt"))
    write_json(args.output / "protocol.json", precommit)
    print(json.dumps(dict(status="exploratory frozen", protocol_sha256=sha(args.output / "protocol.json"))))


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["config_id"], row["replicate_seed"], row["condition_id"])].append(row)
    output = []
    endpoints = ("unique_correct", "correct_among_top", "tied", "incorrect_unique", "no_hit", "no_seed")
    burdens = ("hit_pairs", "candidate_positions", "candidate_offsets", "correct_offset_votes", "strongest_incorrect_offset_votes", "top_score")
    for (config, replicate, condition), members in sorted(grouped.items()):
        n = len(members)
        rec = dict(config_id=config, replicate_seed=replicate, condition_id=condition,
                   p=members[0]["p"], query_count=n)
        for key in endpoints:
            rec[key + "_numerator"] = sum(m[key] for m in members)
            rec[key + "_fraction"] = rec[key + "_numerator"] / n
        for key in burdens:
            values = [m[key] for m in members]
            rec[key + "_sum"] = sum(values)
            rec[key + "_mean"] = float(np.mean(values))
            rec[key + "_median"] = float(np.median(values))
            rec[key + "_p95"] = float(np.percentile(values, 95, method="linear"))
        output.append(rec)
    return output


def run(args):
    started = time.monotonic()
    protocol_path = args.output / "protocol.json"
    protocol = json.loads(protocol_path.read_text())
    check_hashes(protocol["inputs"])
    if (args.output / "per_query.csv").exists():
        raise ValueError("Exploratory outcomes already exist; refusing overwrite")
    indexes = {c["id"]: json.loads((args.primary / "indexes" / (c["id"] + ".json")).read_text()) for c in protocol["configs"]}
    merges = [tuple(x) for x in json.loads((args.primary / "models" / "bpe_low.json").read_text())]
    conditions = {c["id"]: c for c in protocol["conditions"]}
    primary_rows = {(r["query_id"], r["config_id"]): r for r in csv_rows(args.primary / "simulation" / "per_query_metrics.csv")}
    result = []
    query_count = 0
    with (args.primary / "simulation" / "queries.jsonl").open() as handle:
        for line in handle:
            instance = json.loads(line)
            if instance["condition_id"] not in conditions:
                continue
            condition = conditions[instance["condition_id"]]
            query = instance["query"]
            query_count += 1
            for config in protocol["configs"]:
                seeds = select(query, config, merges)
                positions = indexes[config["id"]]
                hits = [(q, r, len(text), text) for q, text in seeds for r in positions.get(text, ())]
                votes = vote_offsets(hits)
                metrics = score_offsets(votes, instance["source_start"])
                if sum(metrics[k] for k in ("unique_correct", "incorrect_unique", "tied", "no_hit")) != 1:
                    raise ValueError("Outcome partition failed")
                rec = dict(query_id=instance["query_id"], replicate_seed=int(instance["query_id"].split(":")[0]),
                    condition_id=instance["condition_id"], kind=condition["kind"], p=condition["p"],
                    config_id=config["id"], true_offset=instance["source_start"], query_length=len(query),
                    query_seed_count=len(seeds), no_seed=int(not seeds), hit_pairs=len(hits),
                    candidate_positions=len({h[1] for h in hits}), **metrics)
                old = primary_rows[(rec["query_id"], rec["config_id"])]
                for key in ("query_seed_count", "hit_pairs", "candidate_positions", "no_seed", "no_hit"):
                    if rec[key] != int(old[key]):
                        raise ValueError(f"Frozen primary lookup mismatch: {rec['query_id']} {config['id']} {key}")
                result.append(rec)
            if query_count % 1000 == 0:
                print(f"Exploratory offset queries: {query_count}/4000", flush=True)
    if query_count != protocol["expected_queries"] or len(result) != protocol["expected_query_config_rows"]:
        raise ValueError("Unexpected query/config coverage")
    write_csv(args.output / "per_query.csv", result)
    write_csv(args.output / "per_replicate.csv", summarize(result))
    check_hashes(protocol["inputs"])
    write_json(args.output / "receipt.json", dict(status="completed; exploratory only", command=sys.argv,
        elapsed_seconds=time.monotonic() - started, protocol_sha256=sha(protocol_path),
        query_count=query_count, query_config_rows=len(result), primary_lookup_exactly_reproduced=True,
        outputs={str(args.output / f): sha(args.output / f) for f in ("per_query.csv", "per_replicate.csv")}))


def plot(args):
    """Supplement rendered from saved per-replicate counts; no selector execution."""
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/cgs-mpl")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    receipt = json.loads((args.output / "receipt.json").read_text())
    check_hashes(receipt["outputs"])
    rows = []
    for raw in csv_rows(args.output / "per_replicate.csv"):
        rows.append({k: v if k == "config_id" else float(v) for k, v in raw.items()})
    styles = {
        "minimizer_low": ("Minimizer (k=21)", "#0077BB", "o"),
        "syncmer_low": ("Open syncmer (k=21)", "#009988", "s"),
        "bpe_low": ("BPE (128 merges)", "#EE7733", "^"),
        "minimizer_short": ("Minimizer (k=3)", "#000000", "D"),
    }
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
        "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(6.5, 4.9))
    panels = [("unique_correct_fraction", "A. Sole best offset is correct", "Query recovery (fraction)"),
              ("correct_among_top_fraction", "B. Correct offset among best", "Query recovery (fraction)"),
              ("candidate_offsets_mean", "C. Candidate offsets", "Offsets / query · symlog"),
              ("hit_pairs_mean", "D. Exact occurrence-pair hits", "Exact pair hits / query · symlog")]
    for ax, (metric, title, ylabel) in zip(axes.flat, panels):
        for config, (_, color, marker) in styles.items():
            members = [r for r in rows if r["config_id"] == config]
            ps = sorted({r["p"] for r in members})
            means = []
            for p in ps:
                values = [r[metric] for r in members if r["p"] == p]
                center = float(np.mean(values))
                means.append(center)
                ax.plot([100 * p] * len(values), values, marker=marker, color=color,
                        markersize=2.5, alpha=0.4, linestyle="none")
                ax.errorbar(100 * p, center, yerr=[[center - min(values)], [max(values) - center]],
                            fmt="none", ecolor=color, capsize=2, linewidth=0.9)
            ax.plot([100 * p for p in ps], means, marker=marker, markersize=4, color=color,
                    markerfacecolor="none" if marker in ("s", "D") else color, linewidth=1.2)
        ax.set_title(title, loc="left")
        ax.set_ylabel(ylabel)
        ax.set_xscale("symlog", linthresh=0.5)
        ax.set_xticks([0, 0.5, 4, 20], ["0", "0.5", "4", "20"])
        ax.set_xlabel("Substitution probability (%) · symlog")
        ax.minorticks_off()
        if metric.endswith("fraction"):
            ax.set_ylim(-0.025, 1.045)
            ax.set_yticks([0, 0.5, 1])
        else:
            ax.set_yscale("symlog", linthresh=1)
            ax.set_ylim(0, max(r[metric] for r in rows) * 2)
    fig.legend(handles=[Line2D([], [], color=c, marker=m, label=n, markersize=4,
                              markerfacecolor="none" if m in ("s", "D") else c)
                        for n, c, m in styles.values()], loc="upper center", ncol=2,
               bbox_to_anchor=(0.5, 1), frameon=False)
    fig.subplots_adjust(left=0.11, right=0.985, bottom=0.11, top=0.85, wspace=0.48, hspace=0.65)
    figure = args.output / "figure_s1_offsets"
    fig.savefig(figure.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(figure.with_suffix(".png"), dpi=300)
    plt.close(fig)
    table = []
    endpoints = ("unique_correct_fraction", "correct_among_top_fraction", "tied_fraction", "incorrect_unique_fraction", "no_hit_fraction")
    for config in styles:
        for p in sorted({r["p"] for r in rows}):
            members = [r for r in rows if r["config_id"] == config and r["p"] == p]
            rec = dict(config_id=config, p=p, replicates=len(members), query_count=int(sum(r["query_count"] for r in members)))
            for metric in endpoints + ("candidate_offsets_mean", "hit_pairs_mean", "correct_offset_votes_mean", "strongest_incorrect_offset_votes_mean"):
                values = [r[metric] for r in members]
                rec[metric + "_replicate_mean"] = float(np.mean(values))
                rec[metric + "_replicate_min"] = min(values)
                rec[metric + "_replicate_max"] = max(values)
            table.append(rec)
    write_csv(args.output / "table_s1_offsets.csv", table)
    (args.output / "figure_s1_source.csv").write_bytes((args.output / "per_replicate.csv").read_bytes())
    caption = ("Exploratory substitution-only offset voting with frozen primary queries and indexes. "
        "Each distinct query seed occurrence contributes one vote to each observed reference-start minus query-start offset. "
        "A shows a correct sole maximum; B also includes tied maxima containing truth. C and D show distinct candidate offsets "
        "and exact occurrence-pair burden, including zero-hit queries. Five replicate values, their mean, and min–max range "
        "are displayed; all200 queries per replicate enter each denominator. No minimum-vote threshold, truth-informed "
        "tie break, coordinate pruning, new parameters, or indels are used. This post-hoc diagnostic tests combination of "
        "nonunique seeds and is not an alignment accuracy benchmark. Real genomes and indels remain outside its scope.")
    (args.output / "figure_s1_caption.txt").write_text(caption + "\n")
    (args.output / "table_s1_offsets.md").write_text(
        "# Exploratory offset voting\n\nFive-replicate means [minimum, maximum]; each row contains1000 queries.\n\n"
        "| Configuration | Substitution probability | Sole best correct | Correct among top | Tied | Incorrect sole best | No hit | Mean candidate offsets |\n"
        "|---|---:|---:|---:|---:|---:|---:|---:|\n" + "".join(
            "| " + r["config_id"] + " | " + f'{r["p"]:g}' + " | " + " | ".join(
                f'{r[m+"_replicate_mean"]:.4g} [{r[m+"_replicate_min"]:.4g}, {r[m+"_replicate_max"]:.4g}]'
                for m in endpoints + ("candidate_offsets_mean",)) + " |\n" for r in table))
    outputs = [figure.with_suffix(".pdf"), figure.with_suffix(".png")] + [args.output / name for name in
        ("table_s1_offsets.csv", "table_s1_offsets.md", "figure_s1_source.csv", "figure_s1_caption.txt")]
    write_json(args.output / "figure_manifest.json", dict(status="generated; visual inspection recorded separately",
        script_sha256=sha(__file__), source_sha256=receipt["outputs"], protocol_sha256=receipt["protocol_sha256"],
        numpy=np.__version__, matplotlib=matplotlib.__version__, width_inches=6.5,
        outputs_sha256={str(p): sha(p) for p in outputs}, caption=caption))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "run", "plot"))
    parser.add_argument("--primary", type=Path, default=Path("results/final"))
    parser.add_argument("--output", type=Path, default=Path("results/exploratory_offsets"))
    args = parser.parse_args()
    {"freeze": freeze, "run": run, "plot": plot}[args.stage](args)


if __name__ == "__main__":
    main()
