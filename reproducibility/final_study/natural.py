"""Whole-genome natural-cohort survival under frozen forward configurations.

AI-assisted correction of the group's maps: whole seed intervals, separate
content/reselection, explicit alignment support, and auditable start-bin counts.
The maps describe alignment-conditioned conservation, not read placement.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from final_study.methods import DNA, fasta, normalize, select
from final_study.offsets import CompactIndex, ReferenceFrequencies

ROOT = Path(__file__).resolve().parents[1]
VIEWS = ("all_reference", "aligned_support", "outside_gap32")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_fasta(path):
    records, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError("Duplicate FASTA accession: " + name)
            records[name] = ""
        elif line.strip():
            if name is None or not line.strip().isascii():
                raise ValueError("Invalid FASTA sequence line")
            records[name] += normalize(line.strip())
    return records


def validate_maps(reference, query, ref_to_query, query_to_ref):
    """Validate complete reciprocal, monotone, forward coordinate maps."""
    arrays = []
    for mapping, size, target in [(ref_to_query, len(reference), len(query)),
                                  (query_to_ref, len(query), len(reference))]:
        a = np.asarray(mapping)
        if a.ndim != 1 or len(a) != size or not np.issubdtype(a.dtype, np.integer):
            raise ValueError("Coordinate map needs one integer per sequence base")
        if np.any(a < -1) or np.any(a >= target):
            raise ValueError("Coordinate outside target sequence")
        mapped = a[a >= 0]
        if np.any(np.diff(mapped) <= 0):
            raise ValueError("Forward mapped coordinates must strictly increase")
        arrays.append(a.astype(np.int64, copy=False))
    r2q, q2r = arrays
    for a, b in [(r2q, q2r), (q2r, r2q)]:
        paired = np.flatnonzero(a >= 0)
        if not np.array_equal(b[a[paired]], paired):
            raise ValueError("Coordinate maps are not reciprocal")
    return r2q, q2r


def _blocks(mask):
    """Maximal true intervals, zero-based half-open."""
    edges = np.diff(np.r_[False, mask, False].astype(np.int8))
    return list(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)))


def alignment_support(r2q):
    """Span between first/last paired base; internal deletions remain eligible."""
    support = np.zeros(len(r2q), dtype=bool)
    paired = np.flatnonzero(r2q >= 0)
    if len(paired):
        support[paired[0]:paired[-1] + 1] = True
    return support


def mutation_tracks(reference, query, r2q, q2r):
    """Separate internal differences from terminal unsupported sequence.

    Insertions are at the right flanking reference coordinate, start == end;
    their query interval contains inserted bases. Terminal query intervals are
    recorded separately and are never called internal insertions.
    """
    r2q, q2r = validate_maps(reference, query, r2q, q2r)
    paired = np.flatnonzero(r2q >= 0)
    rows = []
    support = alignment_support(r2q)
    for a, b in _blocks(~support):
        rows.append(dict(kind="terminal_reference_unaligned", reference_start=int(a),
                         reference_end=int(b), query_start=-1, query_end=-1))
    if not len(paired):
        if len(query):
            rows.append(dict(kind="terminal_query_unaligned", reference_start=0,
                             reference_end=0, query_start=0, query_end=len(query)))
        return rows
    for r in paired:
        q = int(r2q[r])
        if reference[r] != query[q]:
            rows.append(dict(kind="substitution", reference_start=int(r),
                             reference_end=int(r) + 1, query_start=q, query_end=q + 1))
    for a, b in _blocks((r2q < 0) & support):
        rows.append(dict(kind="internal_deletion", reference_start=int(a),
                         reference_end=int(b), query_start=-1, query_end=-1))
    paired_q = np.flatnonzero(q2r >= 0)
    qlo, qhi = int(paired_q[0]), int(paired_q[-1]) + 1
    for a, b in _blocks(q2r < 0):
        internal = qlo <= a and b <= qhi
        boundary = int(q2r[b]) if b < qhi else int(paired[-1]) + 1
        if a < qlo:
            boundary = int(paired[0])
        rows.append(dict(kind="internal_insertion" if internal else "terminal_query_unaligned",
                         reference_start=boundary, reference_end=boundary,
                         query_start=int(a), query_end=int(b)))
    return sorted(rows, key=lambda x: (x["reference_start"], x["kind"]))


def gap_neighborhood_mask(r2q, events, radius=32):
    """Union [a-radius,b+radius) for internal gap blocks; clip to support."""
    if not isinstance(radius, int) or radius < 0:
        raise ValueError("Gap radius must be a nonnegative integer")
    mask = np.zeros(len(r2q), dtype=bool)
    for event in events:
        if event["kind"] in ("internal_insertion", "internal_deletion"):
            a, b = event["reference_start"], event["reference_end"]
            mask[max(0, a - radius):min(len(mask), b + radius)] = True
    return mask & alignment_support(r2q)


def _seeds(sequence, seeds):
    out = []
    for p, text in seeds:
        if (not isinstance(p, (int, np.integer)) or isinstance(p, bool)
                or not isinstance(text, str) or not text or set(text) - DNA
                or p < 0 or p + len(text) > len(sequence)
                or sequence[p:p + len(text)] != text):
            raise ValueError("Seed is not an exact whole sequence interval")
        out.append((int(p), text))
    if len(out) != len(set(out)):
        raise ValueError("Duplicate selected occurrence")
    return sorted(out)


def seed_status(reference, query, reference_seeds, query_seeds, r2q, q2r,
                index=None, gap_radius=32):
    """Return one row per reference occurrence; complete spans define survival.

    Content is equality at consecutive corresponding query bases. Selected
    retention also requires the identical (query start, forward string) in the
    independent whole-query selection. Aligned support means the entire seed is
    inside the nonterminal alignment span, without excluding internal gaps.
    """
    r2q, q2r = validate_maps(reference, query, r2q, q2r)
    baseline = _seeds(reference, reference_seeds)
    chosen = set(_seeds(query, query_seeds))
    if index is not None:
        if not isinstance(index, CompactIndex) or index.reference != reference:
            raise ValueError("Frequency index belongs to a different reference")
        indexed = {(int(p), text) for text, positions in index.positions.items() for p in positions}
        if indexed != set(baseline):
            raise ValueError("Frequency index does not match reference selections")
    events = mutation_tracks(reference, query, r2q, q2r)
    support = alignment_support(r2q)
    mask = gap_neighborhood_mask(r2q, events, gap_radius)
    safe = support & ~mask
    rows = []
    for p, text in baseline:
        length, q = len(text), int(r2q[p])
        content = bool(q >= 0 and q + length <= len(query)
                       and np.array_equal(q2r[q:q + length], np.arange(p, p + length))
                       and query[q:q + length] == text)
        retained = content and (q, text) in chosen
        rows.append(dict(reference_start=p, seed_length=length, text=text,
                         query_start=q, content_surviving=int(content),
                         selected_surviving=int(retained),
                         aligned_support=int(np.all(support[p:p + length])),
                         outside_gap32=int(np.all(safe[p:p + length])),
                         f_R=index.frequency(text) if index is not None else float("nan"),
                         f_I=index.index_frequency(text) if index is not None else float("nan")))
    return rows


def _eligible(row, view):
    if view not in VIEWS:
        raise ValueError("Unknown natural view: " + view)
    return view == "all_reference" or bool(row[view])


def summarize_status(rows, view="aligned_support"):
    eligible = [row for row in rows if _eligible(row, view)]
    n = len(eligible)
    content = sum(row["content_surviving"] for row in eligible)
    selected = sum(row["selected_surviving"] for row in eligible)
    if not 0 <= selected <= content <= n:
        raise ValueError("Selected/content counts violate subset relationship")
    known_frequencies = all(np.isfinite(row["f_R"]) and np.isfinite(row["f_I"]) for row in eligible)
    return dict(baseline_count=n, content_surviving=content, selected_surviving=selected,
                content_retention=content / n if n else float("nan"),
                selected_retention=selected / n if n else float("nan"),
                conditional_reselection=selected / content if content else float("nan"),
                all_reference_seed_count=len(rows),
                terminal_unsupported_seed_count=sum(not row["aligned_support"] for row in rows),
                eligible_full_reference_unique=(sum(row["f_R"] == 1 for row in eligible)
                                                if known_frequencies else float("nan")),
                retained_full_reference_unique=(sum(row["selected_surviving"] and row["f_R"] == 1 for row in eligible)
                                                if known_frequencies else float("nan")),
                mean_f_R=(sum(row["f_R"] for row in eligible) / n if n else float("nan")),
                mean_f_I=(sum(row["f_I"] for row in eligible) / n if n else float("nan")))


def binned_status(rows, reference_length, view="aligned_support", bin_width=500):
    """Assign each eligible seed by START; aggregate numerators reconcile exactly."""
    if reference_length < 0 or bin_width <= 0:
        raise ValueError("Invalid bin dimensions")
    edges = list(range(0, reference_length, bin_width)) + [reference_length]
    bins = [[] for _ in edges[:-1]]
    for row in rows:
        p = row["reference_start"]
        if not 0 <= p < reference_length or p + row["seed_length"] > reference_length:
            raise ValueError("Seed lies outside map extent")
        bins[p // bin_width].append(row)
    result = []
    for a, b, group in zip(edges, edges[1:], bins):
        totals = summarize_status(group, view)
        result.append(dict(bin_start=a, bin_end=b, **totals,
                           content_loss=1 - totals["content_retention"],
                           selected_loss=1 - totals["selected_retention"]))
    total = summarize_status(rows, view)
    for key in ("baseline_count", "content_surviving", "selected_surviving",
                "all_reference_seed_count", "terminal_unsupported_seed_count"):
        if sum(row[key] for row in result) != total[key]:
            raise AssertionError("Map bins do not reconcile: " + key)
    return result


def _write_csv(path, rows, fields=None):
    fields = fields or list(rows[0])
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _map_source(accession):
    """Verify each reused map against its actual prior artifact receipt."""
    recent = ROOT / "outputs/final/alignment"
    if (recent / f"{accession}.npz").exists():
        receipt = json.loads((recent / "receipt.json").read_text())
        run = next(row for row in receipt["runs"] if row["accession"] == accession)
        if run["validation"] != "PASS":
            raise ValueError("Alignment artifact validation did not pass")
        path, expected = recent / f"{accession}.npz", run["map_sha256"]
        receipt_path = recent / "receipt.json"
        status = "artifact validation PASS; completed native run"
    else:
        old = ROOT / "seed_algorithms/research/evidence/alignment_preflight"
        manifest = json.loads((old / "manifest.json").read_text())
        validation = json.loads((old / "alignment_validation.json").read_text())
        if not validation["all_structural_checks_pass"] or not validation["all_maps_identical_to_historical"]:
            raise ValueError("Legacy alignment artifact validation did not pass")
        relative = f"regenerated/maps/{accession}.npz"
        path, expected = old / relative, manifest[relative]
        receipt_path = old / "alignment_validation.json"
        status = "artifact validation PASS; original native process monitoring incomplete"
    if digest(path) != expected:
        raise ValueError("Alignment map differs from provenance receipt: " + accession)
    return path, dict(accession=accession, map_path=str(path.relative_to(ROOT)),
                     map_sha256=expected, provenance_receipt=str(receipt_path.relative_to(ROOT)),
                     provenance_receipt_sha256=digest(receipt_path), validation=status)


def plot_paired_maps(out, bins, events, configs, accessions, labels, length):
    """One paired figure, same primary configurations and fixed 0–100% scale."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.ticker import PercentFormatter
    from matplotlib.patches import Patch
    primary = [cfg for cfg in configs if cfg.get("primary", cfg["budget"] == "near021")]
    wanted = [("bpe", None), ("minimizer", 21), ("syncmer", None),
              ("closed_syncmer", None), ("minimizer", 5)]
    chosen = []
    for method, k in wanted:
        candidates = [cfg for cfg in primary if cfg["method"] == method and (k is None or cfg["k"] == k)]
        if len(candidates) != 1:
            raise ValueError("Paired maps require one primary configuration: " + str((method, k)))
        chosen.extend(candidates)
    names = ["BPE", "Minimizer k=21", "Open syncmer k=21", "Closed syncmer k=21", "Minimizer k=5"]
    cmap = LinearSegmentedColormap.from_list("seed_loss", ["#fff9eb", "#efa96a", "#8b192c"])
    cmap.set_bad("#cecece")
    plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(len(accessions), 2, figsize=(10.8, 5.7), sharex=True,
                             layout="constrained", squeeze=False)
    for i, accession in enumerate(accessions):
        ev = [e for e in events if e["accession"] == accession]
        for j, endpoint in enumerate(("content_loss", "selected_loss")):
            ax = axes[i, j]
            cells, edges = [], None
            for cfg in chosen:
                source = [r for r in bins if r["accession"] == accession and r["config_id"] == cfg["id"]
                          and r["view"] == "aligned_support"]
                source.sort(key=lambda r: r["bin_start"])
                edges = [r["bin_start"] for r in source] + [source[-1]["bin_end"]]
                cells.append([r[endpoint] for r in source])
            image = ax.pcolormesh(edges, np.arange(len(chosen) + 1), np.asarray(cells),
                                 cmap=cmap, vmin=0, vmax=1, rasterized=True)
            # Separate tracks at y<0; terminal gaps appear as gray coverage bands.
            for event in ev:
                a, b, kind = event["reference_start"], event["reference_end"], event["kind"]
                if kind == "terminal_reference_unaligned":
                    ax.axvspan(a, b, color="#b7b7b7", alpha=.65, linewidth=0)
                elif kind == "substitution":
                    ax.vlines(a, -.80, -.51, color="#3d3d3d", linewidth=.4)
                elif kind in ("internal_insertion", "internal_deletion"):
                    ax.vlines((a + b) / 2, -.40, -.11, color="#257b87", linewidth=.9)
            ax.set_xlim(0, length)
            ax.set_ylim(len(chosen), -1.05)
            ax.set_yticks(np.arange(len(chosen)) + .5, names if j == 0 else [])
            ax.tick_params(axis="y", length=0)
            ax.set_xticks(np.arange(0, length + 1, 5000), [str(x) for x in range(0, length // 1000 + 1, 5)])
            title = "Content loss" if j == 0 else "Selected-seed loss"
            ax.set_title(f"{labels[accession]} ({accession}) · {title}", loc="left", fontsize=9)
            if i == len(accessions) - 1:
                ax.set_xlabel("Wuhan-Hu-1 reference position (kb; zero-based)")
            for spine in ax.spines.values():
                spine.set_visible(False)
    colorbar = fig.colorbar(image, ax=axes, fraction=.025, pad=.015, format=PercentFormatter(1))
    colorbar.set_label("Fraction lost among eligible seed starts / 500 bases")
    fig.legend(handles=[Patch(facecolor="#3d3d3d", label="Substitutions (upper track)"),
                        Patch(facecolor="#257b87", label="Internal indels (lower track)"),
                        Patch(facecolor="#b7b7b7", label="Terminal reference without alignment support"),
                        Patch(facecolor="#cecece", label="No eligible seed starts")],
               loc="outside lower center", ncol=2, fontsize=7, frameon=False)
    for suffix in ("pdf", "png"):
        fig.savefig(out / f"paired_map.{suffix}", dpi=220)
    plt.close(fig)


def run(args):
    started = time.perf_counter()
    protocol_path = Path(args.protocol).resolve()
    protocol = json.loads(protocol_path.read_text())
    if not protocol.get("input_hashes"):
        raise ValueError("A frozen protocol with input_hashes is required")
    for name, expected in protocol["input_hashes"].items():
        if digest(ROOT / name) != expected:
            raise ValueError("Frozen input changed: " + name)
    if protocol.get("natural_primary_view") != "aligned_support":
        raise ValueError("Natural primary view must be frozen as aligned_support")
    out = Path(args.output)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Refusing to overwrite natural-cohort outcomes")
    configs = protocol.get("configs")
    if configs is None:
        configs = json.loads((ROOT / protocol["configs_path"]).read_text())
    if len({cfg["id"] for cfg in configs}) != len(configs):
        raise ValueError("Duplicate configuration id")
    model = json.loads((ROOT / protocol["bpe_model"]).read_text())
    merges = [tuple(pair) for pair in (model["merges"] if isinstance(model, dict) else model)]
    sequences = read_fasta(ROOT / protocol["cohort_fasta"])
    reference = fasta(ROOT / protocol["reference"])
    reference_accession = protocol["reference_accession"]
    if sequences.get(reference_accession) != reference:
        raise ValueError("Reference record and cohort reference differ")
    with (ROOT / protocol["divergence_tsv"]).open() as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    labels = {row["accession"]: row["label"] for row in metadata}
    expected_accessions = set(sequences) - {reference_accession}
    if len(labels) != len(metadata) or set(labels) != expected_accessions:
        raise ValueError("Cohort and accession label records do not reconcile")
    maps, provenance, coverage, events = {}, [], [], []
    for accession in labels:
        path, record = _map_source(accession)
        with np.load(path, allow_pickle=False) as data:
            r2q, q2r = validate_maps(reference, sequences[accession], data["ref_to_query"], data["query_to_ref"])
        maps[accession] = (r2q, q2r)
        provenance.append(record)
        ev = mutation_tracks(reference, sequences[accession], r2q, q2r)
        events.extend(dict(accession=accession, **e) for e in ev)
        support = alignment_support(r2q)
        mask = gap_neighborhood_mask(r2q, ev)
        pairs = np.flatnonzero(r2q >= 0)
        counts = {kind: sum((e["query_end"] - e["query_start"] if kind == "internal_insertion"
                            else e["reference_end"] - e["reference_start"])
                           for e in ev if e["kind"] == kind)
                  for kind in ("substitution", "internal_insertion", "internal_deletion")}
        denom = len(pairs) + counts["internal_insertion"] + counts["internal_deletion"]
        coverage.append(dict(accession=accession, label=labels[accession],
                             reference_bases=len(reference), query_bases=len(sequences[accession]),
                             aligned_pairs=len(pairs), aligned_support_bases=int(support.sum()),
                             terminal_reference_unaligned_bases=int((~support).sum()),
                             gap32_masked_reference_bases=int(mask.sum()),
                             outside_gap32_reference_bases=int((support & ~mask).sum()),
                             **counts, divergence=sum(counts.values()) / denom if denom else float("nan")))
    selected_accessions = protocol["map_accessions"]
    if len(set(selected_accessions)) != len(selected_accessions) or not set(selected_accessions) <= expected_accessions:
        raise ValueError("Invalid selected map accessions")
    summaries, lengths, map_rows, bins = [], [], [], []
    frequencies = ReferenceFrequencies(reference)
    for cfg in configs:
        print("NATURAL", cfg["id"], flush=True)
        selected_model = merges[:cfg["merges"]] if cfg["method"] == "bpe" else ()
        baseline = select(reference, cfg, selected_model)
        index = CompactIndex(reference, baseline, frequencies)
        for accession, label in labels.items():
            query = sequences[accession]
            r2q, q2r = maps[accession]
            rows = seed_status(reference, query, baseline, select(query, cfg, selected_model), r2q, q2r, index)
            meta = dict(accession=accession, label=label, config_id=cfg["id"],
                        method=cfg["method"], budget=cfg["budget"], primary=cfg.get("primary", False))
            for view in VIEWS:
                summaries.append(dict(**meta, view=view, **summarize_status(rows, view)))
                for length in sorted({row["seed_length"] for row in rows}):
                    subset = [row for row in rows if row["seed_length"] == length]
                    lengths.append(dict(**meta, view=view, seed_length=length, **summarize_status(subset, view)))
                if accession in selected_accessions:
                    bins.extend(dict(**meta, view=view, **row) for row in binned_status(rows, len(reference), view))
            if accession in selected_accessions:
                map_rows.extend(dict(**meta, **row) for row in rows)
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in [("retention.csv", summaries), ("survival_lengths.csv", lengths),
                       ("coverage.csv", coverage), ("mutation_tracks.csv", events),
                       ("map_seed_status.csv.gz", map_rows), ("map_bins.csv", bins)]:
        _write_csv(out / name, rows)
    plot_paired_maps(out, bins, events, configs, selected_accessions, labels, len(reference))
    receipt = dict(status="completed", protocol_sha256=digest(protocol_path),
                   source_sha256=digest(__file__), configs=len(configs), natural_targets=len(labels),
                   reference_accession=reference_accession, primary_view="aligned_support",
                   elapsed_seconds=time.perf_counter() - started,
                   alignment_provenance=provenance,
                   output_hashes={p.name: digest(p) for p in sorted(out.iterdir()) if p.is_file()},
                   conventions=dict(coordinates="0-based half-open; insertion start=end at right reference flank",
                                    denominator="whole reference seeds entirely within eligible support; bins by seed start",
                                    survival="every base maps consecutively and forward strings agree",
                                    conditional="selected_surviving/content_surviving; empty denominators NaN",
                                    frequencies="f_R all overlapping forward substrings; f_I selected index occurrences",
                                    gap32="union internal gap [a-32,b+32), clipped to aligned support; every seed base eligible",
                                    limitations="alignment-derived correspondence; no independent homology truth, clinical inference, or fragment placement"))
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protocol", required=True)
    parser.add_argument("--output", required=True)
    run(parser.parse_args())
