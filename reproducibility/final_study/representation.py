"""Representation properties explaining final group recovery and workload outcomes.

This AI-assisted extension preserves the group's selectors. Each clipped region
is independently processed; the full reference uses its validated cached index.
Full-reference substring counts and selected-index occurrence counts are distinct.
"""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import csv
import gc
import hashlib
import json
import time

import numpy as np

from final_study.methods import DNA, fasta, normalize, select
from final_study.offsets import CompactIndex, ReferenceFrequencies
from final_study.run import ROOT, digest, dump, get_model, load_index, read


def _write(path, rows, fields):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _spacing(sequence, starts):
    """Within-ACGT-run gaps only; invalid characters are explicit boundaries."""
    if len(starts) < 2:
        return np.empty(0, dtype=np.int64)
    starts = np.sort(starts)
    gaps = np.diff(starts)
    if any(base not in DNA for base in sequence):
        # Prefix count at x counts invalid bases strictly before position x.
        bad = np.fromiter((base not in DNA for base in sequence), dtype=np.int64)
        prefix = np.r_[0, np.cumsum(bad)]
        gaps = gaps[prefix[starts[1:]] == prefix[starts[:-1]]]
    return gaps


def summarize_occurrences(sequence, seeds=None, positions=None):
    """Return scalar metrics and length histogram for validated exact intervals.

    Either supply independently selected (start,string) seeds or CompactIndex's
    validated positions. Duplicate occurrence rows are errors, not extra density.
    No selected occurrence may extend past the clipped region boundary.
    """
    sequence = normalize(sequence)
    if (seeds is None) == (positions is None):
        raise ValueError("Supply seeds or validated index positions, exclusively")
    if positions is not None:
        starts = np.concatenate(list(positions.values())).astype(np.int64) if positions else np.empty(0, dtype=np.int64)
        length_counts = Counter()
        for text, pos in positions.items():
            length_counts[len(text)] += len(pos)
        distinct = len(positions)
    else:
        starts_list = []
        length_counts = Counter()
        keys = set()
        seen = set()
        for start, text in seeds:
            if (not isinstance(start, (int, np.integer)) or isinstance(start, bool)
                    or not isinstance(text, str) or not text or set(text) - DNA
                    or start < 0 or start + len(text) > len(sequence)
                    or sequence[start:start + len(text)] != text):
                raise ValueError("Seed is not an exact whole interval inside the region")
            if (start, text) in seen:
                raise ValueError("Duplicate selected occurrence")
            seen.add((start, text))
            starts_list.append(start)
            length_counts[len(text)] += 1
            keys.add(text)
        starts = np.asarray(starts_list, dtype=np.int64)
        distinct = len(keys)
    count = int(sum(length_counts.values()))
    callable_bases = sum(base in DNA for base in sequence)
    length_values = np.asarray(sorted(length_counts), dtype=np.int32)
    weights = np.asarray([length_counts[length] for length in length_values], dtype=np.int64)
    lengths = np.repeat(length_values, weights)
    gaps = _spacing(sequence, starts)
    mean_gap = float(gaps.mean()) if len(gaps) else None
    metrics = dict(
        seed_count=count,
        callable_bases=callable_bases,
        density=count / callable_bases if callable_bases else None,
        distinct_strings=distinct,
        mean_length=float(lengths.mean()) if count else None,
        median_length=float(np.median(lengths)) if count else None,
        min_length=int(lengths.min()) if count else None,
        max_length=int(lengths.max()) if count else None,
        p05_length=float(np.quantile(lengths, .05)) if count else None,
        p95_length=float(np.quantile(lengths, .95)) if count else None,
        gap_count=len(gaps),
        mean_gap=mean_gap,
        gap_cv=float(gaps.std(ddof=0) / mean_gap) if mean_gap else None,
        max_gap=int(gaps.max()) if len(gaps) else None,
    )
    return metrics, [dict(seed_length=int(length), occurrence_count=int(n))
                     for length, n in sorted(length_counts.items())]


def full_reference_frequencies(index):
    """Return key order, f_R and f_I arrays without per-key count memoization.

    Group exact strings by length and search collision-free sorted uint64 windows.
    There are no reverse-complement matches, frequency filters or hit caps.
    Strings longer than31 use overlapping str.find through the small BPE cache.
    """
    if not isinstance(index, CompactIndex):
        raise TypeError("Expected a validated CompactIndex")
    groups = defaultdict(list)
    for key in index.positions:
        groups[len(key)].append(key)
    keys = []
    full = []
    selected = []
    lut = np.zeros(256, dtype=np.uint64)
    for i, base in enumerate(b"ACGT"):
        lut[base] = i
    for length, texts in sorted(groups.items()):
        texts.sort()
        if length <= 31:
            windows = index.frequencies._windows(length)
            values = np.frombuffer("".join(texts).encode("ascii"), dtype=np.uint8).reshape(-1, length)
            codes = np.zeros(len(texts), dtype=np.uint64)
            for j in range(length):
                codes <<= np.uint64(2)
                codes |= lut[values[:, j]]
            freq = (np.searchsorted(windows, codes, side="right") -
                    np.searchsorted(windows, codes, side="left")).astype(np.int64)
        else:
            freq = np.fromiter((index.frequency(text) for text in texts), dtype=np.int64)
        ix = np.fromiter((len(index.positions[text]) for text in texts), dtype=np.int64)
        if np.any(ix <= 0) or np.any(freq < ix):
            raise AssertionError("Selected-index occurrences must be a subset of all exact occurrences")
        keys.extend(texts)
        full.append(freq)
        selected.append(ix)
    return keys, (np.concatenate(full) if full else np.empty(0, dtype=np.int64)), (np.concatenate(selected) if selected else np.empty(0, dtype=np.int64))


def frequency_summaries(index):
    """Occurrence-weighted frequency histograms plus exact uniqueness counts."""
    keys, full, selected = full_reference_frequencies(index)
    hist = []
    for kind, frequencies in [("full_reference", full), ("selected_index", selected)]:
        # Weight each string by the number of selected occurrences, not one vote.
        counts = defaultdict(lambda: [0, 0])
        for frequency, weight in zip(frequencies, selected):
            row = counts[int(frequency)]
            row[0] += 1
            row[1] += int(weight)
        hist.extend(dict(frequency_scope=kind, frequency=frequency,
                         distinct_string_count=value[0], selected_occurrence_count=value[1])
                    for frequency, value in sorted(counts.items()))
    total = int(selected.sum())
    n_full_unique = int(selected[full == 1].sum())
    n_index_unique = int(selected[selected == 1].sum())
    metrics = dict(full_reference_unique_occurrences=n_full_unique,
                   selected_index_unique_occurrences=n_index_unique,
                   full_reference_unique_fraction=n_full_unique / total if total else None,
                   selected_index_unique_fraction=n_index_unique / total if total else None,
                   frequency_occurrence_denominator=total)
    return metrics, hist


def run(args):
    protocol_path = Path(args.protocol)
    protocol = read(protocol_path)
    for path, expected in protocol["input_hashes"].items():
        if digest(ROOT / path) != expected:
            raise ValueError("Frozen input changed: " + path)
    ctx = protocol["contexts"][args.context]
    reference = fasta(ROOT / ctx["reference"])
    calibration = ROOT / ctx["calibration"]
    calibration_receipt = read(calibration / "receipt.json")
    configs = [cfg for cfg in read(calibration / "configs.json") if cfg["id"] in ctx.get("representation_config_ids",ctx["config_ids"])]
    out = Path(args.output)
    if (out / "representation.csv").exists():
        raise FileExistsError("Refusing to overwrite representation outcomes")
    out.mkdir(parents=True, exist_ok=True)
    summaries, lengths, frequencies, receipts = [], [], [], []
    started = time.perf_counter()
    for cfg in configs:
        print("REPRESENTATION", args.context, cfg["id"], flush=True)
        model = get_model(calibration, cfg)
        index, index_meta = load_index(reference, cfg, calibration, ROOT / "outputs/final/indexes" / args.context)
        metadata = dict(context=args.context, config_id=cfg["id"], method=cfg["method"],
                        budget=cfg["budget"], training_regime=cfg.get("training", ""))
        summary, bylength = summarize_occurrences(reference, positions=index.positions)
        frequency_metrics, histogram = frequency_summaries(index)
        model_bytes = (calibration / (cfg["model_hash"] + ".json")).stat().st_size if cfg["method"] == "bpe" else 0
        cost = dict(index_bytes=index_meta["index_bytes"], model_bytes=model_bytes,
                    combined_bytes=index_meta["index_bytes"] + model_bytes)
        summaries.append(dict(**metadata, region="full_index", start=0, end=len(reference), **summary, **frequency_metrics, **cost))
        lengths.extend(dict(**metadata, region="full_index", **row) for row in bylength)
        frequencies.extend(dict(**metadata, region="full_index", **row) for row in histogram)
        receipts.append(dict(config_id=cfg["id"], **index_meta))
        # Release the large key index before independent clipped-region selection.
        del index
        gc.collect()
        regions = [("reference_training", calibration_receipt["training_region"]),
                   ("calibration", calibration_receipt["calibration_region"]),
                   ("query_source_region", calibration_receipt["evaluation_region"])]
        for name, (start, end) in regions:
            segment = reference[start:end]
            seeds = select(segment, cfg, model)
            summary, bylength = summarize_occurrences(segment, seeds=seeds)
            summaries.append(dict(**metadata, region=name, start=start, end=end, **summary,
                                  **{key: None for key in frequency_metrics}, **{key: None for key in cost}))
            lengths.extend(dict(**metadata, region=name, **row) for row in bylength)
            del seeds
            gc.collect()
    fields = list(summaries[0]) if summaries else ["context", "config_id", "region"]
    _write(out / "representation.csv", summaries, fields)
    _write(out / "seed_length_histogram.csv", lengths,
           ["context", "config_id", "method", "budget", "training_regime", "region", "seed_length", "occurrence_count"])
    _write(out / "frequency_histogram.csv", frequencies,
           ["context", "config_id", "method", "budget", "training_regime", "region", "frequency_scope", "frequency", "distinct_string_count", "selected_occurrence_count"])
    dump(out / "receipt.json", dict(status="completed", context=args.context,
         protocol_sha256=digest(protocol_path), configurations=len(configs), rows=len(summaries),
         elapsed_seconds=time.perf_counter() - started, indexes=receipts,
         output_hashes={name: digest(out / name) for name in ["representation.csv", "seed_length_histogram.csv", "frequency_histogram.csv"]},
         conventions={"quantiles": "NumPy linear quantiles of occurrence-weighted lengths",
                      "gaps": "Consecutive selected starts within a callable ACGT run; population CV, no cross-ambiguity gaps",
                      "frequency_scope": "Full index only; f_R all overlapping forward-reference substrings, f_I selected-index occurrences",
                      "training_region": "Complete reference-adapted training; no held-out vocabulary claim",
                      "empty": "Blank CSV values mean undefined, not zero",
                      "storage": "Same validated compact index serialization; BPE model JSON bytes reported separately"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protocol", required=True)
    parser.add_argument("--context", choices=["wuhan", "ecoli"], required=True)
    parser.add_argument("--output", required=True)
    run(parser.parse_args())
