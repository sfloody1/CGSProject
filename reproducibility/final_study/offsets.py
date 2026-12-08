"""Exact, forward-only source-offset consensus and anchor evaluation.

AI-assisted implementation; historical V2 is unchanged. All ranking happens
without source truth. This module counts every selected-index exact occurrence
pair; it never suppresses frequent strings or truncates difficult queries.

Coordinates are zero-based half-open. Query occurrence identity is (start,text),
which implies length. Duplicate copies of that same occurrence are deduplicated.
Different lengths at the same start remain different occurrences.
"""
from collections import Counter, OrderedDict, defaultdict
from dataclasses import dataclass
import hashlib
from numbers import Integral
from pathlib import Path
import struct

import numpy as np

DNA = frozenset("ACGT")
MAGIC = b"V3IDX1\n"
CATEGORIES = ("unique_correct", "tie_includes_correct", "tie_excludes_correct",
              "incorrect_unique", "no_feasible")


def _integer(value, name):
    if not isinstance(value, Integral) or isinstance(value, bool):
        raise ValueError(f"{name} must be an integer")
    return int(value)


def _seeds(seeds, length, sequence=None):
    """Validate full intervals and canonicalize duplicate occurrence rows."""
    distinct = set()
    for start, text in seeds:
        start = _integer(start, "seed start")
        if (not isinstance(text, str) or not text or set(text) - DNA or
                start < 0 or start + len(text) > length):
            raise ValueError("Seed must be a nonempty forward DNA interval")
        if sequence is not None and sequence[start:start + len(text)] != text:
            raise ValueError("Seed text does not equal the sequence interval")
        distinct.add((start, text))
    return sorted(distinct)


class ReferenceFrequencies:
    """All-overlapping-reference string frequencies, distinct from index counts.

    Exact A/C/G/T windows of length <=31 have collision-free uint64 2-bit codes.
    Sorted code arrays are cached for at most two lengths by default, bounding
    the large-reference array cache to approximately 16*reference_length bytes.
    String counts are memoized, and longer strings use overlapping str.find.
    No reverse-complement collapse or record-boundary crossing is performed.
    """
    def __init__(self, reference, max_cached_lengths=2):
        if not isinstance(reference, str) or any(ord(x) > 127 for x in reference):
            raise ValueError("Reference must be an ASCII sequence")
        if max_cached_lengths < 1:
            raise ValueError("At least one length must fit in the frequency cache")
        self.reference = reference
        self.max_cached_lengths = int(max_cached_lengths)
        self._arrays = OrderedDict()
        self._histograms = {}
        self._counts = {}
        self._encoded = None

    def _windows(self, length):
        if length in self._arrays:
            self._arrays.move_to_end(length)
            return self._arrays[length]
        n = len(self.reference) - length + 1
        if n <= 0:
            codes = np.empty(0, dtype=np.uint64)
        else:
            if self._encoded is None:
                table = np.full(256, 255, dtype=np.uint8)
                table[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)
                self._encoded = table[np.frombuffer(self.reference.encode("ascii"), dtype=np.uint8)]
            codes = np.zeros(n, dtype=np.uint64)
            valid = np.ones(n, dtype=bool)
            for j in range(length):
                part = self._encoded[j:j+n]
                codes <<= np.uint64(2)
                codes |= np.asarray(part & 3, dtype=np.uint64)
                valid &= part < 4
            if not np.all(valid):
                codes = codes[valid]
            codes.sort()
        self._arrays[length] = codes
        while len(self._arrays) > self.max_cached_lengths:
            self._arrays.popitem(last=False)
        return codes

    def count(self, text):
        if not isinstance(text, str) or not text or set(text) - DNA:
            raise ValueError("Frequency requires a nonempty ACGT string")
        if text not in self._counts:
            if len(text) <= 31:
                code = 0
                for base in text:
                    code = (code << 2) | "ACGT".index(base)
                length = len(text)
                if length <= 8:
                    # Small alphabets fit compact complete histograms. Keeping
                    # these avoids LRU thrashing for variable-length BPE tokens.
                    if length not in self._histograms:
                        values = self._windows(length)
                        self._histograms[length] = np.bincount(values.astype(np.int64), minlength=4**length)
                        self._arrays.pop(length, None)
                    n = int(self._histograms[length][code])
                else:
                    values = self._windows(length)
                    code = np.uint64(code)
                    n = int(np.searchsorted(values, code, side="right") -
                            np.searchsorted(values, code, side="left"))
            else:
                n, start = 0, 0
                while (start := self.reference.find(text, start)) >= 0:
                    n += 1
                    start += 1
            self._counts[text] = n
        return self._counts[text]

    def clear_lengths(self):
        self._arrays.clear()


@dataclass
class OffsetEvaluation:
    """Truth-blind ranking plus transient votes used only for subsequent scoring.

    .metrics contains only scalar truth-blind quantities. .score(offset) returns
    a fresh scalar dictionary; it never changes votes or ranking. Dense arrays
    are per-query and can be released immediately after this object is scored.
    """
    metrics: dict
    reference_length: int
    query_length: int
    votes: object
    shift: int = 0

    def _support(self, offset):
        if not 0 <= offset <= self.reference_length - self.query_length:
            return 0
        if isinstance(self.votes, dict):
            return int(self.votes.get(offset, 0))
        return int(self.votes[offset + self.shift])

    def score(self, true_offset):
        """Score against truth only after all candidates have been ranked."""
        true_offset = _integer(true_offset, "true source offset")
        if self.query_length and not 0 <= true_offset <= self.reference_length - self.query_length:
            raise ValueError("True source must accommodate the complete query")
        m = dict(self.metrics)
        correct = self._support(true_offset)
        top = m["top_score"]
        top_count = m["top_offset_count"]
        inclusion = bool(top > 0 and correct == top)
        unique = top_count == 1
        if inclusion and unique:
            strongest_incorrect = m["second_score"]
        else:
            strongest_incorrect = top
        m.update(correct_offset_votes=correct,
                 strongest_incorrect_offset_votes=strongest_incorrect,
                 score_margin=correct - strongest_incorrect,
                 unique_correct=int(inclusion and unique),
                 tie_includes_correct=int(inclusion and top_count > 1),
                 tie_excludes_correct=int(not inclusion and top_count > 1),
                 incorrect_unique=int(not inclusion and unique),
                 no_feasible=int(top_count == 0),
                 correct_among_top=int(inclusion), tied=int(top_count > 1))
        m["outcome"] = next(key for key in CATEGORIES if m[key])
        if sum(m[key] for key in CATEGORIES) != 1:
            raise AssertionError("Recovery categories do not partition the query")
        return m


class CompactIndex:
    """Selected exact occurrence index, with deterministic portable serialization."""
    def __init__(self, reference, seeds, frequency_cache=None):
        if not isinstance(reference, str) or len(reference) > np.iinfo(np.int32).max:
            raise ValueError("Reference must fit signed 32-bit occurrence positions")
        self.reference = reference
        grouped = defaultdict(set)
        for start, text in seeds:
            # Stream construction rather than materializing all input occurrences.
            start = _integer(start, "reference seed start")
            if (not isinstance(text, str) or not text or set(text) - DNA or start < 0
                    or start + len(text) > len(reference) or reference[start:start+len(text)] != text):
                raise ValueError("Invalid exact reference seed interval")
            grouped[text].add(start)
        self.positions = {text: np.asarray(sorted(starts), dtype=np.int32)
                          for text, starts in grouped.items()}
        self.frequencies = frequency_cache if frequency_cache is not None else ReferenceFrequencies(reference)
        if not isinstance(self.frequencies, ReferenceFrequencies) or self.frequencies.reference != reference:
            raise ValueError("Full-reference frequency cache belongs to another reference")

    def frequency(self, text):
        return self.frequencies.count(text)

    def index_frequency(self, text):
        return len(self.positions.get(text, ()))

    def save(self, path):
        """Uncompressed format identical for every method; model bytes excluded.

        Header: magic, uint32 reference length, SHA256 reference, uint32 key count.
        Sorted entries: uint32 ASCII-key bytes, key, uint32 occurrence count,
        sorted little-endian signed-int32 starts. No timestamps or pickle data.
        """
        with Path(path).open("wb") as out:
            out.write(MAGIC)
            out.write(struct.pack("<I", len(self.reference)))
            out.write(hashlib.sha256(self.reference.encode("ascii")).digest())
            out.write(struct.pack("<I", len(self.positions)))
            for text in sorted(self.positions):
                key = text.encode("ascii")
                starts = self.positions[text]
                out.write(struct.pack("<I", len(key)))
                out.write(key)
                out.write(struct.pack("<I", len(starts)))
                out.write(starts.astype("<i4", copy=False).tobytes())
        return Path(path).stat().st_size

    @classmethod
    def load(cls, path, reference, frequency_cache=None):
        def read_exact(handle, n):
            value = handle.read(n)
            if len(value) != n:
                raise ValueError("Truncated index")
            return value
        with Path(path).open("rb") as inp:
            if read_exact(inp, len(MAGIC)) != MAGIC:
                raise ValueError("Wrong index format")
            n = struct.unpack("<I", read_exact(inp, 4))[0]
            digest = read_exact(inp, 32)
            if n != len(reference) or digest != hashlib.sha256(reference.encode("ascii")).digest():
                raise ValueError("Index reference mismatch")
            entries = struct.unpack("<I", read_exact(inp, 4))[0]
            obj = cls(reference, (), frequency_cache)
            previous = None
            for _ in range(entries):
                length = struct.unpack("<I", read_exact(inp, 4))[0]
                key = read_exact(inp, length).decode("ascii")
                count = struct.unpack("<I", read_exact(inp, 4))[0]
                starts = np.frombuffer(read_exact(inp, 4*count), dtype="<i4").copy()
                if (not key or set(key)-DNA or not count or
                        (previous is not None and key <= previous) or
                        np.any(starts < 0) or np.any(starts + len(key) > n) or
                        np.any(np.diff(starts) <= 0) or
                        any(reference[int(p):int(p)+len(key)] != key for p in starts)):
                    raise ValueError("Index entries violate exact interval contract")
                obj.positions[key] = starts
                previous = key
            if inp.read(1):
                raise ValueError("Trailing bytes in index")
        return obj

    def evaluate(self, query_seeds, query_length, strategy="auto"):
        """Enumerate exact votes without receiving a source coordinate.

        Sparse and dense paths produce identical results. The auto choice is
        based only on index hit burden and reference length. Ranking is over
        feasible complete-fragment starts, including zero and N-query_length.
        Raw negative/overhanging offsets still count toward raw workload.
        Empty queries have no candidates, and are retained as no-seed failures.
        """
        query_length = _integer(query_length, "query length")
        if query_length < 0:
            raise ValueError("Query length must be nonnegative")
        if strategy not in ("auto", "sparse", "dense"):
            raise ValueError("Unknown exact counting strategy")
        seeds = _seeds(query_seeds, query_length)
        hit_pairs = sum(self.index_frequency(text) for _, text in seeds)
        n = len(self.reference)
        dense = strategy == "dense" or (strategy == "auto" and hit_pairs > max(4096, n//4))
        metrics = dict(query_length=query_length, query_seed_count=len(seeds),
                       hit_pairs=hit_pairs, no_seed=int(not seeds), no_hit=int(hit_pairs == 0),
                       no_raw_hit=int(hit_pairs == 0))
        shift = query_length
        if dense:
            # Index positions are distinct for each string; each advanced-index
            # update has no repeated element. Sequential updates count distinct
            # query occurrences, even when the same text occurs at multiple q.
            dtype = np.uint16 if len(seeds) <= 65535 else np.uint32
            votes = np.zeros(n + query_length + 1, dtype=dtype)
            seen_positions = np.zeros(n, dtype=bool)
            for q, text in seeds:
                positions = self.positions.get(text)
                if positions is not None:
                    votes[positions.astype(np.int64) - q + shift] += 1
                    seen_positions[positions] = True
            metrics["candidate_positions"] = int(np.count_nonzero(seen_positions))
            metrics["raw_candidate_offsets"] = int(np.count_nonzero(votes))
            feasible = votes[shift:shift + n-query_length+1] if 0 < query_length <= n else np.empty(0, dtype=dtype)
            metrics["feasible_candidate_offsets"] = int(np.count_nonzero(feasible))
            top = int(feasible.max(initial=0))
            top_count = int(np.count_nonzero(feasible == top)) if top else 0
            second = int(feasible[feasible < top].max(initial=0)) if top else 0
        else:
            votes = Counter()
            seen_positions = set()
            for q, text in seeds:
                for raw_r in self.positions.get(text, ()):
                    r = int(raw_r)
                    votes[r-q] += 1
                    seen_positions.add(r)
            metrics["candidate_positions"] = len(seen_positions)
            metrics["raw_candidate_offsets"] = len(votes)
            feasible = {d:count for d,count in votes.items() if query_length > 0 and 0 <= d <= n-query_length}
            metrics["feasible_candidate_offsets"] = len(feasible)
            top = max(feasible.values(), default=0)
            top_count = sum(count == top for count in feasible.values()) if top else 0
            second = max((count for count in feasible.values() if count < top), default=0)
            votes = dict(votes)
            shift = 0
        metrics.update(top_score=top, top_offset_count=top_count, second_score=second,
                       infeasible_only=int(hit_pairs > 0 and not metrics["feasible_candidate_offsets"]),
                       ranking_candidates=metrics["feasible_candidate_offsets"])
        return OffsetEvaluation(metrics, n, query_length, votes, shift)

    def anchor_metrics(self, query, query_seeds, phi):
        """Full-span exact homologous anchors; phi is supplied only for scoring.

        phi[q] is an absolute reference coordinate or -1 for an inserted base.
        Coverage counts the union of query intervals of correct selected-index
        hits. Maximal uncovered length includes terminal regions; empty query
        coverage fraction is undefined (None), and maximal gap is zero.
        """
        seeds = _seeds(query_seeds, len(query), query)
        mapping = np.asarray(phi)
        if (mapping.ndim != 1 or len(mapping) != len(query) or
                (len(mapping) and not np.issubdtype(mapping.dtype, np.integer)) or
                np.any(mapping < -1) or np.any(mapping >= len(self.reference))):
            raise ValueError("One valid reference coordinate or -1 is required per query base")
        mapped = mapping[mapping >= 0]
        if len(mapped) > 1 and np.any(np.diff(mapped) <= 0):
            raise ValueError("Ancestral reference coordinates must increase strictly")
        covered = np.zeros(len(query), dtype=bool)
        correct = informative = full_sum = index_sum = unique = 0
        for q, text in seeds:
            f_r = self.frequency(text)
            positions = self.positions.get(text, ())
            f_i = len(positions)
            if f_r < f_i:
                raise AssertionError("Selected index frequency exceeds full reference frequency")
            full_sum += f_r
            index_sum += f_i
            unique += int(f_r == 1)
            r = int(mapping[q])
            slot = int(np.searchsorted(positions, r)) if f_i else 0
            hit = (r >= 0 and slot < f_i and int(positions[slot]) == r and
                   np.array_equal(mapping[q:q+len(text)], np.arange(r, r+len(text))) and
                   self.reference[r:r+len(text)] == text)
            if hit:
                correct += 1
                informative += int(f_r == 1)
                covered[q:q+len(text)] = True
        uncovered = np.flatnonzero(np.diff(np.r_[False, ~covered, False]))
        longest = int(np.max(uncovered[1::2] - uncovered[::2], initial=0))
        n = len(seeds)
        return dict(correct_hits=correct, informative_hits=informative,
                    any_correct=int(correct > 0), informative=int(informative > 0),
                    correct_covered_bases=int(covered.sum()),
                    correct_coverage=float(covered.mean()) if len(query) else None,
                    max_uncovered=longest, full_frequency_sum=full_sum,
                    index_frequency_sum=index_sum, unique_query_seeds=unique,
                    unique_query_fraction=unique/n if n else None)


def exact_oracle(reference, reference_seeds, query_seeds, query_length, true_offset):
    """Deliberately simple test-only occurrence-pair oracle (not production).

    Uses nested Python loops/sets and an explicitly enumerated top set. No NumPy
    accumulator or production ranking helper is used. Small inputs only.
    """
    ref = set(reference_seeds)
    qry = set(query_seeds)
    hits = {(q,r,text) for q,text in qry for r,other in ref if text == other}
    vote_sets = defaultdict(set)
    for q,r,text in hits:
        vote_sets[r-q].add((q,text))
    votes = {d:len(support) for d,support in vote_sets.items()}
    feasible = {d:s for d,s in votes.items() if query_length > 0 and 0 <= d <= len(reference)-query_length}
    highest = max(feasible.values(), default=0)
    top = {d for d,s in feasible.items() if s == highest}
    correct = feasible.get(true_offset, 0)
    wrong = max((s for d,s in feasible.items() if d != true_offset), default=0)
    result = dict(query_length=query_length, query_seed_count=len(qry), hit_pairs=len(hits),
                  no_seed=int(not qry), no_hit=int(not hits), no_raw_hit=int(not hits),
                  candidate_positions=len({r for _,r,_ in hits}), raw_candidate_offsets=len(votes),
                  feasible_candidate_offsets=len(feasible), ranking_candidates=len(feasible),
                  top_score=highest, top_offset_count=len(top),
                  second_score=max((s for s in feasible.values() if s < highest), default=0),
                  infeasible_only=int(bool(hits) and not feasible),
                  correct_offset_votes=correct, strongest_incorrect_offset_votes=wrong,
                  score_margin=correct-wrong,
                  unique_correct=int(top == {true_offset}),
                  tie_includes_correct=int(len(top)>1 and true_offset in top),
                  tie_excludes_correct=int(len(top)>1 and true_offset not in top),
                  incorrect_unique=int(len(top)==1 and true_offset not in top),
                  no_feasible=int(not top), correct_among_top=int(true_offset in top),
                  tied=int(len(top)>1))
    result["outcome"] = next(key for key in CATEGORIES if result[key])
    return result
