"""Independent hand examples and adversarial full-span/map-denominator checks."""
import math
import unittest

import numpy as np

from final_study.natural import (alignment_support, binned_status, gap_neighborhood_mask,
                                 mutation_tracks, seed_status, summarize_status, validate_maps)
from final_study.offsets import CompactIndex


def inverse(mapping, n):
    result = np.full(n, -1, dtype=np.int64)
    for q, r in enumerate(mapping):
        if r >= 0:
            result[r] = q
    return result


class NaturalTests(unittest.TestCase):
    def test_same_start_and_text_do_not_rescue_insertion_crossing(self):
        reference, query = "AAAA", "AAAAA"
        q2r = np.array([0, 1, -1, 2, 3])
        rows = seed_status(reference, query, [(0, "AA"), (1, "AAA")],
                           [(0, "AA"), (1, "AAA")], inverse(q2r, 4), q2r)
        self.assertEqual([r["content_surviving"] for r in rows], [1, 0])
        self.assertEqual([r["selected_surviving"] for r in rows], [1, 0])

    def test_same_start_and_text_do_not_rescue_deletion_crossing(self):
        q2r = np.array([0, 2, 3])
        rows = seed_status("AAAA", "AAA", [(0, "AA"), (2, "AA")],
                           [(0, "AA"), (1, "AA")], inverse(q2r, 4), q2r)
        self.assertEqual([r["content_surviving"] for r in rows], [0, 1])

    def test_content_and_reselection_have_distinct_denominators(self):
        rows = seed_status("ACGT", "ACAT", [(0, "AC"), (2, "GT")], [],
                           np.arange(4), np.arange(4))
        stats = summarize_status(rows)
        self.assertEqual((stats["baseline_count"], stats["content_surviving"], stats["selected_surviving"]), (2, 1, 0))
        self.assertEqual(stats["content_retention"], .5)
        self.assertEqual(stats["selected_retention"], 0)
        self.assertEqual(stats["conditional_reselection"], 0)
        empty = summarize_status([])
        self.assertTrue(math.isnan(empty["selected_retention"]))
        self.assertTrue(math.isnan(empty["conditional_reselection"]))
        dead = seed_status("AAA", "CCC", [(0, "AAA")], [], np.arange(3), np.arange(3))
        self.assertTrue(math.isnan(summarize_status(dead)["conditional_reselection"]))

    def test_aligned_support_requires_whole_interval_but_keeps_internal_gaps(self):
        q2r = np.array([2, 3, 5, 6])
        r2q = inverse(q2r, 8)
        rows = seed_status("A" * 8, "A" * 4, [(1, "AA"), (3, "AAA"), (6, "AA")],
                           [], r2q, q2r)
        self.assertEqual([r["aligned_support"] for r in rows], [0, 1, 0])
        self.assertEqual(summarize_status(rows)["baseline_count"], 1)
        self.assertEqual(summarize_status(rows)["content_surviving"], 0)
        self.assertEqual(summarize_status(rows)["terminal_unsupported_seed_count"], 2)
        self.assertEqual(summarize_status(rows, "all_reference")["baseline_count"], 3)

    def test_terminal_overhangs_are_separate_from_internal_mutations(self):
        q2r = np.array([-1, 2, 3, -1, 5, 6, -1])
        events = mutation_tracks("A" * 9, "AACAAAA", inverse(q2r, 9), q2r)
        kinds = [e["kind"] for e in events]
        self.assertEqual(kinds.count("terminal_reference_unaligned"), 2)
        self.assertEqual(kinds.count("terminal_query_unaligned"), 2)
        self.assertEqual(kinds.count("substitution"), 1)
        self.assertEqual(kinds.count("internal_deletion"), 1)
        self.assertEqual(kinds.count("internal_insertion"), 1)
        insertion = next(e for e in events if e["kind"] == "internal_insertion")
        self.assertEqual((insertion["reference_start"], insertion["reference_end"]), (5, 5))
        self.assertEqual((insertion["query_start"], insertion["query_end"]), (3, 4))

    def test_gap32_rejects_seed_overlapping_mask_even_if_start_is_outside(self):
        q2r = np.r_[np.arange(100), -1, np.arange(100, 200)]
        r2q = inverse(q2r, 200)
        rows = seed_status("A" * 200, "A" * 201,
                           [(60, "A" * 10), (50, "A" * 10), (132, "A" * 5)],
                           [], r2q, q2r)
        self.assertEqual([(r["reference_start"], r["outside_gap32"]) for r in rows], [(50, 1), (60, 0), (132, 1)])
        events = mutation_tracks("A" * 200, "A" * 201, r2q, q2r)
        self.assertEqual(np.flatnonzero(gap_neighborhood_mask(r2q, events)).tolist(), list(range(68, 132)))

    def test_terminal_gaps_do_not_generate_gap_masks(self):
        q2r = np.arange(10, 90)
        r2q = inverse(q2r, 100)
        events = mutation_tracks("A" * 100, "A" * 80, r2q, q2r)
        self.assertFalse(gap_neighborhood_mask(r2q, events).any())
        self.assertEqual(int(alignment_support(r2q).sum()), 80)

    def test_bins_assign_by_start_include_last_partial_bin_and_keep_nan(self):
        reference = "A" * 1001
        seeds = [(499, "AAA"), (500, "AA"), (1000, "A")]
        rows = seed_status(reference, reference, seeds, seeds, np.arange(1001), np.arange(1001))
        bins = binned_status(rows, len(reference))
        self.assertEqual([r["baseline_count"] for r in bins], [1, 1, 1])
        self.assertEqual(bins[-1]["bin_end"], 1001)
        self.assertEqual(sum(r["selected_surviving"] for r in bins), 3)
        sparse = binned_status(rows[:1], len(reference))
        self.assertTrue(math.isnan(sparse[1]["selected_loss"]))
        self.assertEqual(sparse[0]["selected_loss"], 0)

    def test_full_reference_and_selected_index_frequencies_are_distinct(self):
        reference = "AAAAA"
        seeds = [(1, "AA")]
        index = CompactIndex(reference, seeds)
        row = seed_status(reference, reference, seeds, seeds, np.arange(5), np.arange(5), index)[0]
        self.assertEqual((row["f_R"], row["f_I"]), (4, 1))
        with self.assertRaisesRegex(ValueError, "does not match"):
            seed_status(reference, reference, [(0, "AA")], seeds, np.arange(5), np.arange(5), index)

    def test_malformed_maps_fail_before_scoring(self):
        for r2q, q2r in [(np.array([0, 1]), np.array([0, 0])),
                         (np.array([0, 1]), np.array([0, -1])),
                         (np.array([0, 1]), np.array([0, 2])),
                         (np.array([0., 1.]), np.array([0, 1])),
                         (np.array([0]), np.array([0, 1]))]:
            with self.assertRaises(ValueError):
                validate_maps("AA", "AA", r2q, q2r)

    def test_invalid_or_duplicate_seed_intervals_fail(self):
        for seeds in [[(0, "ACGTA")], [(0, "AG")], [(0, "AC"), (0, "AC")], [(-1, "A")]]:
            with self.assertRaises(ValueError):
                seed_status("ACGT", "ACGT", seeds, [], np.arange(4), np.arange(4))

    def test_unaligned_pair_has_undefined_primary_and_zero_all_reference_survival(self):
        rows = seed_status("AAAA", "CCC", [(0, "AA")], [], np.full(4, -1), np.full(3, -1))
        self.assertTrue(math.isnan(summarize_status(rows)["content_retention"]))
        self.assertEqual(summarize_status(rows, "all_reference")["content_retention"], 0)

    def test_randomized_independent_reference_map_oracle(self):
        rng = np.random.default_rng(509)
        for _ in range(60):
            reference = "".join(rng.choice(list("ACGT"), 35))
            query, mapping = [], []
            for r, base in enumerate(reference):
                if rng.random() < .12:
                    query.append("A"); mapping.append(-1)
                if rng.random() < .12:
                    continue
                query.append(base if rng.random() > .10 else "C")
                mapping.append(r)
            query = "".join(query)
            q2r = np.asarray(mapping, dtype=int)
            r2q = inverse(q2r, len(reference))
            seeds = [(p, reference[p:p + length]) for p in range(30) for length in (1, 3, 5)]
            selected = {(q, query[q:q + length]) for q in range(len(query)) for length in (1, 3, 5)
                        if q + length <= len(query) and rng.random() < .5}
            observed = seed_status(reference, query, seeds, selected, r2q, q2r)
            for row in observed:
                p, length = row["reference_start"], row["seed_length"]
                positions = list(r2q[p:p + length])
                # Independent oracle scans reference-to-query coordinates and
                # compares individual bases; production scans query-to-reference.
                content = (positions[0] >= 0 and all(positions[j] == positions[0] + j for j in range(length))
                           and all(reference[p + j] == query[positions[j]] for j in range(length)))
                self.assertEqual(row["content_surviving"], int(content))
                self.assertEqual(row["selected_surviving"], int(content and (positions[0], reference[p:p + length]) in selected))


if __name__ == "__main__":
    unittest.main()
