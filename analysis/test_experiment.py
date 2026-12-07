"""Independent semantic fixtures for the new experimental scoring primitives.

AI assistance: Codex wrote these tests from hand-computed cases recorded before
the scoring framework existed. The tests exercise real functions; they are not
evidence that final experiments or biological claims have been validated.
"""

import json
from pathlib import Path
import unittest

import numpy as np

from experiment import alignment_span
from experiment_core import (
    ExactIndex,
    gap_neighborhood_mask,
    mutate,
    retention,
    score_query,
    select,
    validate_map,
)


ROOT = Path(__file__).resolve().parent


class ExactLookupFixtures(unittest.TestCase):
    def test_all_preimplementation_hand_computed_hit_cases(self):
        fixture = json.loads(
            (ROOT / "research/evidence/correctness_review/metric_fixtures.json").read_text()
        )
        key_map = {
            "occurrence_pair_hits": "hit_pairs",
            "distinct_reference_positions": "candidate_positions",
        }
        for case in fixture["cases"]:
            with self.subTest(case=case["id"]):
                ref_seeds = [tuple(seed) for seed in case["reference_seeds"]]
                query_seeds = [tuple(seed) for seed in case["query_seeds"]]
                index = ExactIndex(case["reference"], ref_seeds)
                metrics, lengths = score_query(
                    case["reference"], case["query"], np.array(case["phi"]), query_seeds, index
                )
                for name, expected in case["expected"].items():
                    if name == "full_frequency_AA":
                        self.assertEqual(index.frequency("AA"), expected)
                    elif name == "index_frequency_AA":
                        self.assertEqual(len(index.positions["AA"]), expected)
                    else:
                        self.assertEqual(metrics[key_map.get(name, name)], expected)
                self.assertEqual(metrics["any_correct"], int(case["expected"]["correct_hits"] > 0))
                self.assertEqual(metrics["informative"], int(case["expected"]["informative_hits"] > 0))
                self.assertEqual(metrics["query_seed_count"], len(query_seeds))
                for field in ("query_seed_count", "hit_pairs", "correct_hits", "informative_hits"):
                    self.assertEqual(sum(row[field] for row in lengths), metrics[field])

    def test_overlapping_full_frequency_and_sparse_index_frequency_are_distinct(self):
        index = ExactIndex("AAAA", [(0, "AA"), (2, "AA")])
        self.assertEqual(index.frequency("AA"), 3)
        self.assertEqual(index.frequency("A"), 4)
        self.assertEqual(index.frequency("AAA"), 2)
        self.assertEqual(index.frequency("AAAAA"), 0)
        self.assertEqual(len(index.positions["AA"]), 2)
        self.assertEqual(index.hits([(0, "AA"), (1, "AA")]), {"hit_pairs": 4, "candidate_positions": 2})

    def test_shared_frequency_cache_is_bound_to_reference_content(self):
        cache = {}
        first = ExactIndex("AAAA", [(0, "AA")], frequency_cache=cache)
        second = ExactIndex("ACGT", [(0, "AC")], frequency_cache=cache)
        self.assertEqual(first.frequency("AA"), 3)
        self.assertEqual(second.frequency("AA"), 0)
        self.assertEqual(second.frequency("AC"), 1)

    def test_length_rows_retain_genome_and_selected_index_counts(self):
        index = ExactIndex("AAAA", [(0, "AA"), (2, "AA")])
        _, rows = score_query("AAAA", "AAA", [1, 2, 3], [(0, "AA"), (2, "A")], index)
        self.assertEqual(
            rows,
            [
                {"length": 1, "query_seed_count": 1, "full_frequency_sum": 4,
                 "index_frequency_sum": 0, "unique_query_seeds": 0, "hit_pairs": 0,
                 "correct_hits": 0, "informative_hits": 0},
                {"length": 2, "query_seed_count": 1, "full_frequency_sum": 3,
                 "index_frequency_sum": 2, "unique_query_seeds": 0, "hit_pairs": 2,
                 "correct_hits": 0, "informative_hits": 0},
            ],
        )

    def test_full_reference_competitors_outside_source_region_are_retained(self):
        # Query derives from [4,6), but the exact hit at0 still contributes.
        index = ExactIndex("ACGTAC", [(0, "AC"), (4, "AC")])
        metrics, _ = score_query("ACGTAC", "AC", [4, 5], [(0, "AC")], index)
        self.assertEqual((metrics["hit_pairs"], metrics["candidate_positions"]), (2, 2))
        self.assertEqual((metrics["correct_hits"], metrics["informative_hits"]), (1, 0))

    def test_empty_query_retains_explicit_failure_counts(self):
        metrics, rows = score_query("ACGT", "", np.array([], dtype=np.int64), [], ExactIndex("ACGT", [(0, "AC")]))
        self.assertEqual(rows, [])
        for field in ("query_seed_count", "hit_pairs", "candidate_positions", "correct_hits", "informative_hits", "any_correct", "informative"):
            self.assertEqual(metrics[field], 0)
        self.assertEqual((metrics["no_seed"], metrics["no_hit"]), (1, 1))

    def test_invalid_reference_occurrences_are_rejected(self):
        for seeds in ([(0, "")], [(0, "AN")], [(-1, "AC")], [(3, "TA")], [(0, "AC"), (0, "AC")]):
            with self.subTest(seeds=seeds), self.assertRaises(ValueError):
                ExactIndex("ACGT", seeds)

    def test_invalid_or_duplicate_query_occurrences_are_rejected(self):
        index = ExactIndex("ACGT", [(0, "AC")])
        for seeds in ([(0, "")], [(0, "AC"), (0, "AC")], [(-1, "AC")], [(3, "TA")]):
            with self.subTest(seeds=seeds), self.assertRaises(ValueError):
                score_query("ACGT", "ACGT", np.arange(4), seeds, index)
        with self.assertRaises(ValueError):
            score_query("ACGT", "AN", [0, 1], [(1, "N")], index)

    def test_scorer_rejects_index_for_another_reference(self):
        with self.assertRaises(ValueError):
            score_query("ACGT", "AC", [0, 1], [(0, "AC")], ExactIndex("ACAC", [(0, "AC"), (2, "AC")]))

    def test_deterministic_serialization_counts_actual_bytes(self):
        first = ExactIndex("ACGTAC", [(2, "GT"), (4, "AC"), (0, "AC")])
        second = ExactIndex("ACGTAC", [(0, "AC"), (2, "GT"), (4, "AC")])
        expected = b'{"AC":[0,4],"GT":[2]}\n'
        self.assertEqual(first.serialize(), expected)
        self.assertEqual(second.serialize(), expected)
        self.assertEqual(len(first.serialize()), len(expected))


class RetentionFixtures(unittest.TestCase):
    def test_identity_on_same_complete_fragment(self):
        seeds = [(0, "AC"), (2, "GT")]
        total, rows = retention("ACGT", "ACGT", seeds, seeds, np.arange(4))
        self.assertEqual((total["baseline_count"], total["content_surviving"], total["selected_surviving"], total["start_preserved"]), (2, 2, 2, 2))
        self.assertEqual((total["content_retention"], total["selected_retention"], total["conditional_reselection"]), (1.0, 1.0, 1.0))
        self.assertEqual(rows, [{"length": 2, "baseline_count": 2, "content_surviving": 2, "selected_surviving": 2, "start_preserved": 2}])

    def test_content_start_and_selected_survival_have_distinct_denominators(self):
        total, _ = retention("ACGT", "ACTT", [(0, "AC"), (2, "GT")], [(0, "AC"), (2, "TT")], np.arange(4))
        self.assertEqual((total["baseline_count"], total["start_preserved"], total["content_surviving"], total["selected_surviving"]), (2, 2, 1, 1))
        self.assertEqual((total["content_retention"], total["selected_retention"], total["conditional_reselection"]), (0.5, 0.5, 1.0))
        lost_selection, _ = retention("ACA", "TCA", [(1, "C")], [(0, "T")], np.arange(3))
        self.assertEqual((lost_selection["content_surviving"], lost_selection["selected_surviving"], lost_selection["start_preserved"]), (1, 0, 0))
        self.assertEqual(lost_selection["conditional_reselection"], 0.0)

    def test_internal_deletion_is_a_loss_not_postmutation_exclusion(self):
        total, _ = retention("ACGT", "AGT", [(0, "AC"), (2, "GT")], [(0, "AG"), (1, "GT")], [0, 2, 3])
        self.assertEqual((total["baseline_count"], total["content_surviving"], total["selected_surviving"]), (2, 1, 1))
        self.assertEqual(total["content_retention"], 0.5)

    def test_identical_repeated_content_does_not_rescue_deletion(self):
        total, _ = retention("AAAA", "AAA", [(0, "AAA")], [(0, "AAA")], [0, 2, 3])
        self.assertEqual((total["baseline_count"], total["content_surviving"], total["selected_surviving"], total["start_preserved"]), (1, 0, 0, 1))
        self.assertIsNone(total["conditional_reselection"])

    def test_insertion_inside_seed_loses_content_but_between_seeds_does_not(self):
        inside, _ = retention("ACGT", "ATCGT", [(0, "AC"), (2, "GT")], [(0, "AT"), (3, "GT")], [0, -1, 1, 2, 3])
        between, _ = retention("ACGT", "ACTGT", [(0, "AC"), (2, "GT")], [(0, "AC"), (3, "GT")], [0, 1, -1, 2, 3])
        self.assertEqual((inside["baseline_count"], inside["content_surviving"]), (2, 1))
        self.assertEqual((between["baseline_count"], between["content_surviving"]), (2, 2))

    def test_global_offset_and_inserted_prefix_preserve_source_coordinates(self):
        total, _ = retention("ACGT", "TACGT", [(0, "AC"), (2, "GT")], [(1, "AC"), (3, "GT")], [-1, 100, 101, 102, 103], offset=100)
        self.assertEqual((total["baseline_count"], total["content_surviving"], total["selected_surviving"]), (2, 2, 2))

    def test_whole_span_eligibility_excludes_cross_boundary_seed(self):
        # The GT start at2 is eligible but its last base at3 is not.
        total, rows = retention("ACGT", "ACGT", [(0, "AC"), (2, "GT")], [(0, "AC"), (2, "GT")], np.arange(4), eligible=np.array([True, True, True, False]))
        self.assertEqual((total["baseline_count"], total["content_surviving"]), (1, 1))
        self.assertEqual(rows[0]["baseline_count"], 1)

    def test_wrong_eligibility_shape_or_length_is_an_error(self):
        for mask in (np.array([True, True]), np.ones((4, 1), dtype=bool)):
            with self.subTest(shape=mask.shape), self.assertRaises(ValueError):
                retention("ACGT", "ACGT", [(2, "GT")], [(2, "GT")], np.arange(4), eligible=mask)

    def test_empty_baseline_has_undefined_fractions_and_zero_counts(self):
        total, rows = retention("AC", "AC", [], [], [0, 1])
        self.assertEqual(rows, [])
        for field in ("baseline_count", "content_surviving", "selected_surviving", "start_preserved"):
            self.assertEqual(total[field], 0)
        for field in ("content_retention", "selected_retention", "conditional_reselection"):
            self.assertIsNone(total[field])

    def test_length_counts_sum_to_common_baseline_denominator(self):
        total, rows = retention("ACGT", "ACGT", [(0, "A"), (1, "CG"), (3, "T")], [(0, "A"), (1, "CG"), (3, "T")], np.arange(4))
        self.assertEqual([(r["length"], r["baseline_count"]) for r in rows], [(1, 2), (2, 1)])
        for field in ("baseline_count", "content_surviving", "selected_surviving", "start_preserved"):
            self.assertEqual(sum(r[field] for r in rows), total[field])


class MutationFixtures(unittest.TestCase):
    @staticmethod
    def rng(seed=17):
        return np.random.Generator(np.random.PCG64(seed))

    def test_zero_probability_is_identity_for_each_event_kind(self):
        for kind in ("none", "substitution", "insertion", "deletion"):
            with self.subTest(kind=kind):
                query, mapping, events = mutate("ACGT", kind, 0.0, self.rng(), offset=10)
                self.assertEqual(query, "ACGT")
                np.testing.assert_array_equal(mapping, [10, 11, 12, 13])
                self.assertEqual(events, [])

    def test_certain_substitution_changes_every_base_but_not_ancestry(self):
        query, mapping, events = mutate("ACGT", "substitution", 1.0, self.rng(), offset=10)
        self.assertEqual(len(query), 4)
        self.assertTrue(all(a != b for a, b in zip("ACGT", query)))
        self.assertTrue(set(query) <= set("ACGT"))
        np.testing.assert_array_equal(mapping, [10, 11, 12, 13])
        self.assertEqual(len(events), 4)
        self.assertEqual([e["source_position"] for e in events], [0, 1, 2, 3])
        self.assertEqual([e["before"] for e in events], list("ACGT"))
        self.assertEqual([e["after"] for e in events], list(query))

    def test_certain_deletion_removes_all_bases_and_preserves_event_count(self):
        query, mapping, events = mutate("ACGT", "deletion", 1.0, self.rng())
        self.assertEqual(query, "")
        self.assertEqual(mapping.tolist(), [])
        self.assertTrue(np.issubdtype(mapping.dtype, np.integer))
        self.assertEqual(len(events), 4)
        self.assertEqual([e["source_position"] for e in events], [0, 1, 2, 3])
        counts, _ = retention("ACGT", query, [(0, "AC"), (2, "GT")], [], mapping)
        self.assertEqual((counts["baseline_count"], counts["content_surviving"], counts["selected_surviving"]), (2, 0, 0))
        self.assertEqual((counts["content_retention"], counts["selected_retention"]), (0.0, 0.0))
        self.assertIsNone(counts["conditional_reselection"])

    def test_certain_insertion_uses_all_L_plus_one_interbase_sites(self):
        query, mapping, events = mutate("ACGT", "insertion", 1.0, self.rng(), offset=10)
        self.assertEqual(len(query), 9)
        self.assertEqual(query[1::2], "ACGT")
        np.testing.assert_array_equal(mapping, [-1, 10, -1, 11, -1, 12, -1, 13, -1])
        self.assertEqual([e["source_position"] for e in events], [0, 1, 2, 3, 4])
        self.assertEqual([e["query_position"] for e in events], [0, 2, 4, 6, 8])

    def test_same_generator_seed_reproduces_sequence_map_and_events(self):
        for kind in ("substitution", "insertion", "deletion"):
            with self.subTest(kind=kind):
                one = mutate("ACGT" * 20, kind, 0.25, self.rng(2026120701), offset=15000)
                two = mutate("ACGT" * 20, kind, 0.25, self.rng(2026120701), offset=15000)
                self.assertEqual(one[0], two[0])
                np.testing.assert_array_equal(one[1], two[1])
                self.assertEqual(one[2], two[2])

    def test_malformed_coordinates_are_rejected_by_scorer_contract(self):
        for mapping in ([0], [0.0, 1.0], [1, 1], [1, 0], [-2, 1], [0, 4]):
            with self.subTest(mapping=mapping), self.assertRaises(ValueError):
                validate_map("AC", mapping, 4)
        validate_map("AC", [-1, -1], 4)


class SelectionAndGapMaskFixtures(unittest.TestCase):
    def test_forward_selection_and_hard_ambiguity_boundaries(self):
        self.assertEqual(select("acgu", {"method": "minimizer", "k": 2, "w": 2}), [(1, "CG"), (2, "GT")])
        self.assertEqual(select("ACNTA", {"method": "bpe", "merges": 1}, [("A", "C")]), [(0, "AC"), (3, "T"), (4, "A")])

    def test_deleted_base_excludes_exact_radius_neighborhood(self):
        # Reference length7 with reference base3 deleted in query.
        r2q = [0, 1, 2, -1, 3, 4, 5]
        q2r = [0, 1, 2, 4, 5, 6]
        np.testing.assert_array_equal(gap_neighborhood_mask(r2q, q2r, radius=1), [False, False, True, True, True, False, False])

    def test_inserted_base_masks_both_sides_of_its_interbase_site(self):
        # An insertion at interbase site3 with radius1 excludes [2,4):
        # one reference base on either side. Unlike a deleted base, the
        # insertion itself occupies a zero-length reference interval.
        r2q = [0, 1, 2, 4, 5, 6, 7]
        q2r = [0, 1, 2, -1, 3, 4, 5, 6]
        np.testing.assert_array_equal(gap_neighborhood_mask(r2q, q2r, radius=1), [False, False, True, True, False, False, False])

    def test_terminal_unmapped_bases_do_not_create_internal_gap_neighborhoods(self):
        np.testing.assert_array_equal(gap_neighborhood_mask([-1, 0, 1, 2, -1], [1, 2, 3], radius=1), [False] * 5)


class AlignmentSpanFixtures(unittest.TestCase):
    def test_internal_substitution_insertion_and_deletion_have_explicit_denominators(self):
        # Aligned columns: reference A-CGTA, query ATC-GA.
        # Four base pairs, one mismatch, one inserted and one deleted base.
        span = alignment_span("ACGTA", "ATCGA", np.array([0, 2, -1, 3, 4]), np.array([0, -1, 1, 3, 4]), 0, 5)
        self.assertEqual((span["aligned_pairs"], span["substitutions"], span["inserted_bases"], span["deleted_bases"]), (4, 1, 1, 1))
        self.assertEqual((span["query_start"], span["query_end"], span["reference_start"], span["reference_end"]), (0, 5, 0, 5))
        self.assertEqual(span["divergence"], 0.5)
        self.assertEqual(span["substitution_fraction"], 0.25)

    def test_interval_clipping_removes_outside_insertion_but_keeps_internal_deletion(self):
        span = alignment_span("ACGTA", "ATCGA", np.array([0, 2, -1, 3, 4]), np.array([0, -1, 1, 3, 4]), 1, 5)
        self.assertEqual((span["query_start"], span["query_end"]), (2, 5))
        self.assertEqual((span["aligned_pairs"], span["substitutions"], span["inserted_bases"], span["deleted_bases"]), (3, 1, 0, 1))
        self.assertEqual(span["divergence"], 0.5)
        self.assertEqual(span["substitution_fraction"], 1 / 3)


if __name__ == "__main__":
    unittest.main()
