"""Small independent oracles for representation summaries and denominators."""
import unittest

import numpy as np

from final_study.methods import select
from final_study.offsets import CompactIndex
from final_study.representation import (
    frequency_summaries, full_reference_frequencies, summarize_occurrences,
)


class RepresentationTests(unittest.TestCase):
    def test_complete_segmentation_density_and_callable_bases(self):
        # AC|GT N AC|GT: four tokens partition eight callable bases.
        seq = "ACGTNACGT"
        seeds = [(0, "AC"), (2, "GT"), (5, "AC"), (7, "GT")]
        row, hist = summarize_occurrences(seq, seeds=seeds)
        self.assertEqual(row["callable_bases"], 8)
        self.assertEqual(row["seed_count"], 4)
        self.assertEqual(row["density"], 1 / row["mean_length"])
        self.assertEqual(row["gap_count"], 2)  # gap2->5 crosses N, excluded
        self.assertEqual(row["mean_gap"], 2)
        self.assertEqual(row["gap_cv"], 0)
        self.assertEqual(hist, [dict(seed_length=2, occurrence_count=4)])

    def test_occurrence_weighted_lengths_not_distinct_keys(self):
        seq = "AAACG"
        row, hist = summarize_occurrences(seq, seeds=[(0,"A"),(1,"A"),(2,"A"),(3,"CG")])
        self.assertEqual(row["distinct_strings"], 2)
        self.assertEqual(row["mean_length"], 1.25)
        self.assertEqual(row["median_length"], 1)
        self.assertEqual(row["min_length"], 1)
        self.assertEqual(row["max_length"], 2)
        self.assertAlmostEqual(row["p95_length"], 1.85)
        self.assertEqual(row["density"], .8)

    def test_full_vs_selected_frequency_manual(self):
        # AA occurs at0,1,2 (overlaps count), but only0 is indexed.
        seq = "AAAAC"
        index = CompactIndex(seq, [(0,"AA"),(3,"AC")])
        keys, full, selected = full_reference_frequencies(index)
        self.assertEqual(dict(zip(keys, full)), {"AA":3,"AC":1})
        self.assertEqual(list(selected), [1,1])
        row, hist = frequency_summaries(index)
        self.assertEqual(row["full_reference_unique_fraction"], .5)
        self.assertEqual(row["selected_index_unique_fraction"], 1)
        self.assertEqual(row["frequency_occurrence_denominator"], 2)
        self.assertEqual(sum(r["selected_occurrence_count"] for r in hist if r["frequency_scope"]=="full_reference"), 2)
        self.assertFalse(index.frequencies._counts)  # no per-key memoization

    def test_frequency_histogram_weights_selected_occurrences(self):
        index = CompactIndex("AAAAC", [(0,"AA"),(1,"AA"),(2,"AA"),(3,"AC")])
        row, hist = frequency_summaries(index)
        self.assertEqual(row["full_reference_unique_fraction"], .25)
        expected = next(r for r in hist if r["frequency_scope"]=="full_reference" and r["frequency"]==3)
        self.assertEqual(expected["distinct_string_count"], 1)
        self.assertEqual(expected["selected_occurrence_count"], 3)

    def test_invalid_boundaries_do_not_form_reference_strings(self):
        index = CompactIndex("AANAAC", [(0,"AA"),(3,"AA"),(4,"AC")])
        keys, counts, _ = full_reference_frequencies(index)
        self.assertEqual(dict(zip(keys, counts)), {"AA":2,"AC":1})

    def test_vector_counts_against_explicit_overlap_oracle(self):
        rng = np.random.default_rng(18371)
        seq = "".join(rng.choice(list("ACGTN"), 170))
        seeds = [(i,seq[i:i+k]) for k in [1,2,3,9,21,31,32]
                 for i in range(len(seq)-k+1) if set(seq[i:i+k])<=set("ACGT") and i%3==0]
        # Add a longer deterministic run to cover the >31 fallback.
        seq += "A"*40
        seeds += [(len(seq)-40,"A"*32)]
        index = CompactIndex(seq, seeds)
        keys, full, selected = full_reference_frequencies(index)
        for key, n, n_index in zip(keys, full, selected):
            oracle = sum(seq[i:i+len(key)] == key for i in range(len(seq)-len(key)+1))
            self.assertEqual(int(n), oracle)
            self.assertEqual(n_index, len(index.positions[key]))

    def test_empty_metrics_remain_undefined(self):
        row, hist = summarize_occurrences("NNN", seeds=[])
        self.assertIsNone(row["density"])
        self.assertIsNone(row["mean_length"])
        self.assertIsNone(row["gap_cv"])
        self.assertIsNone(row["max_gap"])
        self.assertEqual(hist, [])
        row, _ = summarize_occurrences("ACGT", seeds=[])
        self.assertEqual(row["density"], 0)
        self.assertIsNone(row["mean_gap"])
        freq, hist = frequency_summaries(CompactIndex("ACGT", []))
        self.assertIsNone(freq["full_reference_unique_fraction"])
        self.assertEqual(hist, [])

    def test_reject_clipped_and_duplicate_intervals(self):
        for seeds in [[(2,"GTAA")],[(0,"AC"),(0,"AC")],[(0,"CA")]]:
            with self.assertRaises(ValueError):
                summarize_occurrences("ACGT", seeds=seeds)

    def test_independent_boundary_changes_bpe_segmentation(self):
        # Whole sequence ABPE: AC|G; clipping to CG requires C|G.
        cfg = {"method":"bpe"}
        whole = select("ACG", cfg, [("A","C")])
        clipped = select("CG", cfg, [("A","C")])
        self.assertEqual(whole, [(0,"AC"),(2,"G")])
        self.assertEqual(clipped, [(0,"C"),(1,"G")])
        row, _ = summarize_occurrences("CG", seeds=clipped)
        self.assertEqual(row["seed_count"], 2)
        # A cropped whole-sequence seed list would incorrectly give only G.
        self.assertNotEqual(clipped, [(p-1,t) for p,t in whole if p>=1])

    def test_index_and_occurrence_paths_agree(self):
        seq = "ACGTNACGTAC"
        seeds = [(0,"AC"),(2,"GT"),(5,"AC"),(7,"GT"),(9,"AC")]
        index = CompactIndex(seq,seeds)
        self.assertEqual(summarize_occurrences(seq,seeds=seeds), summarize_occurrences(seq,positions=index.positions))


if __name__ == "__main__":
    unittest.main()
