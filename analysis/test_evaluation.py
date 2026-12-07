"""Independent, manually specified regression checks for bounded evaluator fixes.

AI assistance: Codex prepared these algorithm/metric fixtures and localized the
historical false-positive spans. Students must review, understand, and disclose
this mechanical debugging assistance. These tests do not implement or certify
the proposed calibration, simulator, or downstream matching experiment.
"""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

import bpe
import evaluate
from minimizer import _hash64, minimizers
from research.calibrate_existing import nearest
from study import full_span_match, load_study_sequences


ROOT = Path(__file__).resolve().parent


class MinimizerFixtureTests(unittest.TestCase):
    def test_small_hashes_from_masked_arithmetic(self):
        # For two/four-bit masks all right shifts disappear. Multiplication
        # reduces to h(x)=3-x (mod4) and h(x)=3*x+3 (mod16), respectively.
        self.assertEqual([_hash64(x, 3) for x in range(4)], [3, 2, 1, 0])
        self.assertEqual(
            [_hash64(x, 15) for x in range(16)],
            [3, 6, 9, 12, 15, 2, 5, 8, 11, 14, 1, 4, 7, 10, 13, 0],
        )

    def test_complete_forward_windows(self):
        # AC,CG,GT have independent known hashes6,5,4. Each length-two
        # k-mer window therefore selects its second k-mer.
        self.assertEqual(
            minimizers("ACGT", 2, 2, False), [(1, "CG", 5), (2, "GT", 4)]
        )

    def test_canonical_window_is_a_different_declared_mode(self):
        self.assertEqual(minimizers("ACGT", 2, 2, True), [(1, "CG", 5)])

    def test_leftmost_ties_and_repeated_selection_deduplication(self):
        self.assertEqual(
            minimizers("AAAA", 2, 2, False), [(0, "AA", 3), (1, "AA", 3)]
        )
        self.assertEqual(minimizers("ACGT", 2, 3, False), [(2, "GT", 4)])

    def test_incomplete_windows_emit_nothing(self):
        for seq in ("", "A", "AC"):
            with self.subTest(seq=seq):
                self.assertEqual(minimizers(seq, 2, 2, False), [])
        self.assertEqual(minimizers("ACG", 2, 2, False), [(1, "CG", 5)])

    def test_invalid_base_splits_windows_without_shifting_positions(self):
        self.assertEqual(
            minimizers("ACNAC", 1, 2, False), [(1, "C", 2), (4, "C", 2)]
        )
        self.assertEqual(minimizers("ANNCA", 2, 2, False), [])

    def test_mutation_outside_retained_seed_can_change_selection(self):
        before = minimizers("ACA", 1, 3, False)
        after = minimizers("TCA", 1, 3, False)
        self.assertEqual(before, [(1, "C", 2)])
        self.assertEqual(after, [(0, "T", 0)])
        self.assertEqual("ACA"[1:2], "TCA"[1:2])  # Exact content survives.
        self.assertEqual(
            evaluate.robustness({1: "C"}, {0: "T"}, np.arange(3)), 0.0
        )  # Selection survival does not.

    def test_canonical_keys_do_not_promise_rc_tie_coordinate_invariance(self):
        forward = minimizers("AAAA", 2, 2, True)
        reverse = minimizers("TTTT", 2, 2, True)
        self.assertEqual(forward, [(0, "AA", 3), (1, "AA", 3)])
        self.assertEqual(reverse, forward)
        self.assertEqual(sorted(4 - 2 - p for p, _, _ in forward), [1, 2])
        self.assertNotEqual([p for p, _, _ in reverse], [1, 2])

    def test_maximum_k_and_invalid_ranges(self):
        selected = minimizers("A" * 32, 32, 1, False)
        self.assertEqual([(p, s) for p, s, _ in selected], [(0, "A" * 32)])
        self.assertTrue(0 <= selected[0][2] < 2**64)
        for k, w in ((0, 1), (33, 1), (2, 0)):
            with self.subTest(k=k, w=w), self.assertRaises(ValueError):
                minimizers("ACGT", k, w, False)

    def test_dna_rna_case_and_complete_tuple_determinism(self):
        expected = [(1, "CG", 5), (2, "GT", 4)]
        for seq in ("ACGT", "acgt", "acgu"):
            self.assertEqual(minimizers(seq, 2, 2, False), expected)
            self.assertEqual(minimizers(seq, 2, 2, False), expected)


class BPEFixtureTests(unittest.TestCase):
    def test_lexical_frequency_tie_and_record_boundaries(self):
        self.assertEqual(bpe.train(["AC", "AG"], 2, 1), [("A", "C"), ("A", "G")])
        self.assertEqual(bpe.train(["A", "C"], 5, 1), [])

    def test_overlapping_pair_counts_leftmost_merge_and_early_stop(self):
        self.assertEqual(bpe.train("AAAAA", 5, 2), [("A", "A")])
        self.assertEqual(
            bpe.encode("AAAAA", [("A", "A")]), [(0, "AA"), (2, "AA"), (4, "A")]
        )

    def test_rule_order_on_held_out_string(self):
        rules = [("A", "C"), ("A", "G")]
        self.assertEqual(bpe.encode("GACAG", rules), [(0, "G"), (1, "AC"), (3, "AG")])
        # Both merges are available initially; the earlier rule wins at the
        # overlap. Reversing rules reverses this deliberate choice.
        self.assertEqual(bpe.encode("ACG", [("A", "C"), ("C", "G")]), [(0, "AC"), (2, "G")])
        self.assertEqual(bpe.encode("ACG", [("C", "G"), ("A", "C")]), [(0, "A"), (1, "CG")])

    def test_roundtrip_preserves_invalid_singletons_and_coordinates(self):
        actual = bpe.encode("aCuNTA", [("A", "C")])
        self.assertEqual(actual, [(0, "AC"), (2, "T"), (3, "N"), (4, "T"), (5, "A")])
        self.assertEqual(bpe.decode(actual), "ACTNTA")

    def test_empty_and_single_base_inputs_and_zero_merges(self):
        self.assertEqual(bpe.encode("", []), [])
        self.assertEqual(bpe.encode("a", []), [(0, "A")])
        self.assertEqual(bpe.encode("AC", []), [(0, "A"), (1, "C")])
        self.assertEqual(bpe.train("ACAC", 0), [])
        self.assertEqual(bpe.train("ANAN", 10), [])
        self.assertEqual(bpe.train("", 10), [])

    def test_clipped_fragment_retokenizes_in_its_own_coordinates(self):
        rules = [("A", "A")]
        whole = bpe.encode("AAAA", rules)
        fragment = bpe.encode("AAAA"[1:4], rules)
        self.assertEqual(whole, [(0, "AA"), (2, "AA")])
        self.assertEqual(fragment, [(0, "AA"), (2, "A")])
        self.assertNotEqual([(p + 1, token) for p, token in fragment], whole)
        self.assertEqual(
            evaluate.robustness(dict(fragment), dict(fragment), np.arange(3)), 1.0
        )  # Correct zero-mutation comparison uses the same complete fragment.

    def test_training_and_complete_encoding_determinism(self):
        rules = [("A", "C"), ("G", "T")]
        expected = [(0, "AC"), (2, "AC"), (4, "GT"), (6, "GT")]
        for _ in range(2):
            self.assertEqual(bpe.train("ACACGTGT", 10, 2), rules)
            self.assertEqual(bpe.encode("ACACGTGT", rules), expected)


class EvaluatorFixtureTests(unittest.TestCase):
    def test_full_span_accepts_complete_in_bounds_correspondence(self):
        self.assertTrue(full_span_match([10, 11, 12], 0, 10, 3))
        self.assertTrue(full_span_match([-1, 10, 11, 12], 1, 10, 3))
        self.assertTrue(full_span_match([10, 11, 12], 2, 12, 1))

    def test_full_span_rejects_deletion_insertion_and_wrong_start(self):
        self.assertFalse(full_span_match([0, 2, 3], 0, 0, 3))
        self.assertFalse(full_span_match([0, -1, 1, 2], 0, 0, 3))
        self.assertFalse(full_span_match([4, 5], 0, 0, 2))

    def test_full_span_rejects_empty_negative_or_partial_intervals(self):
        for q, r, length in ((0, 0, 0), (-1, 0, 1), (0, -1, 1), (2, 2, 2), (3, 3, 1)):
            with self.subTest(q=q, r=r, length=length):
                self.assertFalse(full_span_match([0, 1, 2], q, r, length))
        self.assertFalse(full_span_match([], 0, 0, 1))

    def test_repeated_A_deletion_counterexample(self):
        mapping = np.array([0, 2, 3])
        self.assertEqual(evaluate.robustness({0: "AAA"}, {0: "AAA"}, mapping), 0.0)
        self.assertEqual(evaluate.robustness({0: "AAA"}, {0: "AAA"}, np.arange(3)), 1.0)
        np.testing.assert_array_equal(mapping, [0, 2, 3])

    def test_repeated_A_insertion_counterexample(self):
        self.assertEqual(
            evaluate.robustness({0: "AAA"}, {0: "AAA"}, np.array([0, -1, 1, 2])), 0.0
        )

    def test_substitution_and_unselected_content_are_distinct_losses(self):
        baseline = {0: "AC", 2: "GT"}
        changed = {0: "AC", 2: "TT"}
        self.assertEqual(evaluate.robustness(baseline, changed, np.arange(4)), 0.5)
        self.assertEqual(set(baseline), set(changed))  # Both starts survive.
        self.assertEqual(sum("ACTT"[p:p + len(s)] == s for p, s in baseline.items()), 1)
        self.assertEqual(evaluate.robustness(baseline, {0: "AC"}, np.arange(4)), 0.5)

    def test_wrong_location_and_opposite_forward_content_do_not_match(self):
        self.assertEqual(evaluate.robustness({0: "AC"}, {0: "AC"}, [4, 5]), 0.0)
        self.assertEqual(evaluate.robustness({0: "AC"}, {0: "GT"}, [0, 1]), 0.0)

    def test_empty_denominators_and_failures_have_different_meanings(self):
        self.assertIsNone(evaluate.robustness({}, {}, []))
        self.assertIsNone(evaluate.density([], 0))
        self.assertEqual(evaluate.density([], 5), 0.0)
        self.assertEqual(evaluate.robustness({0: "AC"}, {}, [0, 1]), 0.0)
        self.assertEqual(evaluate.gap_stats([]), (None, None))
        self.assertEqual(evaluate.gap_stats([2]), (None, None))
        self.assertEqual(evaluate.gap_stats([0, 2, 4]), (0.0, 2))

    def test_method_adapter_uses_forward_strings(self):
        methods = evaluate.build_methods("T" * 64)
        minimized = methods["minimizers k=21 w=10"]("T" * 32)
        self.assertTrue(minimized)
        self.assertTrue(all(seed[1] == "T" * 21 for seed in minimized))
        # This k-mer selects offset5 on the forward strand, whereas its
        # canonical orientation does not. The existing exhaustive syncmer
        # tests independently cover the selection rule itself.
        seq = "TCTTTGGCCAGGGGATAAGAG"
        selected = methods["syncmers k=21 s=11 t=5"](seq)
        self.assertEqual([(p, token) for p, token, _ in selected], [(0, seq)])

    def test_bpe_seed_adapter_excludes_invalid_tokens_without_deleting_positions(self):
        methods = evaluate.build_methods("ACACAC")
        bpe_method = next(fn for name, fn in methods.items() if name.startswith("BPE"))
        self.assertEqual(bpe_method("ACNTA"), [(0, "AC"), (3, "T"), (4, "A")])

    def test_all_25_historical_false_matches_fail_for_their_actual_spans(self):
        fixture_path = ROOT / "research/evidence/correctness_review/legacy_false_matches.json"
        rows = json.loads(fixture_path.read_text())
        self.assertEqual(len(rows), 25)
        # Parse FASTA independently of the cohort loader under test.
        sequences = {}
        name = None
        for line in (ROOT / evaluate.FASTA).read_text().splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = ""
            else:
                sequences[name] += line.strip().upper().replace("U", "T")
        reference = sequences[evaluate.REF]
        for row in rows:
            with self.subTest(method=row["method"], accession=row["accession"], query=row["query_start"]):
                q, r, length = row["query_start"], row["ref_start"], row["length"]
                query = sequences[row["accession"]]
                self.assertEqual(reference[r:r + length], row["reference_forward"])
                self.assertEqual(query[q:q + length], row["query_forward"])
                self.assertEqual(query[q:q + length], reference[r:r + length])
                with np.load(ROOT / "maps" / (row["accession"] + ".npz"), allow_pickle=False) as archive:
                    mapping = archive["query_to_ref"]
                original = mapping.copy()
                self.assertEqual(mapping[q:q + length].tolist(), row["query_to_ref"])
                self.assertEqual(int(mapping[q]), r)  # Why the old start check accepted it.
                self.assertTrue(any(int(mapping[q + j]) != r + j for j in range(length)))
                self.assertFalse(full_span_match(mapping, q, r, length))
                ref_seed, query_seed = {r: reference[r:r + length]}, {q: query[q:q + length]}
                self.assertEqual(evaluate.robustness(ref_seed, query_seed, mapping), 0.0)
                np.testing.assert_array_equal(mapping, original)
                # Disposable local repair proves that rejection responds to
                # the offending span, not the accession or a hardcoded count.
                repaired = mapping.copy()
                repaired[q:q + length] = np.arange(r, r + length)
                self.assertTrue(full_span_match(repaired, q, r, length))
                self.assertEqual(evaluate.robustness(ref_seed, query_seed, repaired), 1.0)


class CohortLoaderFixtureTests(unittest.TestCase):
    def load_fixture(self, fasta, accessions):
        with tempfile.TemporaryDirectory(prefix="cgs-loader-test-") as directory:
            root = Path(directory)
            (root / "input.fa").write_text(fasta)
            (root / "accessions.txt").write_text(accessions)
            return load_study_sequences(root / "input.fa", root / "accessions.txt")

    def test_requested_order_and_ascii_T_U_normalization(self):
        actual = self.load_fixture(">first description\nacu\ngt\n>second\nuuac\n", "second\nfirst\n")
        self.assertEqual(list(actual), ["second", "first"])
        self.assertEqual(actual, {"second": "TTAC", "first": "ACTGT"})

    def test_missing_requested_accession_is_rejected(self):
        with self.assertRaises(ValueError):
            self.load_fixture(">first\nACGT\n", "missing\n")

    def test_duplicate_fasta_accession_is_rejected(self):
        with self.assertRaises(ValueError):
            self.load_fixture(">first\nAC\n>first\nGT\n", "first\n")

    def test_duplicate_requested_accession_is_rejected(self):
        with self.assertRaises(ValueError):
            self.load_fixture(">first\nACGT\n", "first\nfirst\n")


class CalibrationChoiceFixtureTests(unittest.TestCase):
    def test_equal_density_errors_use_lexical_parameters_despite_float_roundoff(self):
        candidates = [
            {"k": 21, "w": 8, "count": 1000, "callable_bases": 5000, "density": 0.2},
            {"k": 21, "w": 2, "count": 2000, "callable_bases": 5000, "density": 0.4},
        ]
        # Both are exactly500 counts from the target1500. Float subtraction
        # alone makes 0.3-0.2 slightly smaller than 0.4-0.3.
        for ordering in (candidates, list(reversed(candidates))):
            self.assertEqual(nearest(ordering, 0.3, ("k", "w"))["w"], 2)

    def test_actual_closeness_precedes_lexical_parameter_order(self):
        candidates = [
            {"k": 21, "w": 2, "count": 2000, "callable_bases": 5000, "density": 0.4},
            {"k": 21, "w": 8, "count": 1499, "callable_bases": 5000, "density": 0.2998},
        ]
        self.assertEqual(nearest(candidates, 0.3, ("k", "w"))["w"], 8)

    def test_exact_density_tie_uses_all_declared_parameters(self):
        candidates = [
            {"k": 21, "s": 9, "t": 0, "count": 1500, "callable_bases": 5000, "density": 0.3},
            {"k": 21, "s": 7, "t": 5, "count": 1500, "callable_bases": 5000, "density": 0.3},
            {"k": 21, "s": 7, "t": 0, "count": 1500, "callable_bases": 5000, "density": 0.3},
        ]
        selected = nearest(candidates, 0.3, ("k", "s", "t"))
        self.assertEqual((selected["k"], selected["s"], selected["t"]), (21, 7, 0))


if __name__ == "__main__":
    unittest.main()
