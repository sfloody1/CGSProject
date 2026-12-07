"""Check the rolling implementation against a direct definition and invariants."""

import itertools
import random
import unittest

from minimizer import _hash64, minimizers
from syncmer import select_positions, syncmers


def reverse_complement(seq):
    return seq.upper().replace("U", "T").translate(str.maketrans("ACGT", "TGCA"))[::-1]


def encode(seq):
    value = 0
    for base in seq:
        value = value * 4 + "ACGT".index(base.replace("U", "T"))
    return value


def direct_syncmers(seq, k, s, t, canonical):
    """Slow oracle: inspect each k-mer independently, without rolling state."""
    out = []
    for pos in range(len(seq) - k + 1):
        kmer = seq[pos:pos + k].upper().replace("U", "T")
        if any(base not in "ACGT" for base in kmer):
            continue
        if canonical:
            kmer = min(kmer, reverse_complement(kmer))
        hashes = [
            _hash64(encode(kmer[j:j + s]), (1 << (2 * s)) - 1)
            for j in range(k - s + 1)
        ]
        if hashes.index(min(hashes)) == t:
            out.append((pos, kmer, _hash64(encode(kmer), (1 << (2 * k)) - 1)))
    return out


class SyncmerTests(unittest.TestCase):
    def test_known_minimum_and_zero_based_offset(self):
        # For s=1, Wang hashes for A,C,G,T are 3,2,1,0 respectively.
        self.assertEqual(syncmers("ACGU", 4, 1, 3, False), [(0, "ACGT", 84)])
        self.assertEqual(syncmers("ACGU", 4, 1, 0, False), [])

    def test_leftmost_ties_in_both_orientations(self):
        for seq, canonical in itertools.product(("AAAAAA", "UUUUUU"), (False, True)):
            with self.subTest(seq=seq, canonical=canonical):
                self.assertEqual(select_positions(seq, 4, 2, 0, canonical), [0, 1, 2])
                self.assertEqual(select_positions(seq, 4, 2, 1, canonical), [])
                self.assertEqual(select_positions(seq, 4, 2, 2, canonical), [])

    def test_selection_uses_canonical_orientation(self):
        # UUAC canonicalizes to GTAA, whose lowest-hash letter is at offset 1.
        self.assertEqual([seed[:2] for seed in syncmers("UUAC", 4, 1, 1)], [(0, "GTAA")])
        self.assertEqual(syncmers("UUAC", 4, 1, 1, False), [])

    def test_exhaustive_small_kmers(self):
        for k in range(1, 5):
            for letters in itertools.product("ACGU", repeat=k):
                seq = "".join(letters)
                for s in range(1, k + 1):
                    for t in range(k - s + 1):
                        for canonical in (False, True):
                            self.assertEqual(
                                syncmers(seq, k, s, t, canonical),
                                direct_syncmers(seq, k, s, t, canonical),
                                (seq, k, s, t, canonical),
                            )

    def test_random_sequences_against_direct_definition(self):
        rng = random.Random(2026)
        for _ in range(100):
            seq = "".join(rng.choice("AACCGGTUacguN-R") for _ in range(200))
            k = rng.randint(1, 32)
            s = rng.randint(1, k)
            t = rng.randint(0, k - s)
            for canonical in (False, True):
                self.assertEqual(
                    syncmers(seq, k, s, t, canonical),
                    direct_syncmers(seq, k, s, t, canonical),
                    (seq, k, s, t, canonical),
                )

    def test_reverse_complement_preserves_seeds_and_coordinates(self):
        rng = random.Random(14)
        seq = "".join(rng.choice("ACGU") for _ in range(300))
        seq = seq[:120] + "N" + seq[120:]
        for k, s in ((1, 1), (4, 1), (6, 3), (17, 8), (32, 12)):
            for t in range(k - s + 1):
                expected = sorted(
                    (len(seq) - k - pos, kmer, h)
                    for pos, kmer, h in syncmers(seq, k, s, t)
                )
                self.assertEqual(syncmers(reverse_complement(seq), k, s, t), expected)

    def test_dna_rna_and_case_are_equivalent(self):
        dna = "ACGTTGCAACGATTTAGCGACCTT"
        expected = syncmers(dna, 7, 3, 2)
        self.assertTrue(expected)
        self.assertEqual(syncmers(dna.lower(), 7, 3, 2), expected)
        self.assertEqual(syncmers(dna.replace("T", "U"), 7, 3, 2), expected)
        self.assertEqual(syncmers(dna.replace("T", "u", 3), 7, 3, 2), expected)

    def test_ambiguities_break_runs_without_shifting_coordinates(self):
        for bad in ("N", "R", "-", " ", "\n", "ß"):
            self.assertEqual(select_positions("AAAA" + bad + "AAAA", 4, 2), [0, 5])
            self.assertEqual(select_positions("AAA" + bad + "AAA", 4, 2), [])
        self.assertEqual(syncmers("NNNNNN", 3, 1), [])

    def test_empty_and_short_sequences(self):
        for seq in ("", "A", "ACG"):
            self.assertEqual(syncmers(seq, 4, 2), [])

    def test_s_equal_k_agrees_with_all_kmer_minimizers(self):
        rng = random.Random(8)
        seq = "".join(rng.choice("ACGT") for _ in range(100)) + "NACGT"
        for k in (1, 4, 17, 32):
            for canonical in (False, True):
                self.assertEqual(syncmers(seq, k, k, 0, canonical), minimizers(seq, k, 1, canonical))

    def test_maximum_k_and_s_against_direct_definition(self):
        rng = random.Random(64)
        seq = "".join(rng.choice("ACGU") for _ in range(180))
        for s in (1, 8, 17, 31, 32):
            for t in range(32 - s + 1):
                for canonical in (False, True):
                    actual = syncmers(seq, 32, s, t, canonical)
                    self.assertEqual(actual, direct_syncmers(seq, 32, s, t, canonical))
                    self.assertTrue(all(0 <= h < 2**64 for _, _, h in actual))

    def test_flanking_changes_do_not_change_selection(self):
        rng = random.Random(42)
        core = "".join(rng.choice("ACGU") for _ in range(150))
        for canonical in (False, True):
            expected = syncmers(core, 17, 8, 4, canonical)
            self.assertTrue(expected)
            for prefix, suffix in (("AAA", "UUUU"), ("G" * 30, "C" * 40), ("NN", "N")):
                actual = [
                    (pos - len(prefix), kmer, h)
                    for pos, kmer, h in syncmers(prefix + core + suffix, 17, 8, 4, canonical)
                    if len(prefix) <= pos <= len(prefix) + len(core) - 17
                ]
                self.assertEqual(actual, expected)

    def test_substitution_changes_only_overlapping_kmers(self):
        rng = random.Random(99)
        seq = "".join(rng.choice("ACGU") for _ in range(300))
        mutation = 150
        changed = seq[:mutation] + ("A" if seq[mutation] != "A" else "C") + seq[mutation + 1:]
        for canonical in (False, True):
            before = {pos: (seed, h) for pos, seed, h in syncmers(seq, 17, 8, 4, canonical)}
            after = {pos: (seed, h) for pos, seed, h in syncmers(changed, 17, 8, 4, canonical)}
            self.assertTrue(before)
            for pos in before.keys() | after.keys():
                if not pos <= mutation < pos + 17:
                    self.assertEqual(before.get(pos), after.get(pos))

    def test_position_adapter_and_determinism(self):
        seq = "ACGUAACGUCGGAUUACGUAACGUCGGAUU"
        seeds = syncmers(seq, 7, 3, 2)
        positions = select_positions(seq, 7, 3, 2)
        self.assertTrue(seeds)
        self.assertEqual(seeds, syncmers(seq, 7, 3, 2))
        self.assertEqual(positions, [seed[0] for seed in seeds])
        self.assertEqual(positions, sorted(set(positions)))

    def test_invalid_parameter_ranges(self):
        for k, s, t in ((0, 1, 0), (33, 1, 0), (5, 0, 0), (5, 6, 0), (5, 2, -1), (5, 2, 4)):
            with self.subTest(k=k, s=s, t=t), self.assertRaises(ValueError):
                syncmers("", k, s, t)

    def test_invalid_parameter_types(self):
        for kwargs in ({"k": 5.0}, {"s": "2"}, {"t": 1.5}, {"t": True}, {"canonical": "False"}):
            params = {"k": 5, "s": 2, "t": 0, **kwargs}
            with self.subTest(params=params), self.assertRaises(TypeError):
                syncmers("ACGUACGU", **params)
        with self.assertRaises(TypeError):
            syncmers(None, 5, 2)


if __name__ == "__main__":
    unittest.main()
