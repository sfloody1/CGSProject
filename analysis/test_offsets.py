"""Independent hand-computed fixtures for exploratory seed-offset consensus.

These cases were specified before supplementary outcomes were generated. They
test the approved rule; they do not validate a complete aligner. Codex authored
this separate reviewer test module, not the production implementation.
"""

import unittest

from exploratory_offsets import score_offsets, vote_offsets


class OffsetVoteFixtures(unittest.TestCase):
    def check_score(self, votes, truth, *, top, count, correct, incorrect,
                    unique=0, inclusion=0, tied=0, wrong=0, empty=0):
        got = score_offsets(votes, truth)
        expected = {
            "candidate_offsets": len(votes), "top_score": top,
            "top_offset_count": count, "correct_offset_votes": correct,
            "strongest_incorrect_offset_votes": incorrect,
            "unique_correct": unique, "correct_among_top": inclusion,
            "tied": tied, "incorrect_unique": wrong, "no_hit": empty,
        }
        for name, value in expected.items():
            self.assertEqual(got[name], value, (name, votes, truth))
        self.assertEqual(sum(got[k] for k in ("unique_correct", "incorrect_unique", "tied", "no_hit")), 1)
        return got

    def test_jointly_informative_nonunique_seeds(self):
        # Each query occurrence has two reference hits; only offset10 has both.
        hits = [(0,10,2,"AC"), (0,20,2,"AC"), (2,12,2,"GT"), (2,35,2,"GT")]
        votes = vote_offsets(hits)
        self.assertEqual(votes, {10:2, 20:1, 33:1})
        self.check_score(votes, 10, top=2, count=1, correct=2, incorrect=1, unique=1, inclusion=1)

    def test_single_vote_is_sufficient_for_unique_maximum(self):
        self.check_score(vote_offsets([(0,10,2,"AC")]), 10,
                         top=1, count=1, correct=1, incorrect=0, unique=1, inclusion=1)

    def test_tie_with_truth_is_inclusion_but_not_unique_success(self):
        self.check_score({10:1,20:1}, 10, top=1, count=2, correct=1,
                         incorrect=1, inclusion=1, tied=1)

    def test_tie_without_truth_is_not_recovery(self):
        self.check_score({20:1,30:1}, 10, top=1, count=2, correct=0, incorrect=1, tied=1)

    def test_incorrect_unique_maximum(self):
        hits = [(0,20,2,"AC"), (2,22,2,"GT"), (2,12,2,"GT")]
        votes = vote_offsets(hits)
        self.assertEqual(votes, {20:2,10:1})
        self.check_score(votes, 10, top=2, count=1, correct=1, incorrect=2, wrong=1)

    def test_empty_hits_preserve_explicit_no_hit_class(self):
        self.check_score(vote_offsets([]), 10, top=0, count=0, correct=0,
                         incorrect=0, empty=1)

    def test_repeated_query_string_at_distinct_starts_votes_separately(self):
        hits = [(q,r,2,"AC") for q in (0,2) for r in (10,12,14)]
        votes = vote_offsets(hits)
        self.assertEqual(votes, {10:2,12:2,14:1,8:1})
        self.check_score(votes, 10, top=2, count=2, correct=2, incorrect=2, tied=1, inclusion=1)

    def test_duplicate_occurrence_pair_rows_do_not_inflate_votes(self):
        hits = [(0,10,2,"AC"), (0,10,2,"AC"), (2,12,2,"GT")]
        self.assertEqual(vote_offsets(hits), {10:2})

    def test_occurrence_identity_includes_length_and_content(self):
        # Not produced by the primary selectors, but the declared generic API
        # distinguishes nested occurrences starting at the same position.
        hits = [(0,10,1,"A"), (0,10,2,"AC"), (0,10,2,"AC")]
        self.assertEqual(vote_offsets(hits), {10:2})

    def test_negative_implied_offset_is_retained(self):
        votes = vote_offsets([(3,1,2,"AC")])
        self.assertEqual(votes, {-2:1})
        self.check_score(votes, 10, top=1, count=1, correct=0, incorrect=1, wrong=1)

    def test_generator_and_input_permutation_do_not_change_votes(self):
        hits = [(0,10,2,"AC"), (0,20,2,"AC"), (2,12,2,"GT"), (2,35,2,"GT")]
        self.assertEqual(vote_offsets(iter(hits)), vote_offsets(reversed(hits)))

    def test_truth_changes_scoring_not_the_candidate_ranking(self):
        votes = {10:2,20:1,33:1}
        a = self.check_score(votes, 10, top=2, count=1, correct=2, incorrect=1, unique=1, inclusion=1)
        b = self.check_score(votes, 20, top=2, count=1, correct=1, incorrect=2, wrong=1)
        for field in ("candidate_offsets", "top_score", "top_offset_count"):
            self.assertEqual(a[field], b[field])
        self.assertEqual(votes, {10:2,20:1,33:1})

    def test_three_way_maximum_remains_a_tie(self):
        self.check_score({10:3,20:3,30:3,40:2}, 20,
                         top=3, count=3, correct=3, incorrect=3, inclusion=1, tied=1)

    def test_nonpositive_vote_counts_are_rejected(self):
        for votes in ({10:0}, {10:-1}, {10:3,20:0}):
            with self.subTest(votes=votes), self.assertRaises(ValueError):
                score_offsets(votes, 10)


if __name__ == "__main__":
    unittest.main()
