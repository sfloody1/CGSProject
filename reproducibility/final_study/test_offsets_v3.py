"""Manual counterexamples and independent exact-oracle tests for V3 metrics.

These fixtures validate specified scientific properties, not just execution.
AI-authored before new final outcomes. Historical V2 fixtures remain intact.
"""
import inspect
from pathlib import Path
import random
import tempfile
import unittest

import numpy as np

from final_study.offsets import CATEGORIES, CompactIndex, ReferenceFrequencies, exact_oracle


def reference_with(length, seeds):
    sequence = ["N"] * length
    for start, text in seeds:
        for j, base in enumerate(text):
            if sequence[start+j] not in ("N", base):
                raise ValueError("Conflicting fixture bases")
            sequence[start+j] = base
    return "".join(sequence)


class ManualOffsets(unittest.TestCase):
    def check(self, reference_seeds, query_seeds, true_offset, expected, length=4, reference_length=45):
        reference = reference_with(reference_length, reference_seeds)
        index = CompactIndex(reference, reference_seeds)
        oracle = exact_oracle(reference, reference_seeds, query_seeds, length, true_offset)
        for strategy in ("sparse", "dense", "auto"):
            result = index.evaluate(query_seeds, length, strategy).score(true_offset)
            self.assertEqual(result, oracle, strategy)
            for key, value in expected.items():
                self.assertEqual(result[key], value, (strategy, key))
            self.assertEqual(sum(result[k] for k in CATEGORIES), 1)
        return index

    def test_ambiguous_seeds_jointly_identify_unique_source(self):
        self.check([(10,"AC"),(20,"AC"),(12,"GT"),(35,"GT")],
                   [(0,"AC"),(2,"GT")],10,
                   dict(unique_correct=1,correct_offset_votes=2,
                        strongest_incorrect_offset_votes=1,hit_pairs=4,
                        candidate_positions=4,raw_candidate_offsets=3,feasible_candidate_offsets=3))

    def test_wrong_source_has_more_support(self):
        self.check([(20,"AC"),(22,"GT"),(12,"GT")],[(0,"AC"),(2,"GT")],10,
                   dict(incorrect_unique=1,correct_offset_votes=1,strongest_incorrect_offset_votes=2,score_margin=-1))

    def test_tie_contains_source(self):
        self.check([(10,"AC"),(20,"AC")],[(0,"AC")],10,
                   dict(tie_includes_correct=1,unique_correct=0,correct_among_top=1,top_offset_count=2))

    def test_tie_excludes_source(self):
        self.check([(20,"AC"),(30,"AC")],[(0,"AC")],10,
                   dict(tie_excludes_correct=1,correct_among_top=0,correct_offset_votes=0))

    def test_no_exact_hits_and_no_seeds_are_distinct(self):
        self.check([(10,"AC")],[(0,"GT")],10,dict(no_feasible=1,no_hit=1,no_seed=0,infeasible_only=0))
        self.check([(10,"AC")],[],10,dict(no_feasible=1,no_hit=1,no_seed=1,infeasible_only=0))

    def test_only_infeasible_hit_is_explicit(self):
        self.check([(1,"AC")],[(3,"AC")],10,
                   dict(no_feasible=1,no_hit=0,no_seed=0,infeasible_only=1,
                        raw_candidate_offsets=1,feasible_candidate_offsets=0),length=5)

    def test_overhang_filter_can_remove_a_false_top(self):
        # At q=0,AC hits r=8 => d=8 overhangs 10-base ref for length4.
        # At q=2,AC hits r=8 => d=6 is exactly the last feasible start.
        self.check([(8,"AC")],[(0,"AC"),(2,"AC")],6,
                   dict(unique_correct=1,raw_candidate_offsets=2,feasible_candidate_offsets=1),
                   reference_length=10)

    def test_zero_and_last_feasible_starts_are_inclusive(self):
        self.check([(0,"AC"),(8,"AC")],[(0,"AC")],0,
                   dict(tie_includes_correct=1,feasible_candidate_offsets=2),length=2,reference_length=10)

    def test_duplicate_input_hits_do_not_inflate_work_or_votes(self):
        self.check([(10,"AC"),(10,"AC"),(12,"GT")],[(0,"AC"),(0,"AC"),(2,"GT")],10,
                   dict(hit_pairs=2,correct_offset_votes=2,query_seed_count=2,unique_correct=1))

    def test_repeated_strings_at_distinct_query_positions_vote_separately(self):
        self.check([(10,"AC"),(12,"AC"),(14,"AC")],[(0,"AC"),(2,"AC")],10,
                   dict(hit_pairs=6,top_offset_count=2,correct_offset_votes=2,tie_includes_correct=1))

    def test_same_start_distinct_lengths_are_distinct_occurrences(self):
        self.check([(10,"A"),(10,"AC")],[(0,"A"),(0,"AC")],10,
                   dict(hit_pairs=2,correct_offset_votes=2,candidate_positions=1,unique_correct=1))

    def test_truth_does_not_enter_or_mutate_ranking(self):
        ref_seeds=[(10,"AC"),(20,"AC"),(12,"GT"),(35,"GT")]
        index=CompactIndex(reference_with(45,ref_seeds),ref_seeds)
        self.assertNotIn("true_offset",inspect.signature(index.evaluate).parameters)
        for strategy in ("sparse","dense"):
            evaluation=index.evaluate([(0,"AC"),(2,"GT")],4,strategy)
            metrics=dict(evaluation.metrics)
            before=evaluation.votes.copy()
            correct=evaluation.score(10)
            wrong=evaluation.score(20)
            self.assertEqual(correct["unique_correct"],1)
            self.assertEqual(wrong["incorrect_unique"],1)
            self.assertEqual(evaluation.metrics,metrics)
            if isinstance(before,dict):self.assertEqual(evaluation.votes,before)
            else:np.testing.assert_array_equal(evaluation.votes,before)

    def test_empty_query_is_explicit_failure(self):
        self.check([],[],0,dict(no_seed=1,no_feasible=1,no_hit=1),length=0)

    def test_malformed_interval_is_rejected(self):
        index=CompactIndex("ACGT",[(0,"AC")])
        for seeds,length in [([(0,"AC")],1),([(-1,"A")],4),([(0,"AN")],4),([(True,"A")],4)]:
            with self.subTest(seeds=seeds),self.assertRaises(ValueError):index.evaluate(seeds,length)
        with self.assertRaises(ValueError):CompactIndex("ACGT",[(2,"AC")])


class FullSpanAndFrequencies(unittest.TestCase):
    def test_aaaa_to_aaa_deletion_counterexample(self):
        index=CompactIndex("AAAA",[(0,"AAA")])
        good=index.anchor_metrics("AAA",[(0,"AAA")],[0,1,2])
        deleted=index.anchor_metrics("AAA",[(0,"AAA")],[0,1,3])
        self.assertEqual(good["any_correct"],1)
        self.assertEqual(deleted["any_correct"],0)
        self.assertEqual(deleted["correct_covered_bases"],0)
        self.assertEqual(deleted["max_uncovered"],3)

    def test_inserted_base_cannot_supply_homologous_anchor(self):
        index=CompactIndex("AAAA",[(0,"AAA")])
        self.assertEqual(index.anchor_metrics("AAA",[(0,"AAA")],[0,-1,1])["any_correct"],0)

    def test_full_and_index_frequency_differ(self):
        index=CompactIndex("ACACAC",[(0,"AC")])
        self.assertEqual(index.frequency("AC"),3)
        self.assertEqual(index.index_frequency("AC"),1)
        got=index.anchor_metrics("AC",[(0,"AC")],[0,1])
        self.assertEqual(got["any_correct"],1)
        self.assertEqual(got["informative"],0)
        self.assertEqual(got["full_frequency_sum"],3)
        self.assertEqual(got["index_frequency_sum"],1)

    def test_correct_coverage_is_union_not_sum(self):
        index=CompactIndex("ACGTACGT",[(1,"CGT"),(2,"GTA"),(6,"GT")])
        got=index.anchor_metrics("ACGTACGT",[(1,"CGT"),(2,"GTA"),(6,"GT")],np.arange(8))
        self.assertEqual(got["correct_hits"],3)
        self.assertEqual(got["correct_covered_bases"],6)  # [1,5) union [6,8)
        self.assertEqual(got["correct_coverage"],.75)
        self.assertEqual(got["max_uncovered"],1)

    def test_terminal_uncovered_region_and_empty_denominators(self):
        index=CompactIndex("ACGTACGT",[(2,"GT")])
        got=index.anchor_metrics("ACGTACGT",[(2,"GT")],np.arange(8))
        self.assertEqual(got["max_uncovered"],4)
        empty=index.anchor_metrics("",[],[])
        self.assertIsNone(empty["correct_coverage"])
        self.assertIsNone(empty["unique_query_fraction"])
        self.assertEqual(empty["max_uncovered"],0)

    def test_exact_query_content_is_verified(self):
        index=CompactIndex("ACGT",[(0,"AC")])
        with self.assertRaises(ValueError):index.anchor_metrics("TC",[(0,"AC")],[0,1])
        for phi in ([0,0],[0,4],[-2,1],[0.0,1.0]):
            with self.subTest(phi=phi),self.assertRaises(ValueError):index.anchor_metrics("AC",[(0,"AC")],phi)

    def test_all_overlap_frequencies_exclude_ambiguous_spans(self):
        ref="AAAAANAAAAACGTACGTNACGT"
        cache=ReferenceFrequencies(ref,max_cached_lengths=1)
        for text in ("A","AAA","AAAA","ACGT","GTAC","ACGTACGT","AAAAAAAAA","C"*32):
            expected=sum(ref[i:i+len(text)]==text for i in range(len(ref)-len(text)+1))
            self.assertEqual(cache.count(text),expected,text)
        self.assertLessEqual(len(cache._arrays),1)

    def test_long_exact_code_uses_no_hash_collision(self):
        ref="A"*35+"C"+"A"*31+"T"*32
        cache=ReferenceFrequencies(ref)
        for text in ("A"*31,"A"*30+"C","T"*31,"T"*32,"G"*31):
            self.assertEqual(cache.count(text),sum(ref[i:i+len(text)]==text for i in range(len(ref)-len(text)+1)))

    def test_frequency_cache_cannot_cross_references(self):
        with self.assertRaises(ValueError):CompactIndex("AAA",[],ReferenceFrequencies("CCC"))


class SerializationAndOracle(unittest.TestCase):
    def test_deterministic_index_roundtrip_and_reference_binding(self):
        ref="ACGTACGT"
        seeds=[(4,"AC"),(0,"AC"),(2,"GT"),(0,"AC")]
        first=CompactIndex(ref,seeds)
        second=CompactIndex(ref,reversed(seeds))
        with tempfile.TemporaryDirectory() as directory:
            a,b=Path(directory)/"a.idx",Path(directory)/"b.idx"
            size=first.save(a);second.save(b)
            self.assertEqual(a.read_bytes(),b.read_bytes())
            self.assertEqual(size,len(a.read_bytes()))
            restored=CompactIndex.load(a,ref)
            self.assertEqual(restored.evaluate([(0,"AC")],2).score(0),first.evaluate([(0,"AC")],2).score(0))
            with self.assertRaises(ValueError):CompactIndex.load(a,"TCGTACGT")
            b.write_bytes(a.read_bytes()[:-1])
            with self.assertRaises(ValueError):CompactIndex.load(b,ref)

    def test_sparse_dense_oracle_agree_on_random_exact_instances(self):
        rng=random.Random(718993)
        for case in range(100):
            n=rng.randrange(10,60)
            ref="".join(rng.choices("ACGT",k=n))
            length=rng.randrange(1,min(20,n)+1)
            true=rng.randrange(n-length+1)
            query=list(ref[true:true+length])
            for q in range(length):
                if rng.random()<.2:query[q]=rng.choice("ACGT")
            query="".join(query)
            refs=[(p,ref[p:p+k]) for p in range(n) for k in (1,2,3) if p+k<=n and rng.random()<.3]
            qs=[(p,query[p:p+k]) for p in range(length) for k in (1,2,3) if p+k<=length and rng.random()<.4]
            if qs:qs += qs[:2]
            if refs:refs += refs[:2]
            index=CompactIndex(ref,refs)
            expected=exact_oracle(ref,refs,qs,length,true)
            for strategy in ("sparse","dense","auto"):
                self.assertEqual(index.evaluate(qs,length,strategy).score(true),expected,(case,strategy))

    def test_full_frequencies_agree_with_independent_substring_enumeration(self):
        rng=random.Random(9972)
        ref="".join(rng.choices("ACGTN",weights=(10,10,10,10,1),k=400))
        cache=ReferenceFrequencies(ref,max_cached_lengths=2)
        for length in (1,3,5,7,9,11,15,21,31,32):
            for j in range(8):
                text="".join(rng.choices("ACGT",k=length)) if j%2 else ref[10*j:10*j+length].replace("N","A")
                self.assertEqual(cache.count(text),sum(ref[i:i+length]==text for i in range(len(ref)-length+1)))


if __name__=="__main__":
    unittest.main()
