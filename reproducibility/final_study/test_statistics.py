"""Counterexample-driven tests of paired denominators and uncertainty."""
import csv
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from final_study.statistics import (BOOTSTRAP_SEED,CATEGORIES,FLAGS,WORKLOAD,analyze_cells,
    bootstrap_means,bootstrap_weights,clopper_pearson,collect_cells,normalize_row,
    paired_recovery,paired_workload,run,wilson,write_plan)


def row(family,config="bpe",outcome="unique_correct",hits=3,context="wuhan",training="external"):
    result=dict(family_id=str(family),context=context,budget="dense",config_id=config,
                method="bpe" if config.startswith("bpe") else "minimizer",
                training_regime=training if config.startswith("bpe") else "",
                query_length=25,p=.2,**{k:int(k==outcome) for k in CATEGORIES})
    empty=outcome=="no_feasible"
    result.update(correct_among_top=int(outcome in ("unique_correct","tie_includes_correct")),
                  no_seed=int(empty),no_hit=int(empty),infeasible_only=0,
                  hit_pairs=0 if empty else hits,candidate_positions=0 if empty else 2,
                  raw_candidate_offsets=0 if empty else 2,feasible_candidate_offsets=0 if empty else 1)
    return result


class IntervalFixtures(unittest.TestCase):
    def test_wilson_known_symmetric_case(self):
        low,high=wilson(10,20)
        self.assertAlmostEqual(low,.2992980081982123)
        self.assertAlmostEqual(high,.7007019918017877)

    def test_wilson_extremes_not_zero_width(self):
        low,high=wilson(0,100)
        self.assertAlmostEqual(low,0.)
        self.assertGreater(high,.03)
        low,high=wilson(100,100)
        self.assertLess(low,.97)
        self.assertAlmostEqual(high,1.)
        self.assertEqual(wilson(0,0),(None,None))

    def test_exact_binomial_endpoints_match_closed_form(self):
        low,high=clopper_pearson(0,17)
        self.assertEqual(low,0.)
        self.assertAlmostEqual(high,1-.0125**(1/17))
        low,high=clopper_pearson(17,17)
        self.assertAlmostEqual(low,.0125**(1/17))
        self.assertEqual(high,1.)

    def test_no_discordance_has_uncertainty(self):
        result=paired_recovery([1]*100,[1]*100)
        self.assertEqual(result["difference"],0.)
        self.assertEqual(result["first_only"],0)
        self.assertEqual(result["second_only"],0)
        self.assertAlmostEqual(result["ci_lower"],-(1-.0125**.01))
        self.assertAlmostEqual(result["ci_upper"],1-.0125**.01)

    def test_pair_table_uses_discordance_and_is_antisymmetric(self):
        a=np.array([1,1,0,0,1,0]);b=np.array([1,0,1,0,0,0])
        ab=paired_recovery(a,b);ba=paired_recovery(b,a)
        self.assertEqual([ab[k] for k in ("both","first_only","second_only","neither")],[1,2,1,2])
        self.assertAlmostEqual(ab["difference"],1/6)
        self.assertAlmostEqual(ab["ci_lower"],-ba["ci_upper"])
        self.assertAlmostEqual(ab["ci_upper"],-ba["ci_lower"])

    def test_conservative_paired_coverage_on_small_multinomial_grid(self):
        # Exhaustive possible n10/n01 outcomes for n=5, with exact multinomial
        # probabilities. This detects anti-conservative zero-discordance fixes.
        n=5
        intervals={}
        for x in range(n+1):
            for y in range(n-x+1):
                r=paired_recovery([1]*x+[0]*(n-x),[0]*x+[1]*y+[0]*(n-x-y))
                intervals[x,y]=(r["ci_lower"],r["ci_upper"])
        for i in range(11):
            for j in range(11-i):
                p10,p01=i/10,j/10;p0=max(0.,1-p10-p01)
                coverage=0.
                for (x,y),(low,high) in intervals.items():
                    z=n-x-y
                    probability=math.factorial(n)/(math.factorial(x)*math.factorial(y)*math.factorial(z))*p10**x*p01**y*p0**z
                    if low-1e-12<=p10-p01<=high+1e-12:coverage+=probability
                self.assertGreaterEqual(coverage,.95-1e-12,(p10,p01,coverage))

    def test_invalid_counts_and_unpaired_binary_arrays_rejected(self):
        for fn,args in ((wilson,(-1,10)),(wilson,(11,10)),(clopper_pearson,(.5,10)),
                        (paired_recovery,([0,1],[1])),(paired_recovery,([2],[1])),(paired_recovery,([],[]))):
            with self.subTest(fn=fn.__name__,args=args),self.assertRaises(ValueError):fn(*args)


class FamilyBootstrap(unittest.TestCase):
    def test_weighted_mean_equals_literal_family_resampling(self):
        values=np.array([[1,9],[4,6],[10,0]])
        weights=np.array([[2,1,0],[0,0,3],[1,1,1]])
        got=bootstrap_means(values,weights)
        literal=np.array([values[[0,0,1]].mean(axis=0),values[[2,2,2]].mean(axis=0),values.mean(axis=0)])
        np.testing.assert_array_equal(got,literal)

    def test_same_context_resampling_is_deterministic_but_contexts_not_paired(self):
        a=bootstrap_weights(10,"wuhan",20,BOOTSTRAP_SEED)
        b=bootstrap_weights(10,"wuhan",20,BOOTSTRAP_SEED)
        c=bootstrap_weights(10,"ecoli",20,BOOTSTRAP_SEED)
        np.testing.assert_array_equal(a,b)
        self.assertFalse(np.array_equal(a,c))
        np.testing.assert_array_equal(a.sum(axis=1),[10]*20)

    def test_exactly_proportional_paired_workload_preserves_ratio(self):
        a=np.array([1,10,100,20]);b=2*a
        means=bootstrap_means(np.column_stack((a,b)),bootstrap_weights(4,"fixture",100))
        result=paired_workload(a,b,means[:,0],means[:,1])
        self.assertEqual(result["ratio"],.5)
        self.assertEqual(result["ratio_ci_lower"],.5)
        self.assertEqual(result["ratio_ci_upper"],.5)
        self.assertEqual(result["difference"],-float(a.mean()))

    def test_zero_denominator_draws_are_not_silently_dropped(self):
        result=paired_workload([1,1],[0,1],[1,1,1],[0,.5,1])
        self.assertEqual(result["ratio"],2.)
        self.assertIsNone(result["ratio_ci_lower"])
        self.assertIsNone(result["ratio_ci_upper"])
        self.assertEqual(result["ratio_valid_bootstrap_draws"],2)
        result=paired_workload([1,1],[0,0],[1,1],[0,0])
        self.assertIsNone(result["ratio"])

    def test_wrong_resampling_denominator_is_rejected(self):
        with self.assertRaises(ValueError):bootstrap_means([1,2],[[1,0]])
        with self.assertRaises(ValueError):bootstrap_means([1,2],[[.5,1.5]])


class DenominatorAndPipeline(unittest.TestCase):
    def test_all_failure_categories_remain_in_denominator(self):
        rows=[row(i,outcome=category) for i,category in enumerate(CATEGORIES)]
        cells=collect_cells(rows)
        aggregate,paired=analyze_cells(cells,replicates=20)
        result=aggregate[0]
        self.assertEqual(result["eligible_families"],5)
        self.assertEqual(result["unique_correct_numerator"],1)
        self.assertEqual(result["unique_correct_fraction"],.2)
        self.assertEqual(result["correct_among_top_fraction"],.4)
        self.assertEqual(result["hit_pairs_sum"],12)
        self.assertEqual(result["hit_pairs_mean"],2.4)
        self.assertEqual(sum(result[k+"_numerator"] for k in CATEGORIES),5)

    def test_duplicate_or_dropped_family_is_rejected(self):
        with self.assertRaisesRegex(ValueError,"Duplicate"):collect_cells([row(0),row(0)])
        with self.assertRaisesRegex(ValueError,"Unequal"):collect_cells([row(0),row(1),row(0,"min3")])

    def test_all_fixed_controls_and_training_sensitivity_are_compared(self):
        rows=[]
        for config in ("bpe","min3","min9","sync21","bpe_contained"):
            for i in range(4):rows.append(row(i,config,training="contained" if config=="bpe_contained" else "external"))
        cells=collect_cells(reversed(rows))
        aggregates,paired=analyze_cells(cells,replicates=20)
        self.assertEqual(len(aggregates),5)
        self.assertEqual(len(paired),4)
        self.assertEqual({r["second_config_id"] for r in paired},{"min3","min9","sync21","bpe_contained"})
        sensitivity=[r for r in paired if r["comparison_type"]=="training_sensitivity"]
        self.assertEqual(len(sensitivity),1)
        self.assertEqual(sensitivity[0]["unique_correct_difference"],0.)
        self.assertLess(sensitivity[0]["unique_correct_ci_lower"],0.)

    def test_family_ids_align_before_paired_analysis(self):
        rows=[row(0),row(1,outcome="no_feasible"),row(1,"min9",outcome="no_feasible"),row(0,"min9")]
        _,paired=analyze_cells(collect_cells(rows),replicates=20)
        self.assertEqual(paired[0]["unique_correct_first_only"],0)
        self.assertEqual(paired[0]["unique_correct_second_only"],0)
        self.assertEqual(paired[0]["hit_pairs_difference_ci_lower"],0.)
        self.assertEqual(paired[0]["hit_pairs_difference_ci_upper"],0.)

    def test_contexts_allow_different_family_counts(self):
        rows=[row(i,context="wuhan") for i in range(3)]+[row(i,context="ecoli") for i in range(5)]
        aggregate,_=analyze_cells(collect_cells(rows),replicates=20)
        self.assertEqual({r["context"]:r["eligible_families"] for r in aggregate},{"wuhan":3,"ecoli":5})

    def test_inconsistent_category_or_hit_counts_rejected(self):
        invalid=[]
        bad=row(0);bad["unique_correct"]=0;invalid.append(bad)
        bad=row(0);bad["correct_among_top"]=0;invalid.append(bad)
        bad=row(0);bad["feasible_candidate_offsets"]=4;invalid.append(bad)
        bad=row(0);bad["no_seed"]=1;invalid.append(bad)
        for bad in invalid:
            with self.subTest(bad=bad),self.assertRaises(ValueError):normalize_row(bad)

    def test_plan_precedes_analysis_and_evidence_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);data=root/"per_query.csv";out=root/"stats"
            records=[row(0),row(1,outcome="no_feasible"),row(0,"min3"),row(1,"min3",outcome="no_feasible")]
            with data.open("w",newline="") as handle:
                writer=csv.DictWriter(handle,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
            with self.assertRaisesRegex(ValueError,"prospective"):run([data],out)
            write_plan(out/"statistical_plan.json")
            receipt=run([data],out)
            self.assertEqual(receipt["query_config_rows"],4)
            self.assertEqual(receipt["cell_count"],2)
            self.assertEqual(receipt["paired_comparison_count"],1)
            with self.assertRaisesRegex(ValueError,"overwrite"):run([data],out)


if __name__=="__main__":unittest.main()
