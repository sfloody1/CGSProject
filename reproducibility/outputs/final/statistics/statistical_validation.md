# Statistical validation

Verification status: ANALYZED. Numerical oracle/unit checks are recorded separately; this run alone is not an independent reproduction.

The unit is the complete query family. Wilson intervals apply to one outcome per family within each condition. Paired recovery bounds use exact discordant-probability intervals and a Bonferroni construction; they are conservative. Workload confidence intervals resample complete paired families. All intervals concern the specified reference and source-sampling distribution. No hypothesis tests, equivalence tests or biological-population confidence claims are made. Intervals are not multiplicity-adjusted across all experimental cells.

## ARS statistical fallacy scan (11/11 considered)

| Concern | Check and scope |
|---|---|
| Simpson's paradox | Each reference, density, length and substitution rate is reported separately; no pooled cross-condition ranking. |
| Ecological fallacy | Families, seeds and genomes are distinct units; no genome-population inference from family counts. |
| Berkson's/selection bias | All eligible query outcomes retained; the defined callable/evaluation-region sampling restriction remains a limitation. |
| Collider bias | No adjustment or selection on recovery, hit count or vote support; calibration-only configuration selection must be independently audited. |
| Base-rate neglect | All queries have a known source; these results do not measure unrelated-query rejection or clinical diagnostic performance. |
| Regression to the mean | No test-outcome-selected worst/best cases or before/after improvement claim; test-set operating frontiers are descriptive. |
| Survivorship bias | Enforced complete family sets and failure-category accounting retain no-seed/no-hit/incorrect/tied outcomes. |
| Look-elsewhere effect | Complete supplied condition grid reported; no formal significance claims. Completeness against the frozen grid requires a separate manifest audit. |
| Garden of forking paths | Prospective statistical plan stored before analysis; outcome-dependent amendments require explicit separate documentation. |
| Correlation versus causation | Viral/bacterial differences confound size, composition and repetition; training regimes change model and length distributions. |
| Reverse causality | Simulated source/mutations precede ranking; no causal claim inferred from observational natural-genome correlations. |

Zero or few discordances produce nondegenerate conservative paired intervals. Zero bootstrap workload denominators are reported as undefined ratios without deleting those resamples. Median and p95 are descriptive point summaries, not confidence bounds.
