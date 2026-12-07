# Integration notes for the existing shared analysis

Scope: source/CSV inspection of shared commit 571d451; not a rerun of that benchmark and not a new independent human review. Preserve teammate code and original outputs.

The shared parameter sweeps, explicit match flags, k=5 length control and saved plots are useful exploratory contributions. Resolve the following before transferring their numbers into the frozen study's narrative:

| Shared source location | Difference or issue | Action |
|---|---|---|
| evaluate_matched_density.py:125-129 | Retention checks mapped starts and strings, not every base of a seed interval. AAAA to AAA with map [0,1,3] admits a false whole-span match. | Use full-span correspondence before interpreting homologous retention; existing analysis tests include the counterexample. |
| evaluate_matched_density.py:137-143 | Specificity counts selected-index occurrences although the plot says unique in reference. | Label selected-index uniqueness correctly; distinguish it from full-reference frequency. |
| evaluate_matched_density.py:66-75,215 | BPE trains on the whole reference. | Keep this distinct from frozen disjoint training/calibration/evaluation loci. |
| evaluate_matched_density.py:49-61,84 | Fixed-k methods use canonical orientation by default while BPE is strand-specific. | Do not equate these with the frozen all-forward comparison. |
| evaluate_matched_density.py:39-41,243-251 | Per-method tolerance around a target differs from the primary max/min density-ratio rule. | Report achieved densities and identify the rule actually used. |
| evaluate_matched_density.py:219-227 | Failure handling does not continue/reset the result row. | Repair before future runs; inspection does not establish that any saved row was affected. |

Closed syncmers and a fixed k=5 control belong to that exploratory analysis. The frozen study uses open syncmers and a calibration-derived k=3 diagnostic. Do not silently mix them. No integration fixes have been applied by this handoff.

## New seed map at a9685cb

The new commit adds a spatial seed-conservation plot for Omicron PZ765866.1. See [source/image review](seed_map_review.md) and [manual counterexample](seed_map_a9685cb_check.json). It currently reuses start-only conservation, whole-reference BPE training, and settings whose BPE density fails the target-0.18 tolerance. Its spatial gap statistic is not a fragment-mapping result. The visual idea can support the paper after targeted correctness/definition fixes and appropriate labeling. No teammate source or saved image was modified.
