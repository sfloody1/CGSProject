# Consolidated measured results

Generated from saved raw outputs by the archived `research/summarize_evidence.py` (from the original working directory). No experiment is rerun. Percentages below are pooled numerators/denominators; replicate-level means/ranges and all conditions remain in the linked tables. These are descriptive results, not confidence intervals or full alignment accuracy.

## Primary simulation: 20% substitutions

| Configuration | Content retained / baseline | Selected retained / baseline | Any correct / queries | Informative / queries | No hit / queries | Mean exact hit pairs |
|---|---:|---:|---:|---:|---:|---:|
| bpe_low | 25997/49764 (52.241%) | 17673/49764 (35.514%) | 1000/1000 | 0/1000 | 0/1000 | 8564.212 |
| minimizer_low | 398/42009 (0.947%) | 326/42009 (0.776%) | 157/1000 | 157/1000 | 843/1000 | 0.327 |
| minimizer_short | 22414/43944 (51.006%) | 18855/43944 (42.907%) | 1000/1000 | 0/1000 | 0/1000 | 18125.967 |
| syncmer_low | 405/42984 (0.942%) | 405/42984 (0.942%) | 172/1000 | 172/1000 | 828/1000 | 0.405 |

## Post hoc offset consensus: 20% substitutions

| Configuration | Sole correct | Truth in top set | Wrong sole best | Tied | No hit | Mean offsets | Mean true support | Mean strongest wrong support |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| bpe_low | 998/1000 | 999/1000 | 1/1000 | 1/1000 | 0/1000 | 7304.877 | 16.805 | 4.692 |
| minimizer_low | 157/1000 | 157/1000 | 0/1000 | 0/1000 | 843/1000 | 0.157 | 0.327 | 0.000 |
| minimizer_short | 999/1000 | 1000/1000 | 0/1000 | 1/1000 | 0/1000 | 13094.158 | 18.927 | 6.372 |
| syncmer_low | 172/1000 | 172/1000 | 0/1000 | 0/1000 | 828/1000 | 0.172 | 0.405 | 0.000 |

All four methods use identical saved queries within each condition and replicate. BPE and short-k each recover a sole correct offset for all 1,000 queries at p=0, .005 and .04. At p=.04 the fixed-21 methods each recover 999/1,000, with one no-hit query. Averaging raw votes does not make overlapping seeds independent evidence.

## Real-genome anchoring and alignment sensitivity

| Accession | Configuration | View | Any correct / queries | Informative / queries | Mean exact hit pairs |
|---|---|---|---:|---:|---:|
| MN996532.2 | bpe_low | all | 198/198 | 0/198 | 8335.934 |
| NC_004718.3 | bpe_low | all | 197/197 | 0/197 | 8395.680 |
| MN996532.2 | minimizer_low | all | 190/198 | 190/198 | 20.404 |
| NC_004718.3 | minimizer_low | all | 96/197 | 96/197 | 2.868 |
| MN996532.2 | minimizer_short | all | 198/198 | 0/198 | 19834.399 |
| NC_004718.3 | minimizer_short | all | 197/197 | 0/197 | 18859.655 |
| MN996532.2 | syncmer_low | all | 191/198 | 191/198 | 21.364 |
| NC_004718.3 | syncmer_low | all | 103/197 | 103/197 | 2.980 |
| MN996532.2 | bpe_low | outside_gap32 | 187/187 | 0/187 | 8338.706 |
| NC_004718.3 | bpe_low | outside_gap32 | 155/155 | 0/155 | 8449.535 |
| MN996532.2 | minimizer_low | outside_gap32 | 179/187 | 179/187 | 20.594 |
| NC_004718.3 | minimizer_low | outside_gap32 | 80/155 | 80/155 | 3.135 |
| MN996532.2 | minimizer_short | outside_gap32 | 187/187 | 0/187 | 19838.492 |
| NC_004718.3 | minimizer_short | outside_gap32 | 155/155 | 0/155 | 18602.419 |
| MN996532.2 | syncmer_low | outside_gap32 | 180/187 | 180/187 | 21.551 |
| NC_004718.3 | syncmer_low | outside_gap32 | 86/155 | 86/155 | 3.277 |

The primary all-region view contains 2,561 fragments across all 13 non-reference accessions. All 11 human SARS-CoV-2 genomes have any-correct recovery 1 for every method; fixed-21 informative recovery is also 1, whereas BPE/short-k informative recovery is 0. Correspondence is MAFFT-derived, not independent biological ground truth. The gap-excluded view has changed denominators; its difference is not an unbiased causal gap effect.

## Complete evidence

- [Configuration/density/storage table](../analysis/figures/final/table01_configurations.md).
- [All simulation endpoints and length/real summaries](../analysis/figures/final/endpoint_summary.md).
- [Exploratory replicate ranges](../analysis/results/exploratory_offsets/table_s1_offsets.md).
- [Raw simulation counts](../analysis/results/final/simulation/per_query_metrics.csv), [raw offset counts](../analysis/results/exploratory_offsets/per_query.csv), [replicate summaries](../analysis/results/exploratory_offsets/per_replicate.csv).
- [Scientific interpretation and limitations](interpretation.md); [metric definitions](metrics.md).
