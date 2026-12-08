# Verified final result summary

All numbers below come from final forward-policy outputs. BPE trains on the complete indexed reference (1024 requested merges; 950 learned). The natural primary denominator is whole selected reference intervals inside aligned terminal support. Simulated source recovery uses all 1000 families per condition, includes failed/tied/no-hit outcomes, and is a constant-offset substitution-only diagnostic, not complete alignment accuracy.

Reference densities range 0.198776–0.211049; max/min=1.061743. BPE mean length is 4.738235. BPE f_R uniqueness is zero; its f_I-unique fraction is 0.1268%. Full-reference versus selected-index frequency remains explicit in Table S1.

## Main 150-base outcome at 20% substitutions

| Method | Unique correct /1000 | Wilson 95% interval (%) | Mean feasible offsets | Mean exact hit pairs |
|---|---:|---:|---:|---:|
| BPE | 944 | 92.80–95.66 | 953.612 | 983.558 |
| Minimizer k=5 | 962 | 94.83–97.22 | 713.160 | 745.487 |
| Minimizer k=7 | 857 | 83.39–87.73 | 51.390 | 56.695 |
| Minimizer k=9 | 726 | 69.75–75.27 | 4.630 | 6.861 |
| Minimizer k=11 | 712 | 68.32–73.92 | 1.038 | 2.194 |
| Minimizer k=21 | 114 | 9.58–13.52 | 0.114 | 0.194 |
| Open syncmer k=21 | 143 | 12.27–16.61 | 0.143 | 0.253 |
| Closed syncmer k=21 | 137 | 11.71–15.97 | 0.137 | 0.271 |

BPE minus k=5 recovery difference: -1.80 percentage points; conservative paired 95% interval [-4.59, 1.01]. Discordances: BPE only 29, k=5 only 47. This interval does not establish a difference or equivalence. BPE/k=5 candidate-mean ratio: 1.337, paired family-bootstrap 95% interval [1.317, 1.356]. Workload counts are not runtime or memory.

At 10% substitutions, BPE recovers 1000/1000 (Wilson [99.62%, 100.00%]) with 856.945 mean feasible offsets.
At 10% substitutions, Minimizer k=11 recovers 995/1000 (Wilson [98.83%, 99.79%]) with 1.287 mean feasible offsets.

## Retention and natural-genome support

| Method | Baseline seeds (150 bases, p=.20) | Content retained | Expected content | Selected retained | Conditional reselection |
|---|---:|---:|---:|---:|---:|
| BPE | 32670 | 0.3828 | 0.3837 | 0.2402 | 0.6275 |
| Minimizer k=5 | 28305 | 0.3298 | 0.3277 | 0.2592 | 0.7861 |
| Minimizer k=7 | 29136 | 0.2078 | 0.2097 | 0.1593 | 0.7664 |
| Minimizer k=9 | 29046 | 0.1307 | 0.1342 | 0.1025 | 0.7840 |
| Minimizer k=11 | 27848 | 0.0847 | 0.0859 | 0.0682 | 0.8042 |
| Minimizer k=21 | 25050 | 0.0101 | 0.0092 | 0.0076 | 0.7540 |
| Open syncmer k=21 | 25942 | 0.0098 | 0.0092 | 0.0098 | 1.0000 |
| Closed syncmer k=21 | 26657 | 0.0102 | 0.0092 | 0.0102 | 1.0000 |

These are pooled occurrence fractions, not independent-seed confidence intervals. Expected content uses the complete baseline length histogram, not the mean length. Source CSV retains every count and length.

| Natural genome | BPE selected | Min.5 selected | Min.21 selected | Open21 selected | Closed21 selected |
|---|---:|---:|---:|---:|---:|
| BANAL-20-52 (bat) | 0.7930 | 0.8189 | 0.5412 | 0.5599 | 0.5572 |
| RaTG13 (bat) | 0.7448 | 0.7833 | 0.4617 | 0.4871 | 0.4823 |
| RpYN06 (bat) | 0.7338 | 0.7636 | 0.5035 | 0.5157 | 0.5136 |
| Pangolin CoV | 0.4908 | 0.5469 | 0.1733 | 0.1867 | 0.1827 |
| ZC45 (bat) | 0.4405 | 0.4943 | 0.1348 | 0.1465 | 0.1460 |
| SARS-CoV-1 | 0.2690 | 0.3120 | 0.0446 | 0.0474 | 0.0495 |

All 17 non-reference accessions appear in the natural source table; the main figure shows five representative methods to remain readable. Real comparisons are descriptive, use inferred alignments, and do not constitute independent evolutionary replicates. The compact spatial map shows selected loss from the verified final map bins; the full content/selection spatial map is preserved byte-for-byte as Figure S3.

Main assets: `figure01_natural_retention.pdf`, `figure02_recovery_workload.pdf`, `figure03_paired_map.pdf`, and `table01_configurations.tex` (11-point normal size). Supplementary assets: `figureS1_length_mechanism.pdf`, `figureS2_query_length.pdf`, `figureS3_full_paired_map.pdf`, full representation table and exact source CSVs. Captions and input/output identities are in `outputs/final/figures/`. Statistical intervals are per-estimand and not simultaneous across the full grid; no superiority/equivalence decision is made.
