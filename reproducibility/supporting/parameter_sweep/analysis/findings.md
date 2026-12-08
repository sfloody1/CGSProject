# Complete corrected parameter-grid findings

All 59 requested configurations were evaluated on all 17 targets (1,003 configuration–target pairs; 3,009 denominator-view rows). The primary view is aligned support. No training or new alignment was performed.

The seven requested BPE counts use a fixed 950-rule vocabulary. Requests 1024, 2048, and 4096 therefore have identical effective 950-rule outputs. There are 57 distinct effective configurations. All requests remain in the raw grid.

The primary plots use Omicron PZ765866.1 and RaTG13 MN996532.2. The supplemental group plot uses the mean per-accession retention of the two Omicron accessions to preserve the legacy grouping distinction. Full-reference uniqueness uses all selected reference occurrences; it is not restricted to alignment support. Lines are visual guides connecting measured discrete configurations sorted by observed reference density, not fitted or interpolated results. The primary Omicron panel uses an explicitly marked expanded vertical scale; RaTG13 and uniqueness retain approximately 0–100% scales. Supporting diagnostics retain full scales.

| Family | Density range | Full-reference uniqueness range | Selected-index uniqueness range |
| --- | ---: | ---: | ---: |
| Minimizer k=21 | 0.0773–0.6647 | 99.91–100.00% | 99.91–100.00% |
| Closed syncmer k=21 | 0.1123–0.5032 | 99.61–99.91% | 99.61–99.91% |
| Open syncmer k=21 | 0.0579–0.4978 | 99.91–100.00% | 99.91–100.00% |
| BPE fixed prefixes | 0.2110–0.3611 | 0.00–0.00% | 0.00–0.13% |
| Minimizer k=5 | 0.1553–0.4055 | 0.05–0.07% | 0.75–1.64% |

Selected retention is not universally monotone in density. The following counts concern adjacent unequal-density grid points, ordered from lower to higher density. They are descriptive changes, not tests of statistical significance.

| Target summary | Family | Increases | Decreases | Equal | S/N range |
| --- | --- | ---: | ---: | ---: | ---: |
| Omicron PZ765866.1 | Minimizer k=21 | 8 | 2 | 0 | 95.14–96.00% |
| Omicron PZ765866.1 | Closed syncmer k=21 | 11 | 5 | 0 | 95.68–96.51% |
| Omicron PZ765866.1 | Open syncmer k=21 | 9 | 6 | 0 | 95.61–96.14% |
| Omicron PZ765866.1 | BPE fixed prefixes | 4 | 0 | 0 | 98.31–98.97% |
| Omicron PZ765866.1 | Minimizer k=5 | 4 | 3 | 0 | 98.35–98.62% |
| RaTG13 MN996532.2 | Minimizer k=21 | 10 | 0 | 0 | 44.16–48.26% |
| RaTG13 MN996532.2 | Closed syncmer k=21 | 6 | 10 | 0 | 47.68–49.28% |
| RaTG13 MN996532.2 | Open syncmer k=21 | 8 | 7 | 0 | 47.91–49.36% |
| RaTG13 MN996532.2 | BPE fixed prefixes | 4 | 0 | 0 | 74.48–83.04% |
| RaTG13 MN996532.2 | Minimizer k=5 | 7 | 0 | 0 | 77.25–80.29% |
| Omicron mean (2 accessions) | Minimizer k=21 | 10 | 0 | 0 | 95.10–95.91% |
| Omicron mean (2 accessions) | Closed syncmer k=21 | 10 | 6 | 0 | 95.58–96.41% |
| Omicron mean (2 accessions) | Open syncmer k=21 | 8 | 7 | 0 | 95.52–96.05% |
| Omicron mean (2 accessions) | BPE fixed prefixes | 4 | 0 | 0 | 98.27–98.95% |
| Omicron mean (2 accessions) | Minimizer k=5 | 3 | 4 | 0 | 98.32–98.60% |

Both syncmer families are context-free here: every unchanged fully mapped seed is reselected. The saved S/C values test that property over the complete grid. Minimizers and BPE can lose reselection despite content survival.

The saturated BPE density remains 0.211049 selected occurrences per reference base. None of the original requested BPE prefixes reaches the 0.18 or 0.10 nominal budgets within 10%. Increasing a request above the 950 learned rules does not provide a sparser configuration.

These are alignment-conditioned, descriptive natural-genome comparisons. Changing a method parameter also changes selected sequence content and, for BPE, seed lengths; density is not an isolated causal intervention. BPE was trained on the same indexed reference. Distinct methods at nearby densities are not automatically declared matched. The original grid and the frozen main-study operating points differ, and neither is silently substituted for the other.

Scientific validation and independent verification must be read with their actual receipts. This local execution does not create a native certification, peer-review verdict, or submission-readiness claim.
