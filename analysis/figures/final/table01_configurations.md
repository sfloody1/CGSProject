# Table 1. Configurations and achieved representation costs

Densities count selected occurrences per callable nucleotide. Query ranges are across simulation condition/replicate groups or individual real accessions; all numerators and denominators are retained in the CSVs.

| Method | Parameters | Training | Calibration | Held-out | Full index | Simulation query range | Real query range |
|---|---|---:|---:|---:|---:|---:|---:|
| BPE (128 merges) | merges=128 | 0.3086 | 0.3246 | 0.3274 | 0.3206 | 0.3305–0.3461 | 0.3318–0.3365 |
| Minimizer (k=21) | k=21, w=5 | 0.3308 | 0.3342 | 0.3279 | 0.3303 | 0.2790–0.2877 | 0.2801–0.2851 |
| Open syncmer (k=21) | k=21, s=19, t=1 | 0.3328 | 0.3320 | 0.3298 | 0.3316 | 0.2839–0.2908 | 0.2857–0.2868 |
| Minimizer (k=3) | k=3, w=6 | 0.2997 | 0.3052 | 0.3034 | 0.3025 | 0.2913–0.2945 | 0.2925–0.2960 |

| Method | Mean length (nt) | Length range | Selected occurrences | Unique occurrences | Index bytes | Model bytes |
|---|---:|---:|---:|---:|---:|---:|
| BPE (128 merges) | 3.119 | 1–6 | 9586 | 0 | 55253 | 1547 |
| Minimizer (k=21) | 21.000 | 21–21 | 9877 | 9868 | 312176 | 0 |
| Open syncmer (k=21) | 21.000 | 21–21 | 9915 | 9915 | 313577 | 0 |
| Minimizer (k=3) | 3.000 | 3–3 | 9047 | 0 | 51346 | 0 |

Storage is actual UTF-8 JSON serialization under the same convention; it is not RAM consumption. Uniqueness uses all overlapping occurrences anywhere in the reference. The short-k configuration is diagnostic. No second density budget passed calibration.
