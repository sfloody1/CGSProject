# Density parameter sweep

The 59-setting grid evaluates all 17 natural target genomes. `grid_manifest.json` records the settings and input identities; `results/receipt.json` records execution.

Run from `FINAL_DRAFT/reproducibility/` after installing `../requirements.txt`:

```sh
python supporting/parameter_sweep/run_sweep.py run --output /tmp/cgs-sweep-reproduction
python supporting/parameter_sweep/analyze_sweep.py --results /tmp/cgs-sweep-reproduction --output /tmp/cgs-sweep-analysis
```

Choose a fresh output directory. The runner checks the saved input and implementation hashes.

Outputs use CSV and gzip CSV. Every compressed file has a header and streams
configurations in manifest order; target records follow manifest accession
order. Coordinates are zero-based. An occurrence is identified by start and
exact forward string, with string length also stored explicitly.

| File | Contents |
| --- | --- |
| `reference_metrics.csv` | 59 reference density, spacing, length, and f_R/f_I uniqueness rows |
| `reference_seeds.csv.gz` | Every selected reference occurrence and its full-reference/index frequency |
| `query_seeds.csv.gz` | Every independently selected target occurrence for every configuration/accession |
| `seed_status.csv.gz` | Every reference occurrence's mapped start, full-span C/S flags, support flags, and frequencies for all targets |
| `retention.csv` | 59 × 17 × 3 aggregate denominator-view rows; aligned_support is primary |
| `receipt.json` | Actual completion, runtime, counts, command, and output hashes |

`content_retention` is C/N, `selected_retention` is S/N, and
`conditional_reselection` is S/C. Primary N includes whole reference seeds
inside the nonterminal alignment span; internal deletions and insertions remain
part of the conservation problem. `f_R` counts all overlapping forward string
occurrences anywhere in the reference, while `f_I` counts occurrences in the
selected index. Uniqueness is occurrence-weighted and separately reported.

The BPE requests 64, 128, 256, 512, 1024, 2048, and 4096 merges use prefixes of
the same frozen 950-rule reference-trained model. The last three requests are
identical effective 950-rule configurations, explicitly retained as requested
grid rows. The parameter grid does not select matched-density settings.

Current presentation is in `analysis/`. The full supporting figure is
`analysis/full_grid_tradeoff.pdf` (6.5 × 3.6 inches, all text 11 points), with
Omicron PZ765866.1, RaTG13 MN996532.2, and full-reference uniqueness. The Omicron
vertical scale is expanded and explicitly annotated; lines guide the eye
between observed settings. `full_grid_diagnostics.pdf` additionally separates
C/N, S/N, f_R uniqueness, and f_I uniqueness. `content_reselection.pdf` shows
C/N and S/C. `full_grid_group_tradeoff.pdf` separately labels the descriptive
two-accession Omicron mean. Read `analysis/findings.md` for exact ranges and
nonmonotonicity counts.

