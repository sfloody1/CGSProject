# Natural-genome supporting evidence

Start with the [supporting tables](natural_genome_tables.pdf), [findings](findings.md).

- `all_accessions_retention.csv`: 17 target genomes × 14 configurations, with exact eligible, content-surviving and selected-surviving counts.
- `robustness_relatives.csv`: six relatives × three 21-base methods × three density targets, including achieved densities and matching status.
- `variant_ranges.csv`: ranges across eleven variant accessions, not confidence intervals.
- `spatial_comparison.csv`: regional and genome-wide loss, with explicit denominators.
- `density_operating_points.pdf`: discrete saved settings for RaTG13 and pangolin coronavirus. Hollow blue squares identify the unmatched 0.10 group; orange crosses at the same density share that status. Content and selected markers coincide for syncmers. This is not a continuous parameter sweep.
- `summary.json`: input hashes and aggregation results.

All comparisons use the common forward-oriented configurations.

Rebuild these summaries from `FINAL_DRAFT/reproducibility/` without rerunning experiments:

```sh
python3 supporting/natural_genomes/build_tables.py
MPLCONFIGDIR=/tmp/cgs-mpl python3 supporting/natural_genomes/plot_density_settings.py
```

Natural genomes test conservation under observed variation, including indels. Simulations test source localization with known substitutions and exact ground truth. Neither alignment-derived divergence nor related accessions should be treated as independent simulated mutations or biological replicates.
