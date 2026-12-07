# Bounded review of the new seed map

Shared commit: `a9685cbe3d8db2cd22047d6dadf4fdea9f801555`, “seed mapping analysis,” commit author PrincessMalu. Added files: `seed_map.py` and `results/seed_map.png`. The saved image was visually inspected; it names Omicron accession PZ765866.1. This is a source/artifact review, not a new formal independent review or a rerun of the genomic benchmark. The teammate checkout remains unchanged.

## What the contribution is

It is a spatial seed-conservation visualization. The top panel marks alignment-derived differences and the fraction of baseline seeds classified as lost in 500-base reference bins. The bottom panel shows individual seed starts classified as retained/lost across spike. It is not an index implementation, a query/reference hit dot plot, or a source-location recovery experiment.

This can help readers see where aggregate losses occur and can make a useful teammate-authored explanatory contribution. Its current data/settings are distinct from the frozen held-out analysis. It should not yet be imported as a verified matched-density figure or as evidence of inability to map reads.

## Findings and actions

| Priority | Source location | Evidence / implication | Recommended action |
|---|---|---|---|
| Major: correctness | seed_map.py:64–71 | `seed_status` compares mapped starts and strings, without validating the whole seed span. Executing that function alone on reference AAAA, query AAA, q2r=[0,1,3], and AAA seeds at start 0 reports preserved=True even though the seed crosses deleted ancestry. | Use whole-span continuity plus exact forward content. The supplied `analysis/study.py::full_span_match` and `analysis/test_evaluation.py` provide the existing predicate/fixtures. This proves a possible error, not its frequency in the saved figure. |
| Major: comparability | seed_map.py:3,39–45,114–116; results/matched.csv | The selected densities are minimizer 0.1819, closed syncmer 0.1805, open syncmer 0.1704, BPE 0.2110. The saved CSV explicitly marks BPE outside tolerance at target 0.18. Max/min is about 1.238. BPE trains on the entire reference with 1024 requested merges; fixed-k methods inherit canonical defaults. Closed syncmers appear; the short-k control does not. | Label this separate exploratory design honestly. For integration with the final study, adapt the visualization to its existing frozen forward configurations and include the short-k control; do not tune new parameters or replace frozen results. |
| Major: interpretation | seed_map.py:10–12,74–90,126–137 | The maximum interval calculation uses whole-genome selected seeds and reference coordinates. It neither independently tokenizes every candidate fragment nor runs lookup/ranking. Fragment boundaries can change minimizer/BPE selection, and individual preserved seeds need not be unique. | Call it a maximum reference interval containing no whole retained seed under the whole-genome representation. Remove the claim that such a read cannot be placed. Actual fragment utility comes from the existing primary and exploratory query experiments. |
| Major before biological use | seed_map.py:30–36,185–188 | Gene coordinates and the PCR consequence annotation are hardcoded, and the same deletion marker is drawn even for a different `--genome`. No accession-specific deletion check or supporting source is recorded by this script. | Verify the coordinate annotation against the reference record, confirm the selected accession has that aligned deletion, and support or remove the PCR label. This bounded review did not verify the biological claim. |
| Moderate: figure reproducibility | seed_map.py:125–137,155–171,197–199 | Per-seed/bin values are kept in memory; console summaries and PNG are produced, but this commit adds no numerical source table, run configuration or receipt for the image. | Save per-seed positions, lengths, status and bin numerators/denominators alongside accession, parameters and input hashes when the author finalizes the visualization. Preserve this original figure. |
| Minor: visual/metric semantics | seed_map.py:129,149,155–163,178–180 | The plot mixes internal zero-based bins with one-based gene/seed displays; gene membership uses seed starts; bins with no selected seeds are colored as zero loss. A seed-start tick is not its whole interval. | Make coordinate conventions explicit; align displayed bins/annotations, state start-based bin/gene assignment, and display undefined empty-bin fractions separately. Consider whole seed spans in a small zoom if that helps explain variable lengths. |

The positive function counterexample, saved densities and source/image hashes are in `seed_map_a9685cb_check.json`. No new BPE training or genomic seed-map execution was performed. No claim is made that all plotted values are wrong or that a particular corrected plot will show the same pattern.

## Place in the shared writing process

1. Credit the actual spatial-visualization work while keeping final contribution wording pending confirmation.
2. Share the full-span fixture and the difference between the root exploratory protocol and frozen study with its author.
3. Let the author decide whether to finalize this as a clearly labeled separate illustration or adapt it to the frozen configurations. Neither requires a new parameter search.
4. Until corrected numerical data exist, discuss the figure as work in progress. Do not insert its numerical claims or the mapping-impossibility statement into Results.
5. If integrated, use one compact panel near the retention discussion, with an explicit illustrative/exploratory caption and data source. It should explain the measured aggregate results, not displace the retention and offset-consensus evidence or expand the seven-page limit.

AI assistance: Codex performed source inspection, visual inspection, the isolated function fixture and these integration recommendations. This is not an independent human review.
