# Claim-to-evidence pointers for writing

This is a compact handoff index to existing evidence, not a new literature review or certification of the shared Overleaf manuscript. Citation keys refer to [references.bib](references.bib); source support below reuses the prior published-text verification.

| Claim | Direct evidence or verified source locator | Boundary |
|---|---|---|
| Density, lengths and serialized costs | ../analysis/figures/final/table01_configurations.csv | Actual densities; JSON bytes are not RAM. |
| Content and selected retention | ../analysis/results/final/simulation/per_query_metrics.csv; ../analysis/figures/final/figure01_source.csv | Baseline seed-occurrence denominators, not fragment counts. |
| Correct/informative primary anchors | Same raw simulation file; ../analysis/results/final/real/per_query_metrics.csv | Full-span correspondence and all-reference uniqueness. |
| Joint source-offset recovery and burden | ../analysis/results/exploratory_offsets/per_query.csv; per_replicate.csv in that directory | Post hoc, identity/substitutions only; all eligible queries in denominator. |
| Real genomes and gap sensitivity | ../analysis/figures/final/real_summary.csv; alignment_sensitivity.csv | Alignment-derived correspondence; view-specific denominators. |
| Minimizers can lose selection despite unchanged content | edgar2021, Introduction/Submer conservation; shaw2022, section 3.3.2 | Flanking competition can affect selection, not content identity. |
| Open syncmers use internal k-mer information | edgar2021, Methods/Open syncmers definition | Fixed ordering and tie/orientation conventions. |
| Minimizer density approximations are conditional | zheng2020, section 2.3.1/Theorem 3; marcais2018, sections 2.1.3-2.2 | Do not replace observed finite-genome densities with 2/(w+1). |
| Length and repetitive hits affect conservation and downstream cost | shaw2022, sections 3.4 and 5.2.3; jain2020, Introduction | Prior studies' runtime results are not this study's measurements. |
| BPE learns variable-length units | lindsey2025, sections 1 and 2.5 | Classification benchmarking does not validate mapping. |
| Several anchors can jointly support a location | li2018, section 2.1/Chaining; shaw2022, section 5.2.3 | Our constant-offset votes are not a complete chaining/extension aligner. |
| Locally consistent parsing connects representation with downstream tasks | ashyralyyev2026, Results/Properties of LCP cores and Alignment accuracy | Contextual prior work; no LCP implementation or comparison here. |
| MAFFT supplies inferred alignment correspondence | katoh2013, Basic Concepts and Usage; ../analysis/research/alignment_provenance.md | Software citation alone does not establish alignment truth. |

The independent-substitution expectation, sum_l n_l(1-p)^l / sum_l n_l, follows directly from the declared probability model. It applies to exact content, not segmentation or indels. The BPE uniqueness limitation follows from the reference-contained training design and the full-reference occurrence definition; literature citations cannot substitute for that argument.
