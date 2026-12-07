# Findings and interpretation boundaries

The contribution is a controlled explanation of the relationship between seed conservation, individual specificity, joint positional evidence and candidate workload. It is not a demonstration of a superior production aligner.

## Verified measurements

The exact counts are in [results.md](results.md). One primary density triple qualified: 128-merge BPE, minimizer k=21/w=5, and open syncmer k=21/s=19/t=1 (zero-based t). The short-k diagnostic is k=3/w=6. Its length was chosen using the predeclared rounding rule on calibration BPE mean length; it is not a complete causal isolation of length. The second proposed primary budget failed acceptance. Report measured calibration, full-reference and query densities separately.

At 20% independent substitutions, BPE and short-k retain about half their baseline exact contents, while fixed-21 seeds retain under 1%. Selected-seed survival differs from exact-content survival. Under this model the content expectation is the baseline-length-weighted average of (1-p)^length, not (1-p) raised to the mean length.

The primary informative-anchor metric requires a correct whole-span hit whose string occurs exactly once anywhere in the full reference. A learned BPE token has a training-region occurrence. A correct held-out occurrence supplies an additional occurrence, making the uniqueness endpoint structurally constrained by reference-contained training. Zero informative anchors cannot establish failure of sequence mapping. Selected-index frequency and all-overlapping-reference frequency are different quantities.

The post hoc substitution-only diagnostic uses the existing queries, indexes and configurations. At 20% substitutions, unique correct offset recovery is BPE 998/1000, short-k 999/1000, minimizer21 157/1000 and syncmer21 172/1000. Mean candidate offsets are respectively 7304.877, 13094.158, 0.157 and 0.172. BPE generates 44.2% fewer candidate offsets than this short-k configuration. These are workload counts, not measured speed or memory. Overlapping votes are not independent evidence, and the descriptive differences are not significance claims.

## Supported interpretation

Short exact strings can survive substitutions while remaining individually ambiguous; multiple such hits can jointly identify a source offset. The short-k result shows that this effect is not specific to BPE. The BPE-versus-short-k workload difference is configuration-specific and does not isolate a causal advantage from learned tokenization. High recovery with thousands of candidate offsets exposes a trade-off rather than proving practical alignment superiority.

## Limits that belong in the manuscript

Real-genome correspondence is MAFFT-derived, not independent biological ground truth. Include RaTG13 and SARS-CoV-1 and retain the changed denominators in the gap-neighborhood sensitivity view. The historical alignment monitor failed and the child exit status is unknown, although the saved alignments/maps passed artifact validation. Offset consensus was not evaluated on real genomes or indel-containing queries. There are no unrelated-query negatives, strand-discovery tests, indel-aware chaining/extension, or measured runtime/RAM results. Approximate reference-density matching does not equalize seed length, overlap, query density, information or index cost.

The primary results remain unchanged. The exploratory diagnostic was added after review identified the uniqueness limitation. Preserve that chronology and do not replace the primary endpoint retrospectively. Pending author confirmations, course-cluster execution and instructor policy approval are not verified by this package.
