# Restored multiscale spatial analysis

This is a descriptive reconstruction from frozen final outputs, not a new experiment or an independent scientific review. The primary configuration and all upstream data remain unchanged. The main paper was not edited.

## Rule frozen before regional statistics

`region_rule.json` fixes the region assignment before reading per-seed outcomes: a baseline seed belongs to S if its **start** is in `[21562,25384)` in NC_045512.2; all other eligible starts belong to rest. Eligibility is `aligned_support=1`, requiring the entire seed inside nonterminal alignment support while retaining internal gaps. Gene-boundary crossing seeds are assigned by start. S and rest exactly partition genome N/C/S. Deletion overlap is a separate full-interval intersection calculation, not a regional denominator.

N is the number of eligible baseline occurrences. C is whole-span exact content survival; S is selected survival, which additionally requires reselection of the identical mapped occurrence. Content loss is N−C; content surviving but not reselected is C−S. Ratios are C/N, S/N, and S/C. These are finite-genome descriptions; no independence, uncertainty, or significance inference is made.

## Annotation and deletion evidence

The exact-version NCBI GenBank records already retrieved in `verification_round/data/source_records/ncbi_exact_versions.gb` provide reference S `21563..25384` and PZ765866.1 S `21501..25313` (1-based inclusive). The reference sequence equals the frozen FASTA; the independent saved MAFFT replay's ungapped sequences equal both authoritative records. Both annotated S CDS translations were checked against its nucleotide sequence with the standard genetic code.

The saved internal deletion is reference `[21764,21770)` (1-based 21765–21770), sequence **TACATG**. Its query junction is 21702 (0-based). The entire deleted interval is absent in the saved alignment and the immediately flanking query bases are consecutive. Reference H69/V70 complete codons are instead `[21766,21772)`, sequence CATGTC. The nucleotide gap crosses codon boundaries. Exact translated flanks support absence of H69/V70 between reference I68 and S71, alongside A67V. GenBank has gene/CDS annotations, not an explicit deletion feature. This is sequence/alignment evidence and does not establish clinical, causal, assay, or mapping outcomes.

```
Reference context [21744,21790): TGTTACTTGGTTCCATGCTATACATGTCTCTGGGACCAATGGTACT
Query aligned context:          TGTTACTTGGTTCCATGTTA------TCTCTGGGACCAATGGTACT
Reference residues 61–85: NVTWFHAIHVSGTNGTKRFDNPVLP
Query residues 61–83:     NVTWFHVISGTNGTKRFDNPVLP
```

## Regional counts

| Accession | Method | Region | N | C | S | S/C |
|---|---|---|---:|---:|---:|---:|
| PZ765866.1 | bpe | S | 805 | 768 | 748 | 0.9740 |
| PZ765866.1 | bpe | rest | 5483 | 5451 | 5434 | 0.9969 |
| PZ765866.1 | minimizer_k5 | S | 780 | 734 | 729 | 0.9932 |
| PZ765866.1 | minimizer_k5 | rest | 5157 | 5123 | 5110 | 0.9975 |
| PZ765866.1 | minimizer_k21 | S | 735 | 619 | 609 | 0.9838 |
| PZ765866.1 | minimizer_k21 | rest | 5179 | 5054 | 5042 | 0.9976 |
| PZ765866.1 | open_syncmer | S | 756 | 637 | 637 | 1.0000 |
| PZ765866.1 | open_syncmer | rest | 5196 | 5082 | 5082 | 1.0000 |
| PZ765866.1 | closed_syncmer | S | 796 | 668 | 668 | 1.0000 |
| PZ765866.1 | closed_syncmer | rest | 5295 | 5179 | 5179 | 1.0000 |
| MN996532.2 | bpe | S | 805 | 579 | 486 | 0.8394 |
| MN996532.2 | bpe | rest | 5503 | 4691 | 4212 | 0.8979 |
| MN996532.2 | minimizer_k5 | S | 780 | 566 | 524 | 0.9258 |
| MN996532.2 | minimizer_k5 | rest | 5178 | 4372 | 4143 | 0.9476 |
| MN996532.2 | minimizer_k21 | S | 735 | 203 | 177 | 0.8719 |
| MN996532.2 | minimizer_k21 | rest | 5200 | 2661 | 2563 | 0.9632 |
| MN996532.2 | open_syncmer | S | 756 | 220 | 220 | 1.0000 |
| MN996532.2 | open_syncmer | rest | 5214 | 2688 | 2688 | 1.0000 |
| MN996532.2 | closed_syncmer | S | 796 | 220 | 220 | 1.0000 |
| MN996532.2 | closed_syncmer | rest | 5316 | 2728 | 2728 | 1.0000 |

All 600 accession/configuration/bin combinations independently reaggregate from saved occurrences to the frozen bin N/C/S; all 10 genome totals match frozen retention output. S/rest comparisons are descriptive and regions differ in sequence composition and event distribution. In both genomes, each displayed method has higher selected loss in S than rest. These summaries do not identify a causal region effect.

The previously highlighted `[22500,23000)` bin is explicitly **post hoc**. For minimizer k=21 it is the unique maximum among 60 bins in each accession: Omicron 34/103 (33.01%) and RaTG13 95/103 (92.23%) selected loss. It is distinct from the verified 69/70-associated deletion. No maximum claim is generalized to every method; `posthoc_focus_bin.csv` reports all five ranks.

## Figures and schemas

- `derived/manuscript_genome_context.pdf` and `.svg`: native 6.5 × 8 inches, lettering at least 11 pt; annotated genes, mutation strips, two five-method heatmaps on one shared 0–100% scale.
- `derived/manuscript_spike_detail.pdf` and `.svg`: native 6.5 × 7.5 inches, lettering at least 11 pt; every eligible Omicron S-start seed as a complete span, plus deletion detail showing all overlapping seed intervals. Separate lanes prevent overlapping spans from hiding statuses. Adjacent BPE spans can appear continuous at full-S scale; the larger archive and local inset preserve detail.
- `derived/multiscale_spatial_full.pdf` / `.svg`: 15 × 17.2 inch vector archive combining genes, two heatmaps, whole Spike seeds, and deletion detail. `multiscale_spatial_compact` omits the deletion detail at 15 × 13 inches; it is an archive alternative, not a 6.5-inch manuscript substitute.
- `regional_retention.csv`: 30 rows (two accessions × five methods × S/rest/genome); N/C/S and losses/ratios.
- `reference_genes.csv`: exact GenBank gene feature positions, 0-based half-open and original 1-based location.
- `deletion_evidence.json`: authoritative annotation, exact reference/query context, protein translation checks, and coordinate-system distinction.
- `deletion_seed_overlaps.csv`: every eligible Omicron seed intersecting the verified nucleotide gap; separate from S/rest assignment.
- `individual_spike_status.csv`: all 3,872 eligible Omicron S-start seed occurrences, original full-span C/S flags and explicit three-state status.
- `whole_genome_bins.csv`: 600 recomputed eligible start bins, exact reconciliation against saved primary bins.
- `posthoc_focus_bin.csv`: counts, selected loss, rank, and ties for the prior highlighted bin for each method/accession.
- `receipt.json`: exact input/output hashes, observed versions, internal checks, and explicit independent-review-pending status.

## Suggested manuscript captions

**Genome context.** Reference genes and selected-seed loss for Omicron PZ765866.1 and RaTG13 MN996532.2. Each 500-nt reference-start bin reports (N−S)/N among whole seeds inside aligned support; both accession panels share a 0–100% scale. Gray terminal strips mark unsupported reference sequence, not internal substitutions. Upper mutation strips show substitutions; lower strips show internal deletions in red and insertions in green. Blue outlines indicate the reference S gene `[21562,25384)`. Dashed outlines indicate the post hoc `[22500,23000)` bin, the unique minimizer-k21 maximum in each displayed accession (34/103 and 95/103 lost). Frozen primary methods use minimizer w=9, open syncmer k=21,s=17,t=2, closed syncmer k=21,s=12, and BPE with requested merge cap 1,024 and 950 learned merges. Whole-genome loss is not evidence of fragment placement failure.

**Spike detail.** Individual eligible baseline seed intervals in the Omicron Spike region and near a verified six-base deletion. Gray denotes selected survival, blue exact content survival without reselection, and red content loss, using the original whole-span correspondence test. Overlapping intervals occupy separate vertical lanes; lane height has no biological meaning. Panel A shows S-start occurrences; panel B includes any seed interval overlapping its displayed window. The shaded deletion is `[21764,21770)`, TACATG (1-based 21765–21770), verified against exact-version GenBank sequence and saved alignment. Its gap crosses codon boundaries; annotated translations support missing H69/V70 with adjacent A67V. This annotation is descriptive and makes no clinical or causal claim.

## Historical differences and limitations

The inspected historical `archive/final-group-worktree/seed_map.py` uses minimizer w=10, open s=16, closed s=11, and a BPE requested-cap label without actual learned count. Its binary preservation uses mapped start and string equality rather than the final whole-span consecutive-mapping requirement. It does not separate content loss from reselection loss. Its mutation-site function includes terminal missing reference bases (the previous audit found 225 historical sites, of which 126 were unsupported terminal positions), and its loss heatmap saturates at 50%, unlike this shared 0–100% scale. Historical code states a clinical deletion association and equates seedless spans to mapping failure; neither inference is reproduced here. It also mixed 1-based and 0-based plotting coordinates. The original historical script and image remain untouched. These are reasons to derive figures from the verified final outputs, not to change frozen experiments.

A separate AI context independently reconstructed sequence, alignment, status and plotted-record evidence; see `../../verification_spatial/`. Internal reconciliation and deterministic reproduction are distinguished from that independent check. No claim of submission readiness is made here.

## Reproduction

```
/tmp/cgs-independent-reproduction/.venv/bin/python supporting/multiscale_spatial/build_multiscale.py --output-dir supporting/multiscale_spatial/reproduced
```

Run from FINAL_DRAFT; requires NumPy 2.4.4 and Matplotlib 3.10.8. The renderer uses only standard-library parsing beyond those existing pinned dependencies. No Biopython or pandas installation was needed. The saved source retrieval receipt supplies NCBI provenance; no manuscript or unpublished artifact was sent to an external service.
