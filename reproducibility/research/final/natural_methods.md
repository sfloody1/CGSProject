# Natural-cohort survival and paired maps

This AI-assisted component retains the original 18-genome cohort, whole-reference BPE fitting, and the group's forward selectors. It repairs the start-only correspondence test and hardcoded map configurations in the original `seed_map.py`. It does not reuse the old spike/clinical annotation or its interpretation of a seedless interval as an unplaceable read.

## Prospective scope and workflow

The `research-plugin-orchestrator` skill was read at `/Users/kurtisyoon/.agents/skills/research-plugin-orchestrator/SKILL.md`, together with its routes and scientific-verification references. The bounded route is implementation correction, existing-artifact provenance validation, independent semantic controls, and a disposable figure-format preflight. New alignment, retraining during natural analysis, literature retrieval for unused clinical annotations, and another broad review are not needed for this component. Final seed outcomes must be computed only after the coordinating agent freezes `outputs/final/protocol.json`.

The executable requires the frozen protocol's `input_hashes` and verifies each recorded input. It takes `reference`, `reference_accession`, `cohort_fasta`, `divergence_tsv`, `configs_path` (or embedded `configs`), `bpe_model`, `natural_primary_view`, and `map_accessions`. All configurations, including additional historical density budgets, come from that protocol. The primary view must be `aligned_support`. The BPE model is loaded from the frozen file and never trained by this module. Configured merge counts select prefixes of that frozen model. The primary paired-map settings are BPE, minimizer k=21, open syncmer k=21, closed syncmer k=21, and minimizer k=5, all from the common primary budget.

Run from the project root:

```sh
python3 -m final_study.natural --protocol outputs/final/protocol.json --output outputs/final/natural
```

An existing nonempty output directory is rejected. A completed run records its exact protocol/source hashes, output hashes, configuration/target counts, and map-provenance receipts. This document describes the implementation and preflight; the generated receipt, rather than this document, establishes whether the final run completed.

## Estimands and denominators

Coordinates are zero-based and half-open. A reference selection is an exact nonempty A/C/G/T string with its complete interval inside the reference. The full reference and each full query genome are independently selected using the same frozen method configuration and BPE vocabulary.

For reference selection `(r,x)`, content survives only if its mapped query start exists, **every** query base in the complete interval maps consecutively to `r, …, r+|x|−1`, and the query's forward string equals `x`. Selected survival additionally requires `(q,x)` to appear in the independently selected query set. Matching starts, matching text elsewhere, and a proper prefix of a longer BPE token cannot satisfy this definition.

For an eligible reference-selection count `N`, content count `C`, and selected count `S`, the recorded rates are `C/N`, `S/N`, and conditional reselection `S/C`. The implementation checks `0 ≤ S ≤ C ≤ N`. Zero denominators yield `NaN`, never an invented zero. Length-specific summaries use the same definitions within each reference-seed length.

Three views are retained:

- `aligned_support`, primary: the entire seed lies between the first and last paired reference bases. Internal deleted positions remain inside this support and can cause survival losses. Excluding every unpaired base from the primary denominator would instead hide deletion-crossing failures.
- `all_reference`: every selected reference seed, preserving an explicit comparison with whole-reference historical counting. Seeds extending into terminal unsupported reference sequence are counted separately; their survival cannot be established from this alignment.
- `outside_gap32`: the entire seed lies in aligned support and avoids the union of the expanded internal gap intervals. A deletion `[a,b)` excludes `[a−32,b+32)` and an insertion at boundary `a=b` excludes `[a−32,a+32)`, clipped to aligned support. Testing only the start of a seed against this mask is insufficient.

`f_R(x)` counts all overlapping forward exact occurrences in the complete reference. `f_I(x)` counts selected reference-index occurrences. They come from `CompactIndex` and its shared reference-frequency cache, and remain distinct in the seed-level data and occurrence-weighted summary means. The pipeline constructs the validated index from the same reference selections; its counts are not inferred from natural targets. Counts of eligible and retained reference-unique seeds use `f_R=1`.

These are descriptive, alignment-conditioned results for the existing related cohort. They are not independent biological replicates, ground-truth homology, experimental mutation probabilities, or fragment-placement results. No confidence interval or population-generalization claim is manufactured from the correlated seeds or genomes.

## Alignment evidence and mutation tracks

All 17 target accessions are paired with metadata from the original `divergence.tsv`; missing, duplicate, or extra cohort/label records fail. The 13 reused older maps must match hashes in `legacy_v2/research/evidence/alignment_preflight/manifest.json`, whose validation states that regenerated and historical maps are identical. The other four maps must match each accession's successful validation receipt in `outputs/final/alignment/receipt.json`. Every coordinate pair is checked again for dimensions, integer values, bounds, strict forward monotonicity, and reciprocal correspondence before scoring.

The older 13-map provenance establishes artifact validation PASS but has an incomplete original native process-monitoring receipt. The new component records that limitation explicitly and does not upgrade it to native workflow PASS. No alignments are repeated to improve the historical receipt. Identical validated maps establish artifact identity, not independent biological correctness.

Internal substitutions, insertion blocks, and deletion blocks are derived directly from the saved alignment maps. Terminal unaligned reference and query sequence is recorded under separate event kinds. Terminal overhangs never enter internal-indel counts or the ±32 internal-gap mask. An insertion uses the reference coordinate of its right flanking paired base and has zero reference interval length; its nonzero query interval records inserted bases. Divergence is recomputed as `(substitutions + internally inserted bases + internally deleted bases)/(paired bases + internally inserted bases + internally deleted bases)`.

Gene annotations and clinical tracks are omitted because they are unnecessary to interpret the conservation map and their original hardcoded source was not independently established in this component. Reference coordinates and alignment-derived mutation tracks suffice.

## Output contract and map interpretation

- `retention.csv`: every target × frozen configuration × view; exact numerators, denominators, conditional reselection, terminal unsupported counts, and reference-frequency summaries.
- `survival_lengths.csv`: the same counts split by reference-seed length.
- `coverage.csv`: alignment support, terminal coverage, internal differences, divergence, and gap-mask base counts for every target.
- `mutation_tracks.csv`: reference/query coordinates for each internal difference or terminal unsupported interval.
- `map_seed_status.csv.gz`: every reference selection for the two prospectively selected map targets and all configurations, with start, length, text, mapped start, content/selection status, support/mask eligibility, `f_R`, and `f_I`.
- `map_bins.csv`: 500-base reference bins for those targets, all configurations, and all three views. Seeds are assigned by their **reference start**, including seeds that extend across a bin boundary. The final bin is shortened to the reference end. The program requires binned denominator/content/selected/terminal counts to sum exactly to their genome-wide counterparts.
- `paired_map.pdf` and `.png`: one compact paired Omicron/RaTG13 figure using the same five primary configurations, separate content-loss and selected-loss panels, and one fixed 0–100% loss scale. Primary eligible-start denominators are used. Empty bins are gray; terminal unsupported reference intervals are separately shown. Upper/lower mutation tracks distinguish substitutions and internal indels.
- `receipt.json`: identities, provenance status, conventions, and completion evidence.

The figure's chosen examples and five configurations are fixed before observing final seed outcomes. The raw tables preserve all natural targets and additional configured budgets; the figure is a location map, not a claim that the two displayed genomes represent the whole cohort.

## Verification scope

`python3 -m unittest final_study.test_natural -v` initially passed 13 controls: insertion/deletion false positives with identical starts and strings, content-versus-selection denominators, whole-interval support, terminal/internal event separation, full-seed gap masking, no terminal-generated gap masks, bin boundaries and missing denominators, `f_R≠f_I`, malformed map rejection, invalid/duplicate seed rejection, fully unsupported alignments, and 60 randomized comparisons against an independent reference-to-query/basewise oracle. The production scorer scans the opposite query-to-reference direction. These controls can falsify the repaired semantics; they do not certify biological homology.

A read-only preflight resolved all 17 accession-bound map hashes and rechecked all reciprocal coordinate pairs without calculating seed outcomes. A disposable figure made solely from artificial bin fractions preflights Matplotlib/PDF/PNG rendering before the final run. Its temporary font-cache warning, if emitted by the restricted environment, is a dependency startup issue rather than a scientific result. Final figure inspection and scientific output reconciliation remain tied to the final run's artifacts.

The additional sequence-identity preflight passed for the reference and all 17 targets. The archived regenerated FASTA path is absent in this checkout; the retained `legacy_v2/covid_genomes/ncbi_dataset/data/genomic.fna` instead exactly matches the older manifest's recorded cohort hash `d619a9390b43114d65d9b9e5b5b13b70155059df4ccfad7d3ae7fdd78115a2e8`. Its reference and 13 mapped target sequences exactly equal the corresponding current records. For the other four targets, SHA-256 of each normalized current reference/query sequence equals the accession-specific sequence hashes in `outputs/final/alignment/receipt.json`. The expanded current cohort file hash is `b55501311585092068d421da984b6081318918d3d70a2e3b951652608c7f3ae2`; its different file identity does not mean the reused individual records changed. This was a read-only comparison, not another alignment run.

The disposable map render completed and its PNG was visually inspected: both targets' paired content/selection panels, all five row labels, coordinate axes, common color scale, and the four-item legend fit without clipping. The artificial rows do not supply any natural-cohort scientific result.
