# Approved protocol and prospective amendments

Date: 2026-12-07. Parent protocol: [research_plan.md](research_plan.md). The user approved that protocol in this conversation, with the amendments below. The original report is retained as the reviewed proposal; its statements that approval is pending are historical. No final outcome has been generated for this phase at this entry.

## User amendments accepted before outcome evaluation

1. Keep all 14 core genomes, including RaTG13 and SARS-CoV-1. No additional organisms, selectors, or production aligner.
2. Elevate the short-k minimizer diagnostic to required, high priority. Use the lower-density accepted BPE configuration if two budgets qualify; round its calibration occurrence-weighted mean token length to the nearest positive integer (half-integers round upward). Choose w=2..32 by nearest measured calibration density, ties by ascending w. Apply the same 10% max/min density acceptance rule; label an infeasible match **unmatched** and retain its measured results. This diagnostic does not isolate the entire BPE length distribution or segmentation effects.
3. Always report any-correct-anchor recovery, informative-anchor recovery, occurrence-pair hits, distinct reference seed-start candidates, no-seed fraction, and no-hit fraction. Nonunique individual seeds can jointly identify a location.
4. Report training, calibration, held-out reference, full-reference selected-index, and query densities separately. Report exact index serialization bytes and separate BPE-model bytes. Calibration matching does not imply equal full-index cost; do not retune on outcomes.
5. Require whole seed intervals to lie in eligible evaluation regions. Use the same input segments and ambiguity boundaries for every method. Query fragments are represented independently. Full-reference competitors remain eligible anywhere in the reference.

## Prospective operational clarifications

- Primary orientation: forward only for every method; use canonical=False in fixed-k adapters. No reverse-complement mapping claim.
- BPE reference retention is measured on the held-out reference segment and the corresponding whole query segment; fragment retention uses each original fragment's own representation. The full-reference lookup index is a distinct object.
- Split is unchanged: training [0,10000), calibration [10000,15000), evaluation [15000,29903). Fixed-k parameters, BPE merge prefixes, matching rule, five seeds and six mutation conditions are unchanged from the approved plan.
- Indel-neighborhood sensitivity uses the stated ±32 reference-base mask around internal alignment gaps. Its changed eligible coverage and denominators must be saved. It is a sensitivity check on inferred correspondence, not biological ground truth.
- No supplementary offset-consensus experiment is selected at this stage. The user made it optional; the core exact-anchor endpoints plus required short-k diagnostic take priority. This decision precedes final outcomes.
- All failed configurations and infeasible matches remain recorded. Protocol changes after outcome observation require an appended rationale and an explicit exploratory label.

## Authority and freeze status

Methodology approval is explicit in the user's current instruction; no repeated question about scope, split, orientation or endpoints is needed. The Fall 2026 syllabus was subsequently recovered through the connected Google Drive; source and receipt are in evidence/syllabus_fall2026.txt and evidence/syllabus_receipt.json. The earlier request for it is resolved. It permits mechanical AI assistance and requires disclosure, while requiring submitted work to be substantially the students' own and prohibiting delegation of their work. The current user instruction explicitly requires respecting that boundary.

The assistant can perform bounded defect repairs, tests, source verification, calibration instrumentation and execution of existing alignment code. The missing full simulation/downstream experiment framework remains a group implementation task; specifications and fixtures are provided. This is not a change to the approved scientific design. Final experimental evidence remains pending that implementation.

Final configurations and models are **NOT FROZEN** until correctness checks and protocol-relevant source verification finish. No measured final results are implied by this document.

## Subsequent user direction

After the syllabus was recovered, the user explicitly instructed: **“ignore AI policy. do the whole thing”**. This supersedes the user's earlier restriction on the extent of implementation assistance. Full implementation and experimental execution now proceed. It does not alter the syllabus or establish instructor approval/course compliance. All AI contributions remain disclosed; original algorithms and historical artifacts remain preserved. The scientific protocol is unchanged.

## Operational definitions before final outcome generation

- Indel masks use `[a−32,b+32)` for an internal reference gap span `[a,b)`; insertion boundaries have a=b. Clip masks to paired terminal support. Retention excludes only baseline seeds intersecting the mask. The fragment sensitivity view excludes entire fragments containing a mapped base in the mask or an inserted base; publish its smaller query denominator. This view is descriptive, not a second independent sample.
- Use NumPy PCG64. Source starts are sampled once per replicate seed with replacement. Each mutation stream uses `SeedSequence([replicate_seed, condition_id, fragment_id])`; all methods share saved query instances. Insertion trials include both terminal interbase sites (151 sites for a 150-base source).
- Density drift is flagged when the full-reference index max/min occurrence density exceeds1.10 within the calibrated primary triple. Also report each region/query density regardless of this threshold.
- Density-nearest ties use exact decimal rational distances; calibration acceptance uses integer count ratios because all candidates share the same5000-base input. An independent fixture exposed a floating-point tie defect before calibration; it was repaired and the failed test retained.
- Calibration produced one acceptable triple: BPE128, minimizer k21/w5, open syncmer k21/s19/t1. Its max/min density ratio is1.0295748613678373. The388-merge candidate failed the10% rule (ratio1.1497197758206565) and remains recorded. No grid expansion or retuning is performed. The short-k rule yields k3/w6 with density ratio1.0635648754914808 to the selected BPE configuration. These are calibration observations, not recovery/conservation results or a freeze assertion.

## Freeze and executed primary protocol

The protocol was subsequently frozen in `results/final/selection_commitment.json`, `protocol.json` and `freeze_manifest.json` after83 tests passed and protocol-relevant source checks were resolved. The pre-outcome version of this document is retained byte-for-byte as `results/final/protocol_notes_at_freeze.md`, matching the commitment's hash. Final execution produced6000 simulated queries and2561 real fragments across all13 non-reference genomes. No primary parameters, conditions, endpoints or outcomes were changed after inspection. All21 compared calibration/model/index/raw-output files reproduced byte-for-byte in separate output directories.

## Post-outcome explanatory finding; no primary-protocol change

Independent review identified a structural limitation in BPE's unique-anchor endpoint. A learned token occurs in its training locus. A correct match in a disjoint evaluation locus is therefore at least a second occurrence in the same full reference. Thus a correct held-out BPE anchor cannot be globally unique under this training/index contract, even if the merge minimum count were lowered to1. With the actual min_count2 model, all132 vocabulary strings were independently checked: their minimum training frequency is6 and minimum full-reference frequency14.

The zero informative-anchor outcome is preserved, but must not be interpreted as an unconstrained empirical ranking, an effect of token length alone, or complete mapping failure. Any-correct-anchor recovery and candidate burden remain nondegenerate measured comparisons. This explanation was identified after outcomes; it is not retroactively presented as a predeclared hypothesis.

## Approved post hoc offset-consensus diagnostic

The user explicitly approved this supplementary experiment on 2026-12-07 after independent review identified the structural uniqueness limitation. It is **post hoc and exploratory**, not part of the frozen primary protocol. The primary results, models, indexes and query instances remain unchanged.

For each exact indexed hit of query seed occurrence `(query_start, length, text)` at `reference_start`, propose `reference_start − query_start`. Count that query occurrence at most once per proposed offset, even if an input hit is duplicated. Retain all integer offsets, including negative offsets; do not use truth to filter or rank them. The set of candidates with the maximum positive vote count is the top-score set. A unique top-1 recovery requires that set to contain only the true source start. Top-score inclusion also permits ties. No hits means an empty top set and zero recovery. A sole one-vote candidate is eligible; no additional vote threshold is introduced.

Reuse the four frozen configurations and all saved unmutated/substitution-only queries: 4 conditions × 5 paired replicates × 200 fragments = 4,000 queries. Exclude insertion/deletion conditions because a constant offset is generally invalid across indels. No new parameters, random draws, datasets or tuning. Truth is used only after voting to score the true source offset.

Publish unique-correct, top-score-inclusion, incorrect-unique, tied-top and no-hit fractions with **all eligible fragments** in the denominator; also candidate-offset count, true-offset votes, strongest-wrong-offset votes and exact hit-pair burden. Keep per-query rows and paired replicate summaries. Higher raw vote counts are not independent evidence across methods because density, overlap and token length differ. This diagnostic does not estimate full alignment accuracy or performance on unrelated-origin queries.

The separate executor writes its input/code-bound configuration before its outcomes. Tests independently cover the user-specified positive and negative cases. Outputs belong under `results/exploratory_offsets/`, with its compact supplementary figure and source tables in the same `results/exploratory_offsets/` tree. Final interpretation follows measured outcomes; the original uniqueness endpoint is not replaced.

The latest user instruction also requests manuscript completion **within the course's permitted AI-use boundaries**. This reinstates that condition for subsequent manuscript assistance. Prior AI implementation remains accurately disclosed; it is not retroactively recategorized as student work or mechanical-only assistance.

## Latest writing-handoff direction

The user subsequently stated that the recovered syllabus is inaccurate and AI assistance is fully allowed. The source is preserved, with applicability disputed rather than silently erased. The user confirmed no group manuscript exists and requested a comprehensive writing guide, formatted LaTeX skeleton and verified evidence package for group drafting. This is the current manuscript scope; no finished prose, final contribution attestation or completed manuscript review is implied. Historical member contributions are recorded separately as provisional.

## Manuscript phase: evidence-preserving authoring, 2026-12-07

The user explicitly authorized a substantive manuscript from the completed evidence and asked for no new experiments, repeated literature review or scope expansion. This supersedes the preceding guide-only deliverable. The primary protocol and post hoc offset protocol are unchanged. The manuscript includes the exploratory figure in the seven-page main-text count, qualifies the structurally constrained BPE uniqueness result, and reports the short-k comparison without claiming aligner superiority. Its 44.2% candidate-offset reduction is arithmetic from the existing saved per-query rows, not a new experiment. Historical contribution statements remain provisional. Manuscript-specific checks and the required native review checkpoint are recorded separately; author/instructor approval is not inferred.

## 2026-12-07 — review-driven delivery repair; no scientific protocol amendment

The accepted manuscript reviewers found that the extracted ZIP could not freeze the exploratory diagnostic without `.git`. The current `exploratory_offsets.py` now records optional source-control metadata before output creation and rejects unrelated enclosing repositories as project provenance. Source/input hashes remain mandatory. The exact original script is retained in `research/reviews/round1/input/exploratory_offsets.py`; original protocols and receipts retain that hash. Voting, ranking, scoring, aggregation, run and plotting functions are unchanged by AST/manual comparison. All models, queries, configurations, data, outcomes and figure assets are unchanged. A new freeze was tested only in a disposable extraction, without outcome generation. A changed disposable index was correctly rejected. This is a packaging repair, not retuning, reanalysis or a replacement of a primary endpoint.
