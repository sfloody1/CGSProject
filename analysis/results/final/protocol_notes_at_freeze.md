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
