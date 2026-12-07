# Proposed final research plan — group review required

**Date:** 2026-12-07. **Deadline:** December 11, 2026, 11:59 p.m. for source code/README/report. **Status:** proposed methodology, not approved or executed. This plan responds to feedback F1–F9 in [project_assessment.md](project_assessment.md) and the defects in [repository_audit.md](repository_audit.md).

## 1. Question, hypothesis, and intended contribution

**Question:** At comparable reference seed densities, how do minimizers, open syncmers, and BPE-style tokens trade off exact homologous seed retention and positional specificity, and how does that trade-off affect recovery of informative anchors from short coronavirus sequence fragments?

**Hypothesis to test:** BPE's short tokens may retain content under mutation while creating many ambiguous reference hits; therefore a conservation advantage may not yield an advantage in informative-anchor recovery. For fixed-k selectors, syncmers' context independence may reduce selection losses, while spacing and fragment boundaries influence whether any anchor survives. These are falsifiable expectations, not desired outcomes.

The contribution is a controlled, explainable comparison linking representation properties to a concrete seeding task. No claim of a new state-of-the-art mapper, novel seeding algorithm, or previously unstudied research gap is necessary. The professor already accepted the SARS-CoV-2 motivation. The creative element is testing when a high survival fraction fails to identify a useful location, supported by length and ambiguity diagnostics.

**Operational application:** Build an exact string→selected-reference-position index. Independently represent an input fragment, look up its selected strings, and return all exact seed hits. Score whether at least one hit anchors the fragment at a homologous reference position, and how many competing hits are produced. Do not claim full read alignment, clinical diagnostic performance, variant classification, or recovery of a complete gapped alignment.

A sequence of individually nonunique seeds can jointly locate a read. Consequently, unique-anchor recovery is deliberately a sufficient condition for an informative anchor, not a necessary condition for successful alignment. Report any-correct-anchor recovery and candidate burden alongside it; a low uniqueness score alone cannot prove a whole mapper would fail.

## 2. Scope and data

Retain **all 14 supplied genomes**: Wuhan-Hu-1 reference, three Alpha, three Beta, three Delta, two BA.1.1 Omicron sequences, RaTG13, and SARS-CoV-1 Tor2. The user explicitly confirmed both distant genomes as **core**. Use the accession/version list and sequence hashes in `evidence/dataset_inventory.csv`. Preserve the historical maps and outputs.

RaTG13 and SARS-CoV-1 test increasing genetic distance; they are neither SARS-CoV-2 variants nor a chronological lineage. The 11 SARS-CoV-2 genomes are a convenience cohort, not a representative population sample. Report individual accessions and lineage summaries without treating them as independent evolutionary replicates. The preliminary total-divergence percentages combine substitutions and gap bases and are not substitution probabilities.

**Proposed disjoint reference-locus split, fixed before final outcomes:** zero-based half-open Wuhan coordinates [0,10000) for BPE learning; [10000,15000) for parameter calibration; [15000,29903) for primary evaluation. This modest split reuses existing data and prevents learning merges or choosing parameters on the final evaluated loci. Because coronavirus regions differ in composition and function, conclusions are explicitly conditional on this split; do not claim genome-wide generalization from it. Save exact intervals and hashes in a manifest.

- Normalize U→T and uppercase without deleting positions. Treat non-ACGT characters as hard boundaries and exclude them from usable seeds; keep counts of excluded bases/queries. Current files contain none.
- Learn BPE only from training-region strings, separated at invalid boundaries; freeze the learned merge sequence. Do not learn from variants, calibration sequence, evaluation loci, or query fragments.
- Calibrate selectors on the reference calibration segment only. Parameter selection may inspect density, token lengths, and feasibility, not conservation, uniqueness, or final recovery outcomes.
- Build the frozen-method index on the **whole known reference**, so competing hits anywhere in that reference count. Access to a known mapping target is legitimate; it is distinct from BPE fitting or parameter tuning. Primary query loci remain held out from fitting/calibration.
- For real-genome fragments, use the saved/finalized alignment map to identify the query interval corresponding to reference evaluation loci. Define this interval using mapped coordinates before selecting any method's seeds. Include indels within it, exclude terminal/unmapped regions outside that interval, and publish all exclusions/denominators. Only fragments fully inside the predefined interval and with valid bases are eligible.
- Report whole-genome divergence for context and separately compute divergence in the evaluated interval. Do not silently apply a whole-genome rate to a different evaluated region.

Drop E. coli from the active plan because the revised midterm superseded it. **Defer chromosome 20**: it introduces data acquisition, repeats, runtime optimization, and a second biological scope without resolving the current ground-truth and fairness defects. Acknowledging the untested generalization to repetitive human DNA is preferable to a hurried, weak extra experiment. A repeat/homopolymer fixture belongs in correctness testing; it is not a substitute for a claimed human-genome result.

## 3. Fairness and calibration protocol

Use **forward-oriented strings for all methods** in the primary experiment (`canonical=False` for fixed-k methods). Genomes and simulated fragments have known orientation; orientation discovery is outside this small anchoring study. This avoids giving canonical fixed-k keys a different strand equivalence than strand-specific BPE. Test reverse-complement transformations separately as algorithm behavior. A later bidirectional extension must query both orientations consistently and retain orientation labels; it is not needed for the primary task.

Primary fixed-k length is k=21, retaining the midterm baseline while varying sampling parameters. Use the same integer hash ordering for minimizers and syncmers. BPE retains variable lengths as part of its method; equal density is not presented as length matching.

**Small calibration search:**

| Method | Proposed candidates | Selection constraint |
|---|---|---|
| Minimizers | k=21; integer w=2,…,32 | Select by measured calibration density only. |
| Open syncmers | k=21; s=3,…,20; t in the distinct set {0, floor((k−s)/2)} | Record zero-based t. Compare same-k settings; do not assume approximate theoretical density is attained. |
| BPE | Prefixes of 128, 512, and 2048 requested merges; min_count=2 | Learn once up to the maximum on training data; record actual learned rules and eliminate duplicate prefixes if training stops early. |

For each BPE configuration, find the nearest-density minimizer and syncmer by absolute relative density error. Break ties by a documented lexicographic parameter order, never by test performance. Accept a matched triple only if its largest/smallest achieved calibration densities differ by at most 10%. Choose at most **two well-separated achievable densities** (lowest and highest accepted; require at least 15% relative separation to call them separate budgets). If only one triple qualifies, use one and report the limitation. If none qualify, report the calibration failure and return to the group with the available density ranges; do not silently thin tokens or call unlike settings matched. No interpolation of outcome values to create fake observations.

This supports a modest parameter-sensitivity result without an exhaustive all-parameter performance sweep. Publish calibration and held-out reference/query densities separately; frozen settings can drift on distant genomes. Match reference index occurrence density, not a fictional equality of query workload. Report actual index bytes and candidate counts separately. Higher density is expected to affect the chance of any hit; it need not increase the survival *fraction*.

**Length control:** For every selected reference interval, separately measure exact content survival and successful reselection. This directly partitions unavoidable content loss from extra selection/segmentation loss. Stratify BPE survival and ambiguity by exact length (pool sparse tails only under a recorded rule). Under independent substitutions, compare content survival with the token-length-aware expectation `(1/N) sum_i (1−p)^l_i`; do not use `(1−p)^mean_length`, total real divergence, or this formula for indels.

At one matched budget, include one explicitly labeled short-k minimizer diagnostic: k is the nearest positive integer to the mean BPE token length on calibration data, frozen before outcomes; choose w from the same density-matching rule. This tests whether a simple short-seed baseline shows the same high-survival/low-specificity pattern. If no density match is achievable, report it separately as unmatched. It is not a fourth headline method or exact control for the entire BPE length distribution. Avoid claiming all differences are caused by selection alone.

## 4. Minimum experiments

### A. Correctness and metric contract — required before outcome generation

Preserve the group implementations. Extend coverage with small independent expected-output fixtures for minimizers and BPE, plus adapter/metric tests. Existing syncmer tests are reused rather than rewritten.

Required checks:

- Known minimizer windows and leftmost ties; complete/incomplete windows; no seed crossing ambiguity boundaries; k=1/32; invalid settings; full-tuple determinism.
- Direct open-syncmer enumeration, t indexing, canonical and forward semantics; unchanged k-mer/flanking mutation property. Existing tests largely cover this.
- BPE pair-frequency tie, overlapping pair merge (`AAAAA`), learned-rule ordering, repeated train/encode determinism, encode/decode coordinate round trip, invalid-character exclusion from seeds, stop-before-requested-merges behavior. Apply learned rules to a held-out small string.
- Zero mutation gives content survival 1 and eligible reference-selection preservation 1 on identical full inputs. Fragment retokenization can still differ at ends: test and report it, rather than requiring an invalid global identity assumption for clipped BPE/minimizer contexts.
- Substitution changes content at the known site; one insertion and one deletion have explicit ancestral coordinates; reject the `AAAA`→`AAA`, [0,2,3] false-positive example. A repeated string at an incorrect reference location is a negative control.
- True unique anchor, true ambiguous anchor, wrong-location-only hits, zero hits, no selected seeds, empty inputs, singleton gap list, and no callable reference selections. Undefined metric denominators must produce NA and counts, not division errors or silently favorable zeros.
- Reverse-complement keys and coordinates are tested under each declared mode, including tied minimizers; a failed invariance assumption must not be hidden by the word “canonical.”

**Exit criterion:** all relevant fixtures pass with expected scientific meanings, current legacy outputs remain reproducible under the legacy label, and any changed metric has a clear definition. Test count alone is not the criterion.

### B. Controlled mutations plus exact lookup — core answer with known truth

Sample 200 source fragments of length 150 from eligible held-out Wuhan loci for each of five fixed random seeds (2026120701–2026120705), with replacement and recorded starts. Pair every method on the identical sequences. Reuse the same source starts across mutation conditions within a replicate.

Use six conditions: unmutated; independent substitutions with p=0.005, 0.04, 0.20; insertion-only at event probability 0.01 per source interbase site; deletion-only at probability 0.01 per source base. Substitutions must choose a different nucleotide uniformly; insertions are one uniform A/C/G/T base. This small grid separates event types and spans low/high divergence without a full factorial study. Rates are an algorithmic stress model, not a fitted SARS-CoV-2 evolution or sequencing-error process. A 150-base *source* fragment can have a different query length after indels; report realized lengths and edit counts.

Save the query→source→reference coordinate map, using -1 for inserted bases and preserving deletions in the source→query map. Random-generation order is fixed and independent of method selection. Tokenize/select **each complete query fragment itself**; do not inherit seed boundaries from tokenizing its parent genome. This read-boundary effect is directly relevant to the downstream application.

The query code sees only query sequence and the frozen reference index. Simulator coordinates are available only to the scorer. Each exact query seed occurrence is looked up against every selected reference occurrence with the same forward string. No method-specific occurrence filtering, hidden hit caps, or truth-guided filtering. If resources require a cap, redesign prospectively and label censored cases; never silently discard difficult short tokens.

Primary outputs: informative-anchor recovery and candidate burden at each matched density. Secondary outputs: any-correct-anchor recovery, no-seed/no-hit fractions, content/selection survival decomposition, and BPE length-stratified ambiguity. This merges the useful parts of proposed Experiments C and E into one coherent experiment.

**Feasibility:** 6 conditions × 5 seeds × 200 fragments = 6,000 query instances, with paired methods. Run a small 20-fragment smoke test first for schema/correctness/runtime, excluded from final results. Cache reference indexes and merge models. If projected runtime is excessive, revise sample count before final outcomes; retain the reason and original plan. No GPU is required.

### C. Real coronavirus divergence — core biological relevance

Use all 13 non-reference genomes, including RaTG13 and SARS-CoV-1. Extract 150-base forward fragments at stride 75 within each eligible query interval defined in Section 2; include the terminal fitting start once if not already present. Apply the same frozen configurations, merge models, reference index, and hit scorer. These are deterministic fragments of real assemblies, not real sequencing reads; state this accurately. No extra sequencing-error simulation is necessary here.

Use complete-seed alignment correspondence, not start-only equality. Label outcomes **alignment-consistent anchor recovery**, not independently known biological mapping accuracy. Preserve the alignment-derived scoring limitation explicitly, particularly at 21% divergence. Recompute per-genome legacy metrics only as a historical comparison; do not splice them into held-out results.

Before final reporting, recover original aligned FASTA and MAFFT version/logs if available. Otherwise generate fresh alignments in an isolated output directory, recording actual MAFFT version, command, inputs, aligned FASTA, and map hashes, and retain historical maps. Validate equal alignment lengths, no double-gap columns, exact ungapped input recovery, coordinate ranges/inverses, and divergence arithmetic. The user must review substantive adapter changes first.

For both distant genomes, inspect representative indel/repeat neighborhoods and compare outcomes with a predeclared exclusion mask around internal gaps (for example ±32 reference bases) as a sensitivity analysis. Report denominators and excluded coverage for both views. This tests dependence on uncertain gap placement, not the truth of an alignment. If central conclusions depend on those neighborhoods or a newly generated alignment changes materially, resolve with an independent alignment comparison before claiming robustness. Keep real results descriptive if homology uncertainty cannot be resolved; the simulation remains the known-truth experiment.

Do not repeatedly realign merely to obtain a preferred result. Distinguish reusing validated maps, reconstructing missing provenance, and investigating a specific consequential discrepancy.

## 5. Metric definitions and denominators

All coordinates are zero-based; intervals are half-open. For method m on sequence X, S_m(X) is the set of valid selected **occurrences** `(p,l,x)`, not distinct token strings. Canonicalization is off in the primary study. L_X is the total number of callable ACGT bases in the declared evaluated region. Report total length and excluded length as well. Denominator zero means NA unless explicitly defined otherwise.

| Metric | Definition / interpretation |
|---|---|
| Occurrence density | `d_m(X)=|S_m(X)|/L_X`, seeds per callable base. For fixed k also report `|S|/sum_runs max(0,run_length−k+1)`. Distinct vocabulary size is a different count. |
| Token lengths | Occurrence-weighted length distribution, mean, median, and range; distinct-type length distribution, if used, is separately labeled. For a complete valid BPE partition, mean length equals L/N; this does not imply equal information content. |
| Spacing | Within each callable run, ordered start differences g_i; mean, population variance, CV=`sd(g)/mean(g)`, and maximum. Do not compute a gap across invalid boundaries. Empty/singleton sets have NA gap summaries. Gaps omit terminal coverage, so no-seed fragment fraction is also required. |
| No-seed / no-hit fragments | Number of eligible query fragments with zero selected seeds / all eligible fragments; separately zero index hits / all eligible fragments. Never drop them from recall denominators. |
| Start preservation | Among eligible baseline reference seed starts, fraction with a selected query start mapping to that base. Does not require equal string or length and is not exact seed survival. |
| Content survival | For each eligible baseline seed `(p,l,x)`, require a query interval `[q,q+l)` with every base mapping to `p,…,p+l−1` and forward content x, regardless of query selection. Fraction over all baseline seeds eligible before mutation. Deletion/indel interruption is a loss, not an exclusion after seeing the mutation. |
| Exact selected-seed survival | Same as content survival, additionally requiring that exact interval/string be selected in the query. Same baseline denominator. Conditional reselection=`exact-selected/content-surviving count`; NA when none survive. |
| BPE boundaries | If retained as a diagnostic, define boundaries on interbase coordinates, including exactly which terminal boundaries count. A preserved boundary requires an unbroken correspondence of its neighboring ancestral bases. Do not relabel start preservation or string equality as this metric. It is not needed as a headline output. |
| Full-reference occurrence frequency | `f_R(x)=sum_{v=0}^{|R|−|x|} 1[R[v:v+|x|]=x]`, including overlapping valid occurrences anywhere in the full reference. Counts do not depend on selected reference positions. |
| Selected-index frequency | `g_m,R(x)=number of selected reference occurrences keyed by x`. Distinct from f_R; a string unique in a sparse index may be repeated in the genome. |
| Reference seed uniqueness | `sum_{(p,l,x) in S_R} 1[f_R(x)=1]/|S_R|`, occurrence weighted. Query-seed uniqueness uses all query seed occurrences in its denominator and the same full-reference f_R; zero-occurrence seeds are not unique. |
| Exact seed hit | A pair `(q,v,l,x)` with selected query occurrence `(q,l,x)`, selected reference occurrence `(v,l,x)`, and equal string. Use strings or collision-verified keys. |
| Correct homologous hit | Exact hit plus `phi(q+j)=v+j` for every j in `[0,l)`. On simulation phi is known ancestry; on real genomes it is inferred alignment correspondence and must be labeled accordingly. |
| Informative homologous hit | Correct homologous hit and `f_R(x)=1`. This is stricter than uniqueness in a sampled index. |
| Any-correct-anchor recovery | Fraction of all eligible query fragments with at least one correct homologous hit, including failures/no-seed reads in the denominator. |
| Informative-anchor recovery (primary) | Fraction of all eligible query fragments with at least one informative homologous hit. This is a stringent single-anchor endpoint, not complete mapping accuracy. |
| Candidate burden (co-primary) | Per fragment: total exact occurrence-pair hits `H(Q)` and number of distinct reference seed-start positions among hits. Report mean, median, and 95th percentile over **all** eligible fragments, including zeros; many hits can indicate ambiguity, zero hits can indicate failure. |
| Candidate offsets, optional | Distinct `v−q` values implied by hits. With substitutions these can identify source-start candidates; with indels true seeds can yield several offsets. Do not call this count a number of valid gapped alignments or score exact-origin recovery without a defined mapping model. |
| Real divergence | `100(S+I+D)/(A+I+D)` over the stated alignment span, excluding terminal overhangs by fixed policy; additionally report substitution fraction `S/A` and gap-base counts. Neither is an inferred mutation event rate. |
| Index cost | Actual bytes of a declared, identical serialization of string keys and occurrence lists; report BPE merge-model bytes separately and combined. This is an implementation-specific storage measure. In-memory Python overhead/RSS is separate and must be measured if claimed. |
| Runtime | Wall time for learning, indexing, query selection, and lookup separately, with version/hardware/settings. Preliminary smoke timings are not comparative results. |

Baseline preservation on simulated fragments must use **the original source fragment's own representation** and its exact ancestry map, avoiding an unintended comparison to full-genome segmentation. Downstream lookup always uses the selected full-reference index. These are distinct experiments within the same harness: representation stability versus practical fragment-to-index compatibility. For full-genome paired real retention, define baseline seeds on the evaluated reference interval and keep a method-independent terminal-support mask; lost internal bases remain losses. Publish both denominator counts and covered genomic span.

No memory claim will be derived from density, no biological claim from a checksum, and no position-correctness claim from sequence equality alone.

## 6. Analysis and success criteria fixed before final results

- Report paired differences in recovery between methods on identical query instances at each accepted density. Identify the primary endpoints above before looking at final outcomes; do not select a winner using whichever statistic favors it.
- For simulation, aggregate each replicate's paired recovery and candidate metrics. Display all five replicate values and their range; if uncertainty intervals are desired, use a paired resampling procedure that preserves source-fragment/mutation grouping and state its target. Repeated/overlapping loci are not independent biological samples. Avoid a collection of significance tests with five seeds.
- For deterministic real fragments, show per-accession values and denominator counts; a pooled estimate weights longer eligible intervals more, so disclose weighting. Do not draw population-level confidence conclusions from two distant genomes or closely related isolates.
- Report density matching only if the calibration tolerance was satisfied; always show achieved evaluation density. Separate content survival from reselection. Compare BPE length strata and the optional short-k diagnostic without a causal claim that length explains every effect.
- A successful project need not show a winning method. Success means passing correctness checks; auditable truth/correspondence; a valid controlled comparison; traceable measured outcomes that answer whether higher retention translates to informative anchors; and a coherent account of limitations/negative results.
- If BPE wins both retention and informative-anchor recovery, report that. If every method saturates on close variants, the distant core genomes and controlled high-divergence conditions remain prespecified, not selected after the result. If high retention coexists with high ambiguity, quantify both rather than concluding failure from uniqueness alone.

## 7. Minimal implementation specification and outputs

These are proposed tasks, **not claims that commands/features already exist**. Preserve each member's selectors; add thin shared adapters and independent evaluators.

| Priority | Work package | Acceptance evidence |
|---|---|---|
| P0 | Group accepts question, scope, split, metrics, and fairness rules | Explicit review/disposition of this plan; distant cohort already approved. |
| P0 | Integrate working alphabet/cohort loader; fixtures and empty-case contracts; full-span scorer | Correctness outputs; unchanged original data/maps; old/current metric distinction. |
| P0 | Data/config manifest and isolated alignment output | Accessions, hashes, actual software versions, retained alignments, coordinate assertions, exclusions. |
| P1 | Frozen BPE model + calibration command | Training provenance, actual merge list/vocabulary, all candidate densities, selected configs/reasons. |
| P1 | Coordinate-aware simulator and fragment extractor | Query FASTA, source positions, event log, realized rates, per-base ancestry, fixed RNG seeds. |
| P1 | Exact selected-reference index and all-hit lookup | Correct/incorrect/ambiguous fixture results; string frequency and index-frequency separation. |
| P1 | Structured metric writer + programmatic figures | Per-query raw rows, numerator/denominator columns, summary aggregation and artifact-linked plots. |
| P2 | Targeted literature review and verified BibTeX | Complete metadata, read-scope/access notes, exact supported claims, prior benchmarking context. |
| P2 | Student-reviewed outline/draft and later independent reviews | Methods reflect executable code; no unsupported preliminary numerical claims; all eight required sections. |
| P2 | Clean environment reproduction/package/format audit | Cluster-compatible command sequence, code included, figures reproduced, page/font/margins checked, contributions confirmed. |

Suggested future CLI layout after review (does not exist yet):

```text
python3 experiment.py validate --config configs/final.json
python3 experiment.py calibrate --config configs/final.json
python3 experiment.py simulate --config configs/final.json
python3 experiment.py evaluate --config configs/final.json --cohort core
python3 figures.py --results results/final --output figures/final
```

All paths, seeds, parameters, and reference choices should be command-line/config options. Do not hard-code final paths into a notebook. No production test or experiment should overwrite historical artifacts. A `run_manifest.json` should record code/data/config/model hashes, versions, hardware, timestamps, seeds, commands, outputs, and failures. Build figure/table data only from saved CSV/JSON; retain raw counts and undefined/censored states.

Proposed result files: `calibration.csv`, `bpe_merges.json`, `query_manifest.csv`, `mutation_events.jsonl`, `query_coordinate_maps/`, `per_query_metrics.csv`, `seed_survival_by_length.csv`, `reference_metrics.csv`, `alignment_quality.csv`, and `run_manifest.json`. Every row should include method/config ID, accession or simulation replicate, condition, split, numerator, denominator, and eligible/excluded counts as relevant. Preserve full hit lists for fixtures and representative failures; full all-hit dumps are unnecessary if they are reconstructible and aggregate counts are verified.

Keep the final presentation compact: (1) calibration/cost table, (2) informative-anchor recovery versus divergence or mutation rate with candidate burden, (3) content/reselection/length explanation. Three meaningful outputs are preferable to six separate descriptive figure collections. Spatial-gap summaries support fragment coverage and need not be a headline figure.

## 8. Targeted reading before finalizing claims

Full Section 5 literature review is the next stage, after direction review. Initial authoritative checks already indicate:

- Edgar (2021), [PeerJ / full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7869670/), DOI 10.7717/peerj.10805: defines syncmer selection from the k-mer itself and explains vulnerability of minimizers to flanking changes. This supports a locality mechanism, not automatic superiority of this project's implementation or parameters.
- Shaw and Yu (2022), [Bioinformatics](https://doi.org/10.1093/bioinformatics/btab790): theoretical conservation analysis and an alignment application are directly relevant; full version-bound reading is needed before adopting a specific theorem or parameter recommendation.
- Lindsey et al. (2025), [published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12453675/), DOI 10.1093/bioinformatics/btaf456: tokenizer choice is evaluated in genomic language models, including controlled tokenizer comparisons. It motivates inspecting tokenization, but does not validate BPE seed lookup performance. Do not substitute its preprint for the cited final article without noting the version.
- Ashyralyyev et al. (2026), [LCPan](https://link.springer.com/article/10.1186/s13059-026-04088-w): the professor's suggested paper exists and compares locally consistent cores with sketching schemes, then evaluates variation-graph construction. Read it for local consistency and task-linked evaluation; implementing LCP is outside the minimum scope.
- The proposal/midterm reference “Asymptotically Optimal Minimizer Schemes” mixes up bibliographic details. The identified 2018 work is **Asymptotically optimal minimizers schemes**, by Guillaume Marçais, Dan F. DeBlasio, and Carl Kingsford, DOI 10.1093/bioinformatics/bty258, 34(13):i13–i22 ([bibliographic record](https://dblp.org/rec/journals/bioinformatics/MarcaisDK18)). Verify publisher metadata and exact theoretical claims in the next stage rather than copy the supplied incorrect author list.

Begin the full review with all nine midterm references and the professor's LCP citation. Add primary work on seed specificity/ambiguity and alignment seeding only where it changes a design choice. The streaming-BPE paper is not evidence that our naive tokenizer is efficient; minimap2 is not the same as our seed-only lookup. Search for existing cross-representation benchmarks before claiming rarity or novelty. Source access failures encountered during this stage are limitations, not clean reference-verification results.

## 9. Feasible schedule and stop point

| Date | Minimum objective | Scope to cut first if necessary |
|---|---|---|
| December 7 | Review this plan; freeze definitions/split; repair/test evaluation contracts; resolve data/alignments | Extra datasets, extensive k grids, complete mapper. |
| December 8 | Freeze calibration; run controlled and all-core real-fragment experiments; save raw outputs | Second density if scientifically unobtainable, optional short-k control if clearly labeled unavailable, extra performance microbenchmarks. |
| December 9 | Verify summaries/figures and claim-specific literature; build evidence-linked outline | Decorative plots or broad biological discussion. |
| December 10 | Human-reviewed draft; independent scientific/methodological/course/writing review; targeted corrections | Extra experiments without a specific unresolved scientific reason. |
| December 11 | Clean reproduction, contribution/attribution confirmation, seven-page/11-point/margin checks, package all code and PDF | No new research scope; allow time for reproducibility failures. |

This is a planning target, not a guarantee of completion or an assignment of work to named members. Ask members to confirm task ownership and their actual contributions; do not infer them from this schedule or fabricate approval. The final presentation has its separate December 15 deadline.

**Requested group review now:** approve or amend the task/question; the forward-orientation limitation; the training/calibration/test intervals; the two-density acceptance rule and length diagnostic; and the limited six-condition simulation plus all-core real-fragment experiment. After that review, implementation specifications can become code. No manuscript drafting or final experimental outcomes have been produced here.
