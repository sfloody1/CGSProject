# Executed metric definitions

These definitions describe the frozen primary code and the separately frozen exploratory diagnostic. All coordinates are zero-based; intervals are half-open. The approved question, conditions, seeds and exact split are in `results/final/protocol.json`. Let R be the forward reference string and S_m(X) the selected occurrences `(p,x)` of method m on the independently processed string X. Each occurrence includes its start and exact string; identical strings at different starts are distinct occurrences.

## Regions, density, lengths and index cost

An eligible occurrence's **whole interval** `[p,p+|x|)` lies in the processed region. Non-ACGT symbols break valid seeds; U is normalized to T without deleting positions. The supplied evaluation sequences have no ambiguous bases. For region X, density is `|S_m(X)| / C(X)`, where C is its callable ACGT-base count. Query density aggregated over queries is `sum |S_m(Q_i)| / sum C(Q_i)`. Region densities are computed by separately processing train `[0,10000)`, calibration `[10000,15000)`, held-out `[15000,29903)` and the full reference; they need not equal slices of a full-reference representation.

Clipping removes outside context: minimizers require complete windows of w k-mers (k+w−1 bases) within a valid run and use the leftmost minimum; syncmers evaluate only complete k-mers using internal s-mers and the leftmost minimum; BPE resegments the clipped input using the frozen merge order, without context from adjoining sequence. Thus fragment density can differ despite similar reference density. No method receives flanking sequence for query selection.

Mean seed length is occurrence-weighted, `sum |x| / |S_m(X)|`; length distributions count occurrences, not distinct vocabulary types. Empty representations have undefined mean length. The full index is `I_m(x)={r:(r,x) in S_m(R)}`. Index bytes are the length of sorted, compact UTF-8 JSON with a final newline, using the same string→position-list convention for every method. BPE merge-model bytes are reported separately. These are serialization costs, not RSS, RAM or a universal compressed-index bound.

Calibration acceptance is `max(d_BPE,d_min,d_sync)/min(...) <= 1.10`; at most two configurations must also meet the declared separation rule. Selection uses calibration density only. The same ratio on full-reference density is a drift check, not a second tuning step. The short-k diagnostic uses the calibration BPE mean length rounded half upward and the nearest-density w in 2..32, with smaller w breaking exact ties.

## Full-span correspondence and retention

Let phi(q) be the reference/ancestral coordinate for query base q, or −1 for an inserted/unmapped base. A whole seed `(q,x)` corresponds to reference start r only if `phi(q+j)=r+j` for **every** j in 0..|x|−1. Coordinate correspondence alone does not imply exact content; also require `Q[q:q+|x|]=R[r:r+|x|]`. This rejects the AAAA→AAA deletion case when equal strings bridge a deleted ancestral position.

Let B be eligible baseline seed occurrences. For each `(r,x)` in B:

- Content indicator c: the complete ancestral interval has a contiguous mapped query interval with the same forward string.
- Selected indicator z: c=1 and that exact query occurrence is selected in S_m(Q).
- Start indicator a: some selected query seed start maps to r, irrespective of its content or length. This is **start preservation**, not preservation of both token boundaries or exact sequence.

Content retention is `sum c / |B|`; selected retention is `sum z / |B|`; start-preservation fraction is `sum a / |B|`. Conditional reselection is `sum z / sum c`. An empty denominator is undefined (`None`/blank CSV), never silently zero. Length-stratified versions restrict B to occurrences of the specified length. All numerator/denominator counts are saved.

For simulation B is the original unmutated fragment's independently selected representation. For real genomes B is the held-out reference segment's representation, restricted to the common paired terminal support; query representation is produced on the corresponding clipped query interval. Internal deletions remain losses. In the gap-neighborhood view, exclude baseline seeds whose whole interval intersects the ±32-reference-base internal-gap mask. Content and selection retain the same eligible denominator in each view.

Under independent substitutions of each ancestral base with probability p, always changing its symbol, an ancestral length-l occurrence has exact-content probability `(1−p)^l`. For a variable-length baseline the expected content fraction is `sum_l n_l(1−p)^l / sum_l n_l`, not `(1−p)^(mean length)`. This is a direct probability calculation for content, not a formula for reselection, positional recovery or indels. Overlapping seeds are not independent trials.

## Lookup specificity and fragment endpoints

Full-reference occurrence frequency is `f_R(x)=sum_r 1[R[r:r+|x|]=x]`, including overlapping occurrences anywhere in R. Selected-index frequency is `f_I(x)=|I_m(x)|`. These differ: an occurrence can exist without being selected. A selected reference occurrence is individually unique when f_R(x)=1. The fraction of unique reference selected occurrences is `sum_(r,x in S_m(R)) 1[f_R(x)=1] / |S_m(R)|`. Frequency summaries are occurrence-weighted unless explicitly labeled vocabulary summaries.

Exact hits for query i are `H_i={(q,r,x):(q,x) in S_m(Q_i), r in I_m(x)}`. No truth coordinate enters this lookup. A hit is correct only when its whole interval passes phi and exact-content checks. A correct hit is informative when f_R(x)=1. Report:

| Endpoint | Per-query definition | Aggregate denominator |
|---|---|---|
| Any-correct-anchor recovery | 1 if any correct hit exists, else 0 | All eligible queries N |
| Informative-anchor recovery | 1 if any correct hit with f_R(x)=1 exists | All eligible queries N |
| No-seed fraction | 1 if S_m(Q_i) is empty | All eligible queries N |
| No-hit fraction | 1 if H_i is empty | All eligible queries N; includes no-seed queries |
| Exact hit-pair burden | card(H_i) | Mean/median/p95 over all N queries, including zero |
| Distinct reference seed positions | Number of distinct r in H_i | Mean/median/p95 over all N queries, including zero |
| Length-specific correct-anchor recovery | 1 if any correct hit of length l exists | All N queries, including those with no length-l seed |

These distinct reference seed positions are not fragment start offsets. The primary lookup does not rank candidate fragment locations. No-hit is not equivalent to incorrect mapping. Low single-seed uniqueness is not complete alignment failure. For BPE in this train/index arrangement, a learned token's training occurrence plus a correct held-out occurrence makes globally unique correct anchors structurally impossible.

## Exploratory source-offset consensus

Apply only to the saved unmutated/substitution queries. For each h=(q,r,x) in H_i, propose d=r−q. Let `V_i(d)=|{(q,|x|,x): (q,q+d,x) in H_i}|`, deduplicating the same query occurrence at the same offset. Keep negative and other whole-fragment-out-of-bounds offsets generated by exact seeds; no truth-based candidate pruning. Let T_i be all offsets attaining the maximum **positive** V. For no hits, T_i is empty. Truth t_i is the known source-fragment start and is supplied only after voting/ranking.

| Endpoint | Per-query definition |
|---|---|
| Unique top-1 correct recovery | 1[T_i={t_i}] |
| Top-score inclusion | 1[t_i in T_i] |
| Incorrect unique top-1 | 1[card(T_i)=1 and t_i not in T_i] |
| Tied top-score fraction | 1[card(T_i)>=2], whether or not truth is tied |
| No-hit fraction | 1[T_i is empty] |
| Distinct candidate offsets | Number of d with V_i(d)>0 |
| Correct-offset support | V_i(t_i), zero if absent |
| Strongest incorrect support | max over d!=t_i of V_i(d), zero if no incorrect candidate |
| Exact hit burden | card(H_i), unchanged from the primary lookup |

Every fraction uses all 200 queries per replicate/condition/configuration. Unique-correct + incorrect-unique + tied + no-hit equals one per query. A unique one-vote maximum qualifies; no unrequested threshold is introduced. Raw vote magnitudes are not comparable independent evidence across methods because seed density, overlap and length differ. This post hoc endpoint does not replace the primary uniqueness metric or test indel-aware alignment.

## Divergence, sensitivity and uncertainty

Real-genome divergence is `(S+I+D)/(A+I+D)` between paired terminal support, where A is nongap aligned pairs, S their mismatches, I inserted bases and D deleted bases. Terminal overhangs are excluded. Whole-genome and evaluated-region values are separate; neither is the simulator's substitution-event probability.

For a deletion reference span `[a,b)`, mask `[a−32,b+32)` clipped to paired terminal support; insertions use a=b at their reference boundary. The real fragment sensitivity view excludes an entire fragment if any mapped base intersects the mask or any inserted base is present. Publish its smaller N; it is not an independent biological sample.

Simulation reports preserve the five paired replicates and all mutation conditions. Within a replicate, retention pools seed counts; query recovery uses all query counts. Plot means and replicate minima/maxima are descriptive, not confidence intervals. Identical paired queries support descriptive method differences. Real accessions and overlapping fragments are descriptive observations, not independent evolutionary replicates. No significance, clinical specificity or complete alignment-accuracy claim is made.
