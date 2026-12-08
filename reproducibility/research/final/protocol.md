# Final group study: prospective protocol

Version1 supplies the research direction: representation density/spacing, conservation, specificity and spatial patterns on naturally divergent coronavirus genomes. Version2 supplies exact whole-span correctness and independent fragment/offset evaluation. Historical results are retained separately and never pooled with recomputed forward results. The stopped broader study supplies tested numerical utilities only; its Ecoli/training/query outcomes are excluded.

## Common representation and calibration

Use the existing18genomes and verified17pairwise MAFFT7.525 mappings. Wuhan-Hu-1 NC_045512.2 is the complete indexed reference. Uppercase DNA,U→T; no coordinate deletion; invalid bases are hard boundaries. Primary comparison uses forward strings for every method, avoiding mixtures of canonical keys with BPE's forward tokens. Preserve original minimizer/open-syncmer algorithms; closed syncmer is the group's union of the same leftmost-minimum rule at offsets0 andk−s.

BPE trains on the entire reference using original adjacent-pair counts, lexical ties, min_count2 and nonoverlapping leftmost merging. Original requests1024/2048/4096 saturate at950 rules; use that actual frozen model. T/U substitution preserves alphabetical order and merge rules, to be verified against the original RNA implementation. This is reference-adapted training, not independent vocabulary generalization. The min_count2 rule forces each learned string to have at least two full-reference occurrences; selected-index uniqueness can nevertheless be nonzero. The four base strings also repeat in this reference.

Preserve nominal density targets.21,.18,.10, but recompute for forward orientation. For.21 include BPE,minimizers k5/7/9/11/21,open21 andclosed21. For lower targets retain the three fixed21methods as representation-level sensitivity. Search minimizerw2..32,open s5..20 witht=floor((21−s)/2),closed s2..18. Select parameters by full-reference density only, before any new mutated-query outcomes. Use BPE's achieved density as.21objective. A qualifying group must put each method within10%of the nominal target and have max/min density≤1.10. If independent nearest choices fail, search all achievable density intervals and minimize summed absolute log deviations subject to those same bounds. This prospective calibration refinement uses density only and never relaxes tolerances. Preserve failed nearest choices and any still-unmatched budget.

Report selected occurrences/callablebase, distinct strings, occurrence-weighted lengths and start gaps, gapCV/max, full-reference fR and selected-index fI, occurrence-weighted uniqueness, deterministic binary index bytes and separate BPE model bytes. Density is not storage,query density or workload. Spacing guarantees apply only under their stated forward,valid-run,tie assumptions.

## Natural-genome analysis

For each genome/configuration, compare independently represented complete sequences. Primary baseline seeds lie wholly within the common aligned reference support; retain all-reference view separately so terminal incompleteness is not hidden. Exact content requires a whole contiguous homologous interval with identical bases; selected survival additionally requires identical interval selection. Selected survival cannot exceed content survival. Conditional reselection has surviving content as denominator. Real correspondence is alignment-derived, not biological ground truth. Report divergence(S+I+D)/(A+I+D) over paired terminal support and explicit counts.

A sensitivity excludes entire baseline seeds intersecting ±32-base neighborhoods of internal indels, with changed denominators. Map source records use identical configuration manifests, whole-seed status and500-base reference-start bins with exact numerator/denominator counts; no-seed bins undefined. Include a compact Omicron/RaTG13 map only as explanatory spatial evidence; no clinical claims, mutation-clustering causal inference or fragment recovery inferred from seed gaps.

## Prospective fragment experiment

Primary150bp and supplementary50/250bp, independent source families sampled uniformly with replacement from all complete250-base reference starts. Source positions do not depend on methods. Each family draws250 uniforms and250 alternate bases; probabilities0,.005,.04,.10,.20 use nested masks and fixed alternate bases. Shorter fragments are same-start prefixes of the same ancestral and mutated250bpinterval, then independently represented. This intentionally samples the same starts across lengths, not all possible50bpstarts uniformly. Reference-adapted design permits sources inside training reference; no claim of locus-held-out vocabulary generalization.

Target1,000families; finalize after calibration-only pilot. Save exact source sequence/start, uniforms, alternate bases, percondition mutation events/query sequences and seeds. No final outcome may tune representation parameters or sample size. Fresh seeds differ from historical V2 and stoppedbroader study.

For every exact selected-index hit(q,r,x), vote for d=r−q; count each distinct query occurrence once peroffset. Rank only complete feasible placements0≤d≤N−L. Retain raw implied offsets for workload. Ranking is truth-blind; use source start only afterward. Five exclusive outcomes:unique correct,tie includescorrect,tie excludescorrect,uniqueincorrect,no feasiblepositive. Decompose last into noselectedseeds,no rawhits,onlyinfeasible. Every eligiblequery remains in denominator. Report top inclusion,supports,margin,anycorrect/fullreferenceunique anchor,fullspan coverage whereavailable.

Workload: all exact occurrence pairs,distinctreference seedpositions,raw offsets,feasible offsets,unconditional mean/median/p95. Never discard frequent seeds orcap hits. Counts are not measuredruntime. Offset voting is ungapped source localization,not chaining or fullalignment. No offset scoring on indels or realgenomes.

Independent-substitution content expectation uses full baseline lengthdistribution:sum_l n_l(1−p)^l/sum_l n_l. Keep exact content,selected survival and conditional reselection separate. Do not apply this expectation to natural indel-inclusive divergence.

## Statistical plan

Family is paired unit withinreference; each method/length/rate cell has one observation perfamily. Wilson95% individual recovery intervals. Paired differences use discordant counts and conservative Bonferroni exact Clopper–Pearson bounds:97.5%two-sided intervals for each discordant probability imply≥95%coverage for their difference, including zero discordances. Whole-family1,000 bootstrap draws,seed771934, for paired workload differences/ratios and meanworkload uncertainty. Median/p95 as descriptive tail values. Report all prespecified configurations, no equivalence/superiority claims based on similarpoint estimates. Naturalgenomes and overlappingevidence are not independent evolutionaryreplicates. Inference conditional on this reference andmutationmodel.

## Validation and exclusions

Reuse100historical tests. Test newclosed-forward scalaroracles, canonicalcounterexamples, ambiguousboundaries, fullspanindels, JSONmodel roundtrip, truthisolation, exactoptimized offsetoracle, allfailurecategories, fR/fI, independentfragment boundaries, mapaggregation and statisticalzero-discordance handling. No finaloutcomes whilecriticaltests fail. Ecoli,externaltraining research,fullaligners andclinical interpretation are out of scope.

## Pilot decision and frozen execution scope

The five-family calibration-only pilot tested all eight primary configurations at lengths50/150/250 and20%substitutions. Mean perquery times ranged0.0010–0.0033seconds. Retain1,000families and both supplementarylengths. Total15,000distinct queries and120,000method-query evaluations. No final outcomes informed this choice. Newfamilyseed9412073101; pilotseed824701. The near.21joint match achievesmax/min1.061743, near.18fixed21match1.085915; near.10group fails1.10at1.122701and remains explicitly unmatched. Freezeactualconfigs; do notretune.
