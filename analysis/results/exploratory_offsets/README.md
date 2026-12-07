# Exploratory offset voting

This is a separately approved, post-hoc diagnostic prompted by the primary finding that no BPE dictionary seed is individually unique under the training/full-reference design. It asks whether several nonunique exact seeds can jointly support the correct source location. Its prospective supplement configuration and code hashes were saved before its own outcomes in `protocol.json`; no primary configuration, query, index, model, or result was changed.

## Reproduction

Run from the project root after the virtual-environment setup in the root README.

```sh
.venv/bin/python -B -m unittest test_offsets -v
.venv/bin/python -B exploratory_offsets.py freeze --output results/exploratory_offsets_reproduction
.venv/bin/python -B exploratory_offsets.py run --output results/exploratory_offsets_reproduction
MPLCONFIGDIR=/tmp/cgs-mpl .venv/bin/python -B exploratory_offsets.py plot --output results/exploratory_offsets_reproduction
```

The output directory must be new for the freeze stage. The run rejects existing result files and checks all primary input hashes before and after evaluation. The original invocation used the default output `results/exploratory_offsets`. The original independent validation scripts and receipts are retained locally in `archive/working_history/research/evidence/exploratory_review/`, outside the minimal share package.

Review-driven portability repair: new freezes permit unavailable Git metadata in
extracted archives while retaining all source/input hashes. The exact original
script is archived at `legacy/exploratory_offsets_original.py`.
Historical protocols, outcomes and receipts still bind that original script;
they have not been rewritten to claim execution of the revised version.

## Fixed design and endpoints

The analysis reuses all 4,000 primary identity/substitution queries (four conditions × five replicates × 200 queries), each evaluated with all four frozen configurations. Insertions, deletions, and real genomes are excluded because one constant offset does not describe their complete correspondence. No seed parameter, density target, learned merge, query, or probability is retuned.

For each observed exact seed pair with query start q and reference start r, the candidate offset is d=r−q. Its score is the number of distinct query occurrences `(q,length,text)` supporting d. Duplicate hit rows cannot increase its score; repeated strings at different query starts remain distinct observations. All observed offsets are retained, including negative offsets and offsets whose implied whole fragment would cross a reference boundary. No maximum-hit cap, uniqueness filter, coordinate pruning, or minimum-vote threshold is applied.

All positive-score maxima form the top set. The true source start enters only the final score comparison, never lookup, voting, candidate ranking, or tie handling. A single positive vote can therefore be a unique maximum. The endpoints are:

- **Unique correct:** truth is the sole maximum.
- **Correct among top:** truth belongs to the entire maximum-score set, including ties.
- **Tied:** at least two offsets share the maximum positive score, whether or not truth is among them.
- **Incorrect unique:** exactly one maximum exists and differs from truth.
- **No hit:** no candidate offsets exist; this is never classified as a tie.

Unique correct + incorrect unique + tied + no hit equals one for every query. Every eligible query enters every endpoint denominator, including no-seed and no-hit cases. Burden is reported separately as exact occurrence pairs, distinct reference seed positions, and distinct candidate offsets. Correct-offset support and strongest incorrect-offset support are also retained.

## Saved evidence

`per_query.csv` records all 16,000 query/configuration outcomes and counts. `per_replicate.csv` pools the 200-query denominator within each replicate/condition/configuration and retains exact endpoint numerators, burdens, medians, and 95th percentiles. Percentiles use linear interpolation. `receipt.json` binds these files and the prospective supplement protocol. Five replicate means and min–max ranges are descriptive computational variation, not biological confidence intervals.

Figure S1 and Table S1 are generated directly from the saved replicate CSV. `figure_s1_source.csv` is a byte-identical copy of that source; `figure_manifest.json` records source, script, and rendered-file hashes. Independent test and full-output audit receipts remain separate from production receipts.

## Interpretation limits

This diagnostic measures correct candidate-offset recovery in known-ancestry, forward-oriented, substitution-only fragments from one reference. It has no negative-query set, no indel-aware chaining, no alignment extension, no calibrated confidence score, and no runtime or peak-memory benchmark. Success does not establish production mapping accuracy. Its motivation was observed after the primary outcomes; it must remain labeled exploratory. It can show that lack of a unique single seed is insufficient to conclude failure of multi-seed location recovery.

AI assistance: Codex authored the diagnostic, plotting, and documentation; a separately tasked agent authored independent fixtures and validation scripts. This disclosure does not certify course-policy compliance or independent human review.

## Measured findings

At 20% substitutions, BPE recovers the correct sole maximum for 998/1,000 queries, has one tie containing truth, and has one incorrect sole maximum. Thus top-set inclusion is 999/1,000. The short-k minimizer recovers the correct sole maximum for 999/1,000, with one tie containing truth and no incorrect sole maximum. For both short representations, every query in the identity, 0.5%, and 4% substitution conditions has a unique correct maximum. Exact per-replicate counts and ranges are in Table S1.

The 21-mer minimizer and syncmer recover unique correct offsets for 157/1,000 and 172/1,000 queries at 20% substitutions; the remaining queries have no hits. Their unique-offset recovery therefore equals the primary any-correct-anchor endpoint in that condition. Neither long-seed method has an incorrect unique maximum in these samples; the absence of negative queries limits interpretation of this observation.

At 20% substitutions, BPE has mean 7,304.877 distinct candidate offsets per query, mean 16.805 votes for truth, and mean 4.692 votes for the strongest incorrect offset. The corresponding short-k values are 13,094.158, 18.927, and 6.372. These support a narrower conclusion than single-anchor uniqueness: many short, individually nonunique seeds can jointly identify a true substitution-only source offset, while generating thousands of candidate offsets. There is no evidence here that low individual uniqueness implies complete alignment failure, and the experiment does not establish behavior on indels or unrelated sequences.

The exploratory run finished without a primary lookup mismatch across all 16,000 query/configuration rows and rechecked every frozen input hash. Production receipt and figure generation succeeded; independently authored validation receipts in `research/evidence/exploratory_review` determine the independent validation status at their exact source versions.
