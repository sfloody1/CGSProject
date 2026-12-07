# Legacy evaluator snapshot

Run from the repository root: `python3 legacy/evaluate.py`.

This preserves the working evaluator and its imports immediately before the bounded December 7 scorer repairs. It is distinct from the committed Git HEAD version, which had an alphabet-integration defect. Exact identities are in manifest.json. Inputs remain the original repository FASTA and maps.

The legacy settings train BPE on the full reference, use canonical fixed-k strings alongside forward BPE, and validate only a seed's start coordinate. The 25 known span discrepancies remain intentionally reproducible here. Do not use these outputs as the approved held-out experiment. Historical outputs remain in research/evidence/evaluate_restored_cohort.txt and reproduced_legacy_metrics.csv.

Snapshot and this explanatory README were prepared with Codex assistance; algorithm files are preserved byte-for-byte from the prior working tree. Their original human/AI authorship still requires group confirmation.
