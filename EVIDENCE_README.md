# Evidence for the shared Overleaf manuscript

This is an additive snapshot for team review. It contains no manuscript draft or manuscript PDF. It does contain generated figure PDFs, a bibliography, code, data, frozen results and accurate provenance. Keep the existing repository-root scripts/results intact while comparing the two analysis designs.

## Start here

1. Read [interpretation and boundaries](docs/interpretation.md), [measured results](docs/results.md), and [metric definitions](docs/metrics.md).
2. Inspect [configurations](analysis/figures/final/table01_configurations.md), [primary protocol](analysis/results/final/protocol.json), and [post hoc protocol](analysis/results/exploratory_offsets/protocol.json).
3. Follow [setup and reproduction](analysis/README.md) from the `analysis/` directory. Ordinary reproduction uses the supplied alignments; a new MAFFT installation is unnecessary. Use fresh output directories.
4. Figures and their source data are in `analysis/figures/final/` and `analysis/results/exploratory_offsets/`. Existing result directories are immutable historical outputs.
5. [Claim-to-evidence pointers](docs/claim_evidence.md) and [verified bibliography](docs/references.bib) support collaborative writing. Final author roles remain [provisional](docs/contributions.md); [AI assistance](docs/ai_usage.md) and external-code credits must stay accurate.

## How this relates to the shared repository

The inspected shared baseline is `a9685cbe3d8db2cd22047d6dadf4fdea9f801555` (seed mapping analysis), following `571d451` (matched density comparison + plots). Its root `results/` describes a separate whole-reference exploratory design. This package's `analysis/results/` describes the frozen split-based study. Do not pool them or substitute their parameters, orientation conventions, uniqueness definitions or calibration rules for one another. See [integration notes](docs/integration_notes.md).

Paths inside historical protocols and receipts use the original experiment root, now `analysis/`. Some historical logs name the original machine path; preserve them as records and use fresh freezes for reproduction. Original review workspaces are not all included, and their past verdicts do not certify the current Overleaf text. The package manifest verifies identity and completeness of this snapshot, not authorship or institutional approval.

The new shared seed map is a spatial conservation visualization. Its source and saved image have been inspected; see [bounded review](docs/seed_map_review.md) and its isolated deletion fixture. It has not been rerun or cleared as a matched-density or mapping-failure result. The original code/image stay in the existing shared repository; frozen experiment files here remain unchanged.

This ZIP is intended to add `analysis/`, `docs/`, `EVIDENCE_README.md` and `EVIDENCE_MANIFEST.json` to a clean branch based on the team's repository. It does not replace the root README, scripts, results, or .gitignore. Check for path collisions before extraction into a newer checkout.

The existing shared .gitignore excludes directories named alignments. When staging this package, explicitly include the validated files with `git add -f analysis/research/evidence/alignment_preflight/regenerated/alignments`.
