# Alignment provenance and regenerated-map audit

## Material Passport

- Origin Skill: ARS-Codex `experiment-agent` (adapter `3.24.5+codex.1`).
- Origin Mode: `run`, with mechanical saved-output validation.
- Origin Date: 2026-12-07.
- Verification Status: **UNVERIFIED for the complete native process-monitoring contract; alignment artifact validation PASS**.
- Version Label: `alignment_provenance_v1`.
- Scope: reconstruction of missing alignment provenance using the group's existing script, not a new alignment method or independently known evolutionary truth.

## Recovery and tools

No original aligned FASTA files or MAFFT version logs were recoverable from the checkout, reachable Git objects, or `alignments/` history. The original `alignments/` directory is ignored and absent. This bounded search is recorded in [recovery_search.json](evidence/alignment_preflight/recovery_search.json); it does not establish that no group member has an external copy.

The [official MAFFT source page](https://mafft.ddbj.nig.ac.jp/alignment/software/source.html) supplied `mafft-7.525-without-extensions-src.tgz`. The homepage advertises 7.526; the Mac portable 7.526 package was labeled alpha. The stable 7.525 source package was selected prospectively, without examining regenerated conservation outcomes. No RNA structural-alignment extensions or additional frameworks were installed.

| Component | Observed version / state |
|---|---|
| Python | 3.14.0, `/opt/homebrew/opt/python@3.14/bin/python3.14` |
| NumPy | 2.4.4 |
| Matplotlib | 3.10.8; no figures generated in this subtask |
| Git | 2.48.1 |
| MAFFT | `v7.525 (2024/Mar/13)`, compiled native arm64; `/tmp/cgs-mafft-7.525/bin/mafft` |
| Compiler | Apple clang 17.0.0; exact output in dependency receipt |
| Platform | macOS 26.7.3, arm64 |
| Minimap2 | Executable absent; unnecessary for this seed-only study. [Official source README](https://github.com/lh3/minimap2/blob/master/README.md) fetched and saved; no minimap2 alignment was run. |

Source SHA-256: `edb34ae9b26d6b55328c18fa060ed741bca8cd599c2f4f8fad0e0871c8082265`. [Dependency provenance](evidence/alignment_preflight/dependency_provenance.json) records the exact download/build/install commands, compiler, runtime hashes, and the initial sandbox DNS failure followed by an approved network retry. Build and installation exited 0. The MAFFT license and build/install logs are retained. Installation changed only `/tmp`, not global software or group source files.

A disposable deletion fixture (`ACGTTGCA` versus `ACGTGCA`) passed executable, output-format, ungapped-identity, equal-length, and one-gap checks. See [smoke_receipt.json](evidence/alignment_preflight/smoke_receipt.json). This is a runtime preflight, not a validation of biological homology.

## Execution and preserved failure

The mechanical [wrapper](evidence/alignment_preflight/run_alignment_reproduction.py) copied the unchanged `align_to_reference.py`, shared loader, accession list, and FASTA into `research/evidence/alignment_preflight/regenerated/`, then executed:

```text
python3 -B -u align_to_reference.py
```

with `/tmp/cgs-mafft-7.525/bin` prepended to PATH. The unchanged script ran the same pairwise command for each of the 13 non-reference accessions:

```text
mafft --auto --preservecase --quiet alignments/<accession>.pair.fasta
```

All exact argument lists, input/code hashes, output hashes, and working directory are in [alignment_run_receipt.json](evidence/alignment_preflight/alignment_run_receipt.json). All 26 pair/aligned FASTAs and all 13 map archives are retained in the regenerated directory. The root historical `maps/` and `divergence.tsv` were not overwritten.

**Monitoring limitation:** the first wrapper exited 1 because the sandbox denied its `ps` resource probe after the child alignment script had started. The child continued and produced all 13 aligned FASTAs, all 13 map archives, the complete divergence table, and the final stdout table. Its exit status was not recoverable and is recorded as null, not 0. The failed wrapper source is preserved as `run_alignment_reproduction.failed_ps.py`. The wrapper was repaired to treat unavailable RSS as an explicit advisory; it was **not rerun**. The original child run therefore lacks a complete native process-alive/timeout monitoring receipt. No alignment was repeated to improve an outcome.

The default native confirmation wording was not used to reopen already authorized alignment regeneration. This follows the active user's explicit execution approval and the Codex adapter's existing-authorization rule. The native workflow and code-runner role, stall-detection protocol, reproducibility protocol, and output templates were actually loaded. No cross-model review, full statistical validate workflow, or complete native monitoring PASS is claimed.

## Validation and comparison

The independent column-level [validation helper](evidence/alignment_preflight/validate_alignments.py) checks:

- Exactly the expected two records; equal aligned lengths; A/C/G/T/gap alphabet; no double-gap columns.
- Removing gaps recovers both exact input sequences.
- Map dimensions, values, strict monotonicity and mutual inverses.
- Every paired alignment column equals the corresponding map entries; every gap yields the appropriate unmapped entry.
- Independently recomputed substitutions and internal gap-base counts agree with the generated divergence table.
- Every new map element and archive byte agrees with the corresponding historical artifact.

**Results: all 13 alignments passed these checks. All 13 regenerated NPZ archives are byte-for-byte identical to the historical archives. Every divergence-table row is identical.** See [alignment_quality.csv](evidence/alignment_preflight/alignment_quality.csv) and [alignment_validation.json](evidence/alignment_preflight/alignment_validation.json).

| Genome | Substitutions | Inserted bases | Deleted bases | Divergence (%) | Map changes |
|---|---:|---:|---:|---:|---:|
| RaTG13, MN996532.2 | 1,135 | 0 | 20 | 3.8661087866108788 | 0 |
| SARS-CoV-1 Tor2, NC_004718.3 | 5,941 | 113 | 256 | 21.028426700436565 | 0 |

Here `divergence = 100 × (S + I + D)/(A + I + D)`, where A is the count of nongap aligned pairs, S mismatches among those pairs, and I/D the internally inserted/deleted bases between the first and last nongap pair. Terminal overhangs are excluded. `S/A` is reported separately in the CSV. These quantities are neither inferred mutation-event probabilities nor independent ancestral truth.

Because all map bytes and genomic sequences are unchanged, replacing historical maps with these regenerated maps leaves deterministic legacy conservation calculations unchanged. This conclusion follows exact input identity, not a second conservation benchmark. The earlier 25 start-only discrepancies remain a scoring defect; regenerated maps do not fix them.

## Indel-neighborhood sensitivity inputs

[internal_gap_blocks.csv](evidence/alignment_preflight/internal_gap_blocks.csv) records all 91 internal gap blocks across the cohort. Coordinates are zero-based, half-open. For a deletion spanning reference `[a,b)`, the proposed ±32-base exclusion is `[max(0,a−32), min(L,b+32))`; an insertion has `a=b`. Overlapping exclusions are unioned. Terminal gaps do not generate internal-gap masks.

| Genome | Internal gap blocks | Reference bases excluded | Excluded within `[15000,29903)` |
|---|---:|---:|---:|
| RaTG13 | 5 | 340 | 273 |
| SARS-CoV-1 | 47 | 2,156 | 1,468 |

These are mask-coverage counts only, not sensitivity outcomes. The final experiment must score whole-seed intervals and report retained denominators under its frozen rule. [distant_gap_neighborhoods.json](evidence/alignment_preflight/distant_gap_neighborhoods.json) preserves 52 local sequence excerpts for inspecting all distant-genome gap blocks. An identical inferred alignment does not eliminate repeat-related placement uncertainty or establish biological correctness. No independent aligner was required by a consequential regenerated/historical discrepancy, because none occurred.

## Reproduction and handoff

To revalidate the saved artifacts from the repository root:

```bash
python3 -B research/evidence/alignment_preflight/validate_alignments.py
```

To regenerate in a fresh output tree, first install the pinned MAFFT source using the exact dependency-receipt commands, then run the wrapper. It deliberately refuses to overwrite an existing `regenerated/` directory. A fresh checkout/extraction must preserve the raw alignments even though the root `.gitignore` pattern hides directories named `alignments`; submission packaging must include them explicitly.

AI assistance in this subtask comprised public tool-source lookup, dependency installation, a mechanical wrapper around unchanged group code, saved-output validation and provenance documentation. The group must disclose this assistance. The recovered syllabus policy is recorded by the coordinating agent; this file does not certify course-policy compliance.
