# Reproduce the analysis

Run every command below from this directory. Its internal filenames and paths deliberately preserve the frozen experiment layout. Python3.11+ is required by the pinned dependencies; the original run used Python3.14.0, NumPy2.4.4 and Matplotlib3.10.8 on macOS. No GPU or minimap2 executable is needed. Supplied maps avoid needing MAFFT for ordinary reproduction.

## Setup and tests

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B -m unittest -v
```

## Primary experiments

```bash
.venv/bin/python -B research/calibrate_existing.py --output results/repro_calibration
.venv/bin/python -B experiment.py freeze --calibration results/repro_calibration --output results/repro_run
.venv/bin/python -B experiment.py smoke --output results/repro_run
.venv/bin/python -B experiment.py simulate --output results/repro_run
.venv/bin/python -B experiment.py real --output results/repro_run
.venv/bin/python figures.py --results results/repro_run --output figures/repro_run
```

## Post hoc offset consensus

```bash
.venv/bin/python -B exploratory_offsets.py freeze --output results/offset_repro
.venv/bin/python -B exploratory_offsets.py run --output results/offset_repro
.venv/bin/python -B exploratory_offsets.py plot --output results/offset_repro
```

These commands reuse the bundled primary inputs. To use a new primary run, add `--primary results/repro_run` to each offset command. Always choose fresh output directories; do not overwrite `results/final`, `results/calibration` or `results/exploratory_offsets`. Frozen outputs include failed calibration choices, raw counts, queries, ancestry, model/index files and execution receipts.

Git provenance is optional; file hashes are mandatory. An enclosing repository whose root differs from this directory is intentionally not recorded as the experiment's checkout. Original exploratory receipts contain an original-machine path and the original script hash; `legacy/exploratory_offsets_original.py` preserves those exact source bytes. Do not modify those receipts or resume them as a new run. The current script changes only optional freeze provenance; scoring and outcome-generation functions are unchanged.

## File map

- `bpe.py`, `minimizer.py`, `syncmer.py`: representation implementations.
- `experiment_core.py`, `experiment.py`: primary scoring and CLI.
- `exploratory_offsets.py`: separate substitution-only diagnostic.
- `figures.py`: figures and source summaries from measured outputs.
- `test_*.py`:100 correctness/provenance fixtures.
- `covid_genomes/`, `accessions.txt`: all14 core genomes and NCBI metadata.
- `maps/`: historical maps needed by regression fixtures.
- `research/evidence/alignment_preflight/regenerated/`: validated maps and input/aligned FASTA pairs; exact original paths retained for frozen inputs.
- `results/`: calibration, primary and exploratory frozen evidence.
- `figures/final/`: generated figures and source CSVs.
- `research/`: calibration code, protocol, metrics and necessary provenance/fixtures.
- `evaluate.py`, `legacy/`: corrected historical diagnostic and original implementations, not the final experiment.

Both RaTG13 and SARS-CoV-1 remain core genomes. Real correspondence is MAFFT-derived; the original monitor failed and the child exit status is unknown despite validated alignments. See `research/alignment_provenance.md`. The full reference-contained BPE training makes individually unique correct held-out tokens structurally unavailable; offset consensus does not establish complete mapping accuracy. See [metrics](../docs/metrics.md) and [results](../docs/results.md).

The hash implementation credits [minimap2](https://github.com/lh3/minimap2/blob/master/sketch.c). MAFFT is cited in the paper, with version/license/provenance included. NCBI accession/download metadata remains with the FASTA. Substantial AI assistance is documented in [docs/ai_usage.md](../docs/ai_usage.md) and retained source headers.
