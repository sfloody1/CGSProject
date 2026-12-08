# Reproduce the computational study

Start in the repository root. Python 3.14, NumPy 2.4.4, SciPy 1.17.1 and Matplotlib 3.10.8 were used for the recorded local study. Install MAFFT 7.525 only if regenerating alignments. No GPU is needed.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

## Correctness tests

```sh
cd reproducibility
../.venv/bin/python -m unittest discover -s final_study -p 'test_*.py' -v
(cd seed_algorithms && ../../.venv/bin/python -B -m unittest -v)
```

The retained suites contain 81 framework and 100 algorithm tests. Test counts alone do not establish scientific correctness; the prior independent audits have separately recorded scope.

## Controlled experiments and natural retention

Still inside `reproducibility/`, use fresh output directories. These commands execute the existing scientific code without editing the frozen study settings:

```sh
../.venv/bin/python -m final_study.statistics --plan-only --output outputs/reproduction/statistics
../.venv/bin/python -m final_study.batch --context wuhan --jobs 3 --output outputs/reproduction/recovery/wuhan
../.venv/bin/python -m final_study.statistics --input outputs/reproduction/recovery --output outputs/reproduction/statistics
../.venv/bin/python -m final_study.representation --protocol config/reproduction_protocol.json --context wuhan --output outputs/reproduction/representation/wuhan
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python -m final_study.natural --protocol config/reproduction_protocol.json --output outputs/reproduction/natural
../.venv/bin/python -m final_study.verify --reproduction outputs/reproduction
../.venv/bin/python -m final_study.verify --calibration-output outputs/reproduction_calibration
```

Expected recovery grid: 120,000 method-query records. At 20% substitutions and 150 bases, the saved BPE recovery count is 944/1,000 with 953.612 mean feasible offsets; the five-base minimizer has 962/1,000 and 713.160. Candidate counts are not runtime measurements. The 0.10 natural-study density group remains explicitly unmatched.

## Sweep and spatial analysis

```sh
../.venv/bin/python supporting/parameter_sweep/run_sweep.py run --output outputs/reproduction_sweep
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python supporting/parameter_sweep/analyze_sweep.py --results outputs/reproduction_sweep --output outputs/reproduction_sweep_figures
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python supporting/multiscale_spatial/build_multiscale.py --output-dir outputs/reproduction_spatial
```

The sweep produces 3,009 summary rows: 59 requests × 17 targets × three eligibility views. BPE requests 1024/2048/4096 share the same effective 950-rule model. The spatial analysis reads the included exact-version annotations, alignment and frozen occurrence records. Its region rule assigns seed starts within spike; deletion overlap is separately defined by seed spans.

## Figures and tables

```sh
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python -m final_study.figures --output outputs/reproduction_figures --main-only
../.venv/bin/python supporting/visual_restoration/build_robustness_table.py --output outputs/reproduction_tables
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python supporting/visual_restoration/draw_conservation.py --output outputs/reproduction_conservation
```

These commands write plots and source tables to fresh directories. The supplied summary plots are in `figures/`; their source records remain under `reproducibility/supporting/compact_manuscript/`.

## Data acquisition and limits

All required sequence, map and model inputs are supplied. Exact accession/version identities are in `research/final/dataset_manifest.csv`. Optional NCBI re-acquisition should write to a separate path and compare normalized sequences, never silently replace a frozen accession:

```sh
curl -fL 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_045512.2&rettype=gbwithparts&retmode=text' -o /tmp/NC_045512.2.verification.gb
```

## Summary plots

From the repository root:

```sh
MPLCONFIGDIR=/tmp/cgs-mpl .venv/bin/python tools/manuscript_figures.py --output /tmp/cgs-summary-plots
```

This command reads saved outcomes and writes plots, source CSVs and a receipt; it does not rerun experiments. Complete accession/content figures, sweep diagnostics, spike views, and unmatched density comparisons are in `reproducibility/supporting/`.

## Verification limits

The sharing preparation checked both test suites and frozen input identities. It did not rerun the full experiment or install dependencies in a new environment. Course-cluster execution is not claimed. Scientific and execution limitations are recorded with the study protocol and output receipts.
