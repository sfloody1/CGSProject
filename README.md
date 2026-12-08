# Genomic sequence representations

Code, datasets, and results for evaluating minimizers, open and closed syncmers, and byte-pair encoding (BPE) in genomic sequence matching.

The study connects representation density, spacing, seed length and specificity to conservation across coronavirus genomes, then evaluates source-location recovery and candidate workload under controlled substitutions. It includes 18 genomes, a 59-setting density sweep, and 120,000 method–query evaluations. Candidate counts measure competing source placements, not runtime or complete alignment performance.

## Repository structure

| Location | Contents |
|---|---|
| `reproducibility/seed_algorithms/` | Seed implementations, shared evaluation helpers and regression tests |
| `reproducibility/final_study/` | Calibration, natural conservation, paired queries, offset voting and statistical analysis |
| `reproducibility/covid_genomes/`, `maps/`, `data/` | Sequences, coordinate maps, annotations and alignment inputs |
| `reproducibility/config/` | Experiment settings and input checksums |
| `reproducibility/outputs/final/` | Frozen models, queries, raw outcomes and summaries |
| `reproducibility/supporting/` | Full density sweep, accession-level results and spatial analyses |
| `figures/` | Summary plots |
| `tools/manuscript_figures.py` | Summary-plot generator using saved scientific data |

## Setup and tests

Use Python with the dependencies pinned in `requirements.txt`. The recorded environment used Python 3.14. MAFFT is needed only to regenerate alignments; supplied alignment inputs support the documented analyses.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
cd reproducibility
../.venv/bin/python -B -m unittest discover -s final_study -p 'test_*.py'
(cd seed_algorithms && ../../.venv/bin/python -B -m unittest)
```

The suites contain 81 framework tests and 100 algorithm tests. See [Reproducing the results](#reproducing-the-results) below for commands and the [data/code map](reproducibility/README.md) for detailed locations. Write regenerated outputs to fresh directories, preserving the supplied results.

## Interpreting the results

Natural comparisons use alignment-derived correspondence, including indels. Controlled fragments use known source coordinates and independent substitutions. The experiments use one reference, reference-trained BPE, and common forward orientation. Related accessions are not independent biological replicates, and confidence intervals do not establish generalization across genomes.

At 20% substitutions for 150-base fragments, BPE recovered 944/1,000 source locations and five-base minimizers recovered 962/1,000, with mean feasible candidate counts of 953.612 and 713.160. Conservation, individual specificity and collective recovery measure different properties; no single measurement establishes a universally preferable representation.

## Reproducing the results

### Controlled experiments and natural retention

From `reproducibility/`, use fresh output directories. These commands execute the existing scientific code without editing the frozen study settings:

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

### Sweep and spatial analysis

```sh
../.venv/bin/python supporting/parameter_sweep/run_sweep.py run --output outputs/reproduction_sweep
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python supporting/parameter_sweep/analyze_sweep.py --results outputs/reproduction_sweep --output outputs/reproduction_sweep_figures
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python supporting/multiscale_spatial/build_multiscale.py --output-dir outputs/reproduction_spatial
```

The sweep produces 3,009 summary rows: 59 requests × 17 targets × three eligibility views. BPE requests 1024/2048/4096 share the same effective 950-rule model. The spatial analysis reads the included exact-version annotations, alignment and frozen occurrence records. Its region rule assigns seed starts within spike; deletion overlap is separately defined by seed spans.

### Figures and tables

```sh
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python -m final_study.figures --output outputs/reproduction_figures --main-only
../.venv/bin/python supporting/visual_restoration/build_robustness_table.py --output outputs/reproduction_tables
MPLCONFIGDIR=/tmp/cgs-mpl ../.venv/bin/python supporting/visual_restoration/draw_conservation.py --output outputs/reproduction_conservation
```

These commands write plots and source tables to fresh directories. The supplied summary plots are in `figures/`; their source records remain under `reproducibility/supporting/compact_manuscript/`.


These commands use the supplied frozen inputs. They do not establish execution on the course cluster. Preserve saved outputs and use fresh output directories for reproduction.
