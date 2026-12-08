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
| `documentation/reproduction.md` | Environment setup and ordered reproduction commands |
| `documentation/attribution.md` | Contribution and assistance records |

## Setup and tests

Use Python with the dependencies pinned in `requirements.txt`. The recorded environment used Python 3.14. MAFFT is needed only to regenerate alignments; supplied alignment inputs support the documented analyses.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
cd reproducibility
../.venv/bin/python -B -m unittest discover -s final_study -p 'test_*.py'
(cd seed_algorithms && ../../.venv/bin/python -B -m unittest)
```

The suites contain 81 framework tests and 100 algorithm tests. See the [reproduction guide](documentation/reproduction.md) for experiment commands and the [data/code map](reproducibility/README.md) for detailed locations. Write regenerated outputs to fresh directories, preserving the supplied results.

## Interpreting the results

Natural comparisons use alignment-derived correspondence, including indels. Controlled fragments use known source coordinates and independent substitutions. The experiments use one reference, reference-trained BPE, and common forward orientation. Related accessions are not independent biological replicates, and confidence intervals do not establish generalization across genomes.

At 20% substitutions for 150-base fragments, BPE recovered 944/1,000 source locations and five-base minimizers recovered 962/1,000, with mean feasible candidate counts of 953.612 and 713.160. Conservation, individual specificity and collective recovery measure different properties; no single measurement establishes a universally preferable representation.
