# Scientific code, inputs, and results

Run the commands in [reproduction.md](../documentation/reproduction.md) from the specified directory. This folder is the portable root expected by the existing experiment modules. Its module and input paths match the supplied configuration manifests.

| Location here | Purpose |
|---|---|
| `seed_algorithms/minimizer.py`, `syncmer.py`, `bpe.py` | Group algorithms; retained tests are alongside them |
| `final_study/methods.py` | Common forward-oriented adapters |
| `final_study/natural.py` | Alignment-conditioned whole-span retention and spatial bins |
| `final_study/queries.py`, `run.py`, `offsets.py` | Paired mutation simulation, evaluation, reference lookup and offset voting |
| `final_study/statistics.py` | Recovery intervals and paired/family-bootstrap summaries |
| `final_study/calibrate.py`, `representation.py` | Density calibration, spacing, specificity, and serialized storage |
| `covid_genomes/ncbi_dataset/data/genomic.fna` | Exact cohort FASTA, including the reference |
| `maps/`, `outputs/final/alignment/`, `seed_algorithms/research/evidence/alignment_preflight/` | Saved correspondence and alignment evidence |
| `data/annotations/`, `data/alignments/` | Exact-version GenBank annotations and alignment used by the multiscale plot |
| `config/reproduction_protocol.json` | Portable scientific settings/input hashes |
| `outputs/final/calibration/` | Frozen configurations and learned BPE model |
| `outputs/final/query_families/`, `recovery/`, `statistics/` | Query families, per-query outcomes and summaries; latter two are also under `outputs/final/` |
| `outputs/final/natural/`, `representation/` | Natural-genome and structural measurements; both under `outputs/final/` |
| `supporting/parameter_sweep/` | Complete 59-request grid, raw occurrence/status records and plotting code |
| `supporting/multiscale_spatial/` | Regional definitions, seed-by-seed spatial data and vector-figure generator |
| `supporting/natural_genomes/` | Accession-level summaries and S1–S3 table generator |
| `supporting/visual_restoration/` | All-accession figure and main robustness-table generators |
| `research/final/` | Frozen protocol, dataset manifest, method notes and attribution |

Summary plots are in `../figures/`, with source data in `supporting/compact_manuscript/`. Write reproduction outputs to a fresh directory to preserve the supplied evidence.
