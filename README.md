# CGSProject

Compare three ways of picking seeds from a genome: minimizers, syncmers, and byte-pair encoding (BPE). Every method returns a list of tuples whose first item is a 0-based start position. Minimizers and syncmers also return the k-mer and its hash; BPE returns the token.

The sequences are SARS-CoV-2 and related coronaviruses. The reference is Wuhan-Hu-1 (`NC_045512.2`).

## Minimizers

`minimizer.py` implements the windowed minimum of Roberts et al. (2004), with the invertible hash used by [minimap2](https://github.com/lh3/minimap2/blob/master/sketch.c).

```python
from minimizer import minimizers
minimizers(seq, k=21, w=10)   # (position, kmer, hash)
```

`k` is the k-mer length (1–32). `w` is the window in k-mers, covering `w + k - 1` bases. Each full window contributes its lowest-hash k-mer; ties go to the leftmost k-mer, and each position is reported once. With `canonical=True` (the default), the k-mer is replaced by the smaller of itself and its reverse complement before hashing. Input is DNA (`ACGT`). `U`, `N`, and other non-ACGT characters break a window.

## Syncmers

`syncmer.py` implements open syncmers (Edgar, 2021, [PeerJ](https://doi.org/10.7717/peerj.10805)). A k-mer is kept when its lowest-hash interior s-mer starts at offset `t`. Selection depends only on that k-mer. The offset is **zero-based**; Edgar’s paper counts from one, so the paper’s `t = 5` is this function’s `t = 4`.

```python
from syncmer import syncmers
syncmers(seq, k=21, s=11, t=5)   # (position, kmer, hash)
```

`s` is the interior submer length (`1 <= s <= k`) and `t` is its start inside the k-mer (`0 <= t <= k - s`). The default experiment uses the middle offset, `t = (k - s) // 2`. Hashing and canonical strand handling match the minimizer. DNA and RNA (`T` or `U`) are accepted; returned k-mers use `ACGT`. `test_syncmer.py` checks the rolling implementation against a direct definition.

Closed syncmers, used only in the matched-density comparison, are the union of open syncmers at `t = 0` and `t = k - s` (the minimum s-mer at either end).

## BPE

`bpe.py` learns a vocabulary with byte-pair encoding (Sennrich et al., 2016): repeatedly merge the most frequent adjacent pair. Rules are trained on the reference only, then applied to every genome.

```python
import bpe
merges = bpe.train(seq.replace("T", "U"), num_merges=512)
bpe.encode(seq.replace("T", "U"), merges)   # (position, token)
```

The alphabet is `ACGU`. `T` is not rewritten, so callers convert DNA to RNA first. Ambiguous bases are never merged across. There is no reverse-complement canonicalization. Tokens do not overlap, and joining them reproduces the sequence.

## Data

| Path | Contents |
|---|---|
| `accessions.txt` | NCBI accessions in `genomic.fna` |
| `covid_genomes/ncbi_dataset/data/genomic.fna` | The genomes |
| `align_to_reference.py` | MAFFT alignment of each genome to Wuhan-Hu-1 |
| `maps/<accession>.npz` | `query_to_ref` and `ref_to_query`; `-1` is an insertion or deletion |
| `divergence.tsv` | Substitutions, indels, and percent divergence, with a group label |

Group labels (Alpha, Beta, Delta, Omicron, and the more distant coronaviruses) are set in `align_to_reference.py`.

## Evaluation

Robustness is the fraction of reference seeds that reappear at the aligned position with the same k-mer or token. Density is seeds per reference base.

- `evaluate.py` runs one setting of each method: minimizers `k=21 w=10`, open syncmers `k=21 s=11 t=5`, and BPE with 512 merges. It prints density, gap coefficient of variation, maximum gap, and robustness on every other genome.
- `evaluate_matched_density.py` sweeps the density parameter of each method (window `w`, syncmer `s`, or merge count), including closed syncmers and `k=5` minimizers. For target densities 0.21, 0.18, and 0.10 it keeps the setting whose reference density is closest, within 10%. It also records specificity, the fraction of reference seeds whose sequence occurs once. Outputs in `results/`: `calibration.csv`, `matched.csv`, `matched_robustness_<density>.png`, and `tradeoff.png`.
- `seed_map.py` uses the matched-density settings and plots where seeds are lost along the genome, by default on the first Omicron genome. `python seed_map.py --genome MN996532.2` selects another accession. The figure is `results/seed_map.png`.
- `paper_common_settings.py` holds the matched configurations and helpers shared by the paper scripts. Seeds are selected on the forward strand only (`canonical=False`), BPE is trained once on the reference (950 merge rules), and a reference seed counts toward retention only if it lies between the first and last aligned base of the other genome. Retention is split into **content** (the seed's sequence survives unchanged at the aligned position) and **selected** (the method also picks that seed again).
- `natural_genome.py` computes Table 1 (`table1_configurations.csv`), Table 2 (`table2_robustness.tex`), and the data for Figures 1–2 (`retention_all_genomes.csv`, `density_sweep.csv`).
- `spatial_experiments.py` bins seed losses along the genome for Omicron and RaTG13 and records seeds around the Omicron spike deletion (`spatial_bins.csv`, `spatial_events.csv`, `deletion_seeds.csv`). It prints the spike-versus-elsewhere numbers.
- `fragment_recovery.py` cuts 1,000 fragments from known positions in Wuhan-Hu-1, substitutes bases at 0–20%, and places each fragment back by seed voting. A fragment is recovered when its true start gets the most votes with no tie; candidates are the starts that get any vote. Output is `fragment_recovery.csv`.
- `plot_results.py` draws Figures 1–4 from the saved CSVs: `coronavirus_conservation`, `density_sweep`, `spatial_conservation`, and `fragment_recovery`. All paper outputs are in `results/paper/`.

## Reproduce

Python 3.9 or newer, plus `numpy` and `matplotlib`. Rebuilding the alignments also requires [MAFFT](https://mafft.cbrc.jp/alignment/software/) on `PATH`. From the repository root:

```bash
pip install numpy matplotlib

python align_to_reference.py          # writes maps/ and divergence.tsv; needs MAFFT
python evaluate.py                    # fixed-parameter metrics
python plot_results.py                # plots/
python evaluate_matched_density.py    # results/ tables and matched-density figures
python seed_map.py                    # results/seed_map.png
python -m unittest -v                 # syncmer checks
python natural_genome.py              # paper: Tables 1-2, data for Figures 1-2
python spatial_experiments.py         # paper: data for Figure 3
python fragment_recovery.py           # paper: data for Figure 4
python plot_results.py                # paper: Figures 1-4 in results/paper/
```

`maps/` and `divergence.tsv` are already in the repository, so the MAFFT step is only needed to rebuild them. The matched-density sweep is the long step: it trains BPE once (up to 4096 merges) and reruns every method across the parameter grid. `paper_common_settings.py` is not run directly; three scripts import it for their shared settings.
