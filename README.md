# CGSProject

Genomic seed selection for the minimizer, syncmer, and BPE comparison project.

## Open syncmers

`syncmer.py` implements open syncmers with parameters `k` (seed length), `s`
(internal submer length), and `t` (**zero-based** selection offset). Each k-mer
contains `k-s+1` overlapping s-mers. Hash these s-mers and keep the k-mer exactly
when the leftmost minimum starts at offset `t`. For example, `k=17, s=8, t=4`
tests the fifth of ten internal 8-mers. This follows the positional-minimum rule
described in [Edgar (2021)](https://doi.org/10.7717/peerj.10805); that paper uses
one-based offsets, so its `t=5` corresponds to this API's `t=4`.

```python
from functools import partial
from syncmer import syncmers, select_positions

sequence = "ACGTTGCAACGATTTAGCGACCTTACGTTGCAACGATTTAGCGACCTT"
seeds = syncmers(sequence, k=17, s=8, t=4)
for position, kmer, hash_value in seeds:
    print(position, kmer, hash_value)

# Adapter for an evaluator expecting select_positions(sequence, k).
selector = partial(select_positions, s=8, t=4, canonical=True)
positions = selector(sequence, k=17)
```

### Interface and reproducibility

- Returns `(position, kmer, hash)` tuples in increasing input position, matching
  the existing `minimizers` interface. Positions are zero-based k-mer starts;
  repeated seed strings at different positions are retained.
- Accepts uppercase/lowercase DNA (`T`) and RNA (`U`) as equivalent. Returned
  seed strings use **U**, matching the current minimizer. `N`, other ambiguity
  codes, gaps, and whitespace break valid runs; coordinates are never removed.
  Pass a sequence string, not raw FASTA text; remove FASTA headers and join its
  sequence lines before calling.
- Reuses `_hash64` and `_decode` from `minimizer.py`. Selection hashes use a
  `2s`-bit mask; returned seed hashes use a `2k`-bit mask. The implementation of
  Wang's integer hash matches [minimap2's hash routine](https://github.com/lh3/minimap2/blob/master/sketch.c).
- With `canonical=True` (the default), select the lexicographically smaller of
  the complete k-mer and its reverse complement **before** applying the rule.
  Internal s-mers are hashed in that orientation without separately
  canonicalizing them. Both the offset and leftmost tie rule refer to this
  chosen orientation. Selection and seed hashes then agree across reverse
  complements; returned positions still refer to the original input. The
  tuple does not contain a strand flag, which a future bidirectional mapper
  must derive or add separately.
- With `canonical=False`, selection and output use the forward strand. Record
  this setting in experiments: canonicalization affects the selected set and
  its spacing properties, as studied by [Marçais et al. (2024)](https://doi.org/10.1093/bioinformatics/btae629).
- Requires integer `1 <= k <= 32`, `1 <= s <= k`, and `0 <= t <= k-s`.
  `s=k, t=0` intentionally selects every valid k-mer and is useful for checks.
  An input shorter than `k` returns no seeds.

The existing minimizer currently treats `T` as invalid. Until its owner adds
DNA support, normalize its input with `sequence.upper().replace("T", "U")`
when comparing methods. Both methods then return strings in the same alphabet.

### How it works

The implementation rolls forward and reverse-complement integer encodings and
maintains queues of candidate minimum s-mer hashes, following the same general
sliding-minimum approach as the existing minimizer. The forward queue keeps the
oldest tied minimum. The reverse queue keeps the newest tied minimum because
that occurrence is leftmost in reverse-complement coordinates. Once a full
k-mer is available, its chosen orientation determines which queue to inspect.

Each s-mer enters and leaves each queue at most once. Selection takes `O(n)`
work and `O(k-s+1)` auxiliary space; decoding and storing `m` returned k-mer
strings adds `O(m*k)` work and output space. No third-party packages are needed
(Python 3.9+).

### Tests and experiment handoff

```bash
python3 -m unittest -v
```

Tests compare the rolling algorithm with a direct per-k-mer definition,
exhaustively check small k-mers, and cover ties, reverse-complement coordinates,
DNA/RNA equivalence, ambiguity boundaries, 64-bit limits, and invalid settings.
They also verify that mutations outside a k-mer cannot change its selection,
the context-independence property that motivates the syncmer comparison.
This property does not establish superior downstream mapping accuracy; that
requires the shared experiment.

For calibration, `k=17, s=8, t=4` is an initial candidate. The usual random-order,
rare-tie approximation for open-syncmer density is `1/(k-s+1)` (about 0.1 here),
not a promise about a particular genome or canonical setting. Measure achieved
density on the calibration split. At `k=17`, that approximation cannot reach
1/20 by varying `s` alone: the largest possible `k-s+1` is 17, and small `s`
also produces many ties. Do not claim a matched 1/20 density without measuring
it or explicitly defining an additional sampling rule. The density and tie
assumptions are discussed by [Shaw and Yu (2022)](https://doi.org/10.1093/bioinformatics/btab790).

The shared evaluator can use returned positions for density, gap distributions,
and aligned seed conservation, and returned seed strings/hashes for reference
lookup. Record `k, s, t, canonical`, achieved density, and alphabet convention
with every result. Genome downloads, alignments, BPE, mapping evaluation, and
divergence estimation are separate workstreams; this module implements the
syncmer selector only.

## Data and evaluation files

- `accessions.txt`: NCBI accession IDs of the genomes used.
- `covid_genomes/`: The genomes as downloaded from NCBI (FASTA at `ncbi_dataset/data/genomic.fna`).
- `align_to_reference.py`: Aligns each genome to the reference with MAFFT and writes `maps/` and `divergence.tsv`.
- `maps/`: one `.npz` per genome mapping its positions to and from the reference.
- `evaluate.py`: runs any seed-sampling method on the genomes and reports metrics, using `maps/`.
