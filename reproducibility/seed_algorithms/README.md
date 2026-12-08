# Seed algorithms and shared evaluation helpers

- `minimizer.py`: minimizer selection.
- `syncmer.py`: syncmer selection.
- `bpe.py`: BPE training and tokenization.
- `experiment_core.py`, `study.py`: shared retention, cohort and full-span correspondence helpers.
- `test_*.py`: retained correctness/regression tests.
- `research/evidence/alignment_preflight/`: saved alignment inputs and provenance used by the current natural-genome analysis.

These modules provide selectors, evaluation helpers, and regression tests used by `final_study/`. Follow the [reproduction commands](../../README.md#reproducing-the-results) for the complete study.
