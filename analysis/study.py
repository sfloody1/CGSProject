"""Shared coronavirus cohort loading and coordinate validation.

AI assistance (2026-12-07): Codex added duplicate-input checks and the
full-span predicate to repair documented evaluator defects. See research/ai_usage.md.
"""
from pathlib import Path


def load_study_sequences(fasta, accessions=None):
    if accessions is None:
        accessions = Path(__file__).with_name("accessions.txt")
    names = Path(accessions).read_text().split()
    if len(names) != len(set(names)):
        raise ValueError("Duplicate study accession")
    sequences = {}
    name = None
    with open(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in sequences:
                    raise ValueError(f"Duplicate FASTA accession: {name}")
                sequences[name] = ""
            elif line.strip() and name is not None:
                if not line.strip().isascii():
                    raise ValueError("Non-ASCII sequence would invalidate coordinates")
                sequences[name] += line.strip().upper().replace("U", "T")
    missing = set(names) - sequences.keys()
    if missing:
        raise ValueError(f"Study accessions missing from FASTA: {sorted(missing)}")
    return {name: sequences[name] for name in names}


def full_span_match(query_to_ref, query_start, ref_start, length):
    """Whether an entire query interval maps consecutively to a reference interval.

    This checks coordinates only. Callers must separately compare forward strings
    and enforce their reference/region bounds. Inserted bases are represented by -1.
    """
    if length <= 0 or query_start < 0 or ref_start < 0:
        return False
    if query_start + length > len(query_to_ref):
        return False
    return all(query_to_ref[query_start + j] == ref_start + j
               for j in range(length))
