"""Shared SARS-CoV-2 cohort and FASTA loading for alignment and evaluation."""
from pathlib import Path


def load_study_sequences(fasta, accessions=None):
    if accessions is None:
        accessions = Path(__file__).with_name("accessions.txt")
    names = Path(accessions).read_text().split()
    sequences = {}
    name = None
    with open(fasta) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = ""
            elif line.strip() and name is not None:
                sequences[name] += line.strip().upper().replace("U", "T")
    missing = set(names) - sequences.keys()
    if missing:
        raise ValueError(f"Study accessions missing from FASTA: {sorted(missing)}")
    return {name: sequences[name] for name in names}
