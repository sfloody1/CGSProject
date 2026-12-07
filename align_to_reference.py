"""
Align every genome to the Wuhan-Hu-1 reference with MAFFT, then:
  - save a position map for each genome (maps/<accession>.npz)
  - report how different each genome is from the reference (divergence.tsv)

Position maps (load with np.load("maps/<accession>.npz")):
    ref_to_query[i] = position in the genome matching reference position i,
                      or -1 if that reference base was deleted in the genome
    query_to_ref[j] = reference position matching genome position j,
                      or -1 if that genome base is an insertion
"""

import os
import shutil
import subprocess

import numpy as np

FASTA = "covid_genomes/ncbi_dataset/data/genomic.fna"
REF = "NC_045512.2"

LABELS = {
    "BS016086.1": "Alpha", "BS016095.1": "Alpha", "BS016099.1": "Alpha",
    "PQ964503.1": "Beta", "PQ966789.1": "Beta", "PP708573.1": "Beta",
    "OR363635.1": "Delta", "OR363637.1": "Delta", "OR363638.1": "Delta",
    "PZ765866.1": "Omicron", "PZ765867.1": "Omicron",
    "MN996532.2": "RaTG13 (bat)",
    "NC_004718.3": "SARS-CoV-1",
    "MZ937000.1": "BANAL-20-52 (bat)",
    "MZ081381.1": "RpYN06 (bat)",
    "MT121216.1": "Pangolin CoV",
    "MG772933.1": "ZC45 (bat)",
}


def read_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            elif line:
                parts.append(line)
    if name:
        seqs[name] = "".join(parts).upper()
    return seqs


def write_fasta(path, records):
    with open(path, "w") as f:
        for name, seq in records:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def mafft_command(pair_file):
    """Build the MAFFT command. Windows builds are mafft.bat, which CreateProcess cannot run."""
    args = ["--auto", "--preservecase", "--quiet", pair_file]
    exe = shutil.which("mafft")
    if exe is None:
        raise FileNotFoundError("mafft was not found on PATH")
    if os.name == "nt" and exe.lower().endswith((".bat", ".cmd")):
        return ["cmd", "/c", exe, *args]
    return [exe, *args]


def align_pair(ref_seq, query_seq, query_name):
    """Align one genome to the reference; return (aligned_ref, aligned_query)."""
    pair_file = f"alignments/{query_name}.pair.fasta"
    aln_file = f"alignments/{query_name}.aln.fasta"
    write_fasta(pair_file, [(REF, ref_seq), (query_name, query_seq)])
    with open(aln_file, "w") as out:
        subprocess.run(mafft_command(pair_file), check=True, stdout=out)
    aln = read_fasta(aln_file)
    return aln[REF], aln[query_name]


def analyze(ref_aln, query_aln, ref_len, query_len):
    """Build position maps and count differences.

    Gaps at the very start or end are ignored when counting differences,
    because sequencing often trims genome ends
    """
    both = [i for i, (a, b) in enumerate(zip(ref_aln, query_aln))
            if a != "-" and b != "-"]
    first, last = both[0], both[-1]

    ref_to_query = np.full(ref_len, -1, dtype=np.int64)
    query_to_ref = np.full(query_len, -1, dtype=np.int64)
    r = q = 0
    aligned = subs = ins = dels = 0

    for i, (a, b) in enumerate(zip(ref_aln, query_aln)):
        inside = first <= i <= last
        if a != "-" and b != "-":
            ref_to_query[r] = q
            query_to_ref[q] = r
            aligned += 1
            if a != b:
                subs += 1
            r += 1
            q += 1
        elif a == "-":          # base present only in the genome: insertion
            if inside:
                ins += 1
            q += 1
        else:                   # base present only in the reference: deletion
            if inside:
                dels += 1
            r += 1

    divergence = 100 * (subs + ins + dels) / (aligned + ins + dels)
    return ref_to_query, query_to_ref, subs, ins, dels, divergence


def main():
    os.makedirs("alignments", exist_ok=True)
    os.makedirs("maps", exist_ok=True)

    seqs = read_fasta(FASTA)
    ref_seq = seqs[REF]
    rows = []

    for name, seq in seqs.items():
        if name == REF:
            continue
        print(f"Aligning {name} ({LABELS.get(name, '?')})...")
        ref_aln, query_aln = align_pair(ref_seq, seq, name)
        r2q, q2r, subs, ins, dels, div = analyze(
            ref_aln, query_aln, len(ref_seq), len(seq))
        np.savez(f"maps/{name}.npz", ref_to_query=r2q, query_to_ref=q2r)
        rows.append((name, LABELS.get(name, "?"), len(seq),
                     subs, ins, dels, div))

    rows.sort(key=lambda row: row[-1])
    header = ("accession", "label", "length", "substitutions",
              "inserted_bases", "deleted_bases", "percent_divergence")
    with open("divergence.tsv", "w") as f:
        f.write("\t".join(header) + "\n")
        for row in rows:
            f.write("\t".join(str(x) for x in row[:-1])
                    + f"\t{row[-1]:.3f}\n")

    print(f"\n{'accession':<13}{'label':<14}{'subs':>6}{'ins':>6}"
          f"{'del':>6}{'% diff':>9}")
    for name, label, _, subs, ins, dels, div in rows:
        print(f"{name:<13}{label:<14}{subs:>6}{ins:>6}{dels:>6}{div:>9.3f}")


if __name__ == "__main__":
    main()
