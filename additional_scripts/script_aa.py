#!/usr/bin/env python3
import argparse
from collections import Counter

AA20 = "ACDEFGHIKLMNPQRSTVWY"

def read_fasta(path):
    header = None
    seq_lines = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_lines)
                header = line[1:]
                seq_lines = []
            else:
                seq_lines.append(line)
        if header is not None:
            yield header, "".join(seq_lines)

def main():
    parser = argparse.ArgumentParser(
        description="Compute normalized amino-acid frequencies and protein lengths from a FASTA file."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input FASTA file"
    )
    parser.add_argument(
        "--aa-out",
        required=True,
        help="Output TSV file for amino-acid frequencies"
    )
    parser.add_argument(
        "--len-out",
        required=True,
        help="Output TSV file for protein lengths"
    )
    args = parser.parse_args()

    aa_counts = Counter()
    non_standard_counts = Counter()
    n_seq = 0
    total_len = 0

    with open(args.len_out, "w") as fout_len:
        fout_len.write("protein_id\tlength\n")

        for header, seq in read_fasta(args.input):
            n_seq += 1
            seq = seq.upper().replace(" ", "")
            seq_len = len(seq)
            total_len += seq_len

            fout_len.write(f"{header}\t{seq_len}\n")

            for aa in seq:
                if aa in AA20:
                    aa_counts[aa] += 1
                else:
                    non_standard_counts[aa] += 1

    total_aa20 = sum(aa_counts.values())

    with open(args.aa_out, "w") as fout_aa:
        fout_aa.write("aa\tcount\tnormalized_frequency\n")
        for aa in AA20:
            count = aa_counts[aa]
            freq = count / total_aa20 if total_aa20 > 0 else 0.0
            fout_aa.write(f"{aa}\t{count}\t{freq:.10f}\n")

    print(f"Input FASTA           : {args.input}")
    print(f"Number of proteins    : {n_seq}")
    print(f"Total protein length  : {total_len}")
    print(f"Total AA20 residues   : {total_aa20}")
    print(f"AA frequency file     : {args.aa_out}")
    print(f"Protein length file   : {args.len_out}")

    if non_standard_counts:
        print("\nWarning: non-standard characters were found:")
        for aa, count in sorted(non_standard_counts.items()):
            print(f"  {aa}\t{count}")

if __name__ == "__main__":
    main()