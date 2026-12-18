#!/usr/bin/env python3
import argparse
import re
from pathlib import Path

AA20 = set("ACDEFGHIKLMNPQRSTVWY")

def read_fasta(path):
    header = None
    seq_lines = []
    with open(path, "r") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_lines)
                header = line
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        if header is not None:
            yield header, "".join(seq_lines)

def shorten_header(header):
    """
    Convertit un header UniProt du type:
      >sp|A0A060A682|HAP2_TETTH ...
    en:
      >spA0A060A682

    Retourne (new_header, reason_if_invalid)
    """
    h = header[1:] if header.startswith(">") else header
    first_token = h.split()[0]  # ex: sp|A0A060A682|HAP2_TETTH
    parts = first_token.split("|")

    if len(parts) >= 2 and parts[0] and parts[1]:
        db = parts[0]      # sp ou tr
        acc = parts[1]     # accession
        new_header = f">{db}{acc}"
        return new_header, None

    return None, "header_not_uniprot_like"

def check_sequence(seq):
    """
    Vérifie la séquence.
    Rejette toute séquence contenant autre chose que les 20 AA standards.
    Donc X, B, Z, J, U, O, *, etc. sont rejetés.
    """
    seq = seq.upper().replace(" ", "")
    bad = sorted(set(seq) - AA20)
    if bad:
        return False, ",".join(bad)
    return True, None

def wrap_sequence(seq, width=60):
    return "\n".join(seq[i:i+width] for i in range(0, len(seq), width))

def main():
    parser = argparse.ArgumentParser(
        description="Raccourcit les headers UniProt et sépare les séquences valides des séquences rejetées."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Fichier FASTA d'entrée"
    )
    parser.add_argument(
        "-o", "--output-valid",
        required=True,
        help="Fichier FASTA de sortie pour les séquences valides"
    )
    parser.add_argument(
        "-r", "--output-rejected",
        required=True,
        help="Fichier FASTA de sortie pour les séquences rejetées"
    )
    args = parser.parse_args()

    n_total = 0
    n_valid = 0
    n_rejected = 0

    with open(args.output_valid, "w") as fout_valid, open(args.output_rejected, "w") as fout_rej:
        for header, seq in read_fasta(args.input):
            n_total += 1

            new_header, header_reason = shorten_header(header)
            seq = seq.upper().replace(" ", "")

            if header_reason is not None:
                n_rejected += 1
                fout_rej.write(f"{header} REJECT_REASON={header_reason}\n")
                fout_rej.write(wrap_sequence(seq) + "\n")
                continue

            ok_seq, seq_reason = check_sequence(seq)
            if not ok_seq:
                n_rejected += 1
                fout_rej.write(f"{header} REJECT_REASON=bad_aa:{seq_reason}\n")
                fout_rej.write(wrap_sequence(seq) + "\n")
                continue

            n_valid += 1
            fout_valid.write(new_header + "\n")
            fout_valid.write(wrap_sequence(seq) + "\n")

    print(f"Input FASTA      : {args.input}")
    print(f"Valid FASTA      : {args.output_valid}")
    print(f"Rejected FASTA   : {args.output_rejected}")
    print(f"Total sequences  : {n_total}")
    print(f"Valid sequences  : {n_valid}")
    print(f"Rejected entries : {n_rejected}")

if __name__ == "__main__":
    main()