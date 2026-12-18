#!/usr/bin/env python3
import argparse
import os
import shlex
import subprocess
import tempfile
from pathlib import Path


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
                    yield header[1:], "".join(seq_lines)
                header = line
                seq_lines = []
            else:
                seq_lines.append(line)
        if header is not None:
            yield header[1:], "".join(seq_lines)


def wrap_sequence(seq, width=60):
    return "\n".join(seq[i:i+width] for i in range(0, len(seq), width))


def safe_name(name):
    allowed = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")
    cleaned = "".join(c if c in allowed else "_" for c in name)
    return cleaned.strip("_") or "sequence"


def main():
    parser = argparse.ArgumentParser(
        description="Run SEG independently on each sequence of a FASTA file."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input FASTA file"
    )
    parser.add_argument(
        "-o", "--outdir",
        required=True,
        help="Output directory for per-sequence SEG outputs"
    )
    parser.add_argument(
        "--seg-bin",
        default="seg",
        help="SEG executable name or full path (default: seg)"
    )
    parser.add_argument(
        "--seg-args",
        default="",
        help='Additional SEG arguments, e.g. "-x" or "12 2.2 2.5"'
    )
    parser.add_argument(
        "--summary",
        default=None,
        help="Optional summary TSV file; default = <outdir>/seg_run_summary.tsv"
    )
    parser.add_argument(
        "--keep-input-fasta",
        action="store_true",
        help="Keep the one-sequence FASTA files sent to SEG"
    )
    args = parser.parse_args()

    input_fasta = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    summary_path = Path(args.summary) if args.summary else outdir / "seg_run_summary.tsv"
    seg_extra_args = shlex.split(args.seg_args)

    n_total = 0
    n_ok = 0
    n_fail = 0

    with open(summary_path, "w") as summary:
        summary.write("seq_id\tlength\tstatus\texit_code\tinput_fasta\toutput_file\tstderr_file\n")

        for seq_id, seq in read_fasta(input_fasta):
            n_total += 1
            seq_len = len(seq)
            seq_name = safe_name(seq_id)

            one_fasta = outdir / f"{seq_name}.input.fasta"
            seg_out = outdir / f"{seq_name}.seg.out"
            seg_err = outdir / f"{seq_name}.seg.stderr.txt"

            with open(one_fasta, "w") as f:
                f.write(f">{seq_id}\n")
                f.write(wrap_sequence(seq) + "\n")

            cmd = [args.seg_bin, str(one_fasta)] + seg_extra_args

            try:
                result = subprocess.run(
                    cmd,
                    capture_output=True,
                    text=True,
                    check=False
                )

                with open(seg_out, "w") as f_out:
                    f_out.write(result.stdout)

                with open(seg_err, "w") as f_err:
                    f_err.write(result.stderr)

                if result.returncode == 0:
                    status = "ok"
                    n_ok += 1
                else:
                    status = "failed"
                    n_fail += 1

                summary.write(
                    f"{seq_id}\t{seq_len}\t{status}\t{result.returncode}\t"
                    f"{one_fasta}\t{seg_out}\t{seg_err}\n"
                )

            except Exception as e:
                n_fail += 1
                with open(seg_err, "w") as f_err:
                    f_err.write(str(e) + "\n")

                with open(seg_out, "w") as f_out:
                    f_out.write("")

                summary.write(
                    f"{seq_id}\t{seq_len}\tfailed\tNA\t"
                    f"{one_fasta}\t{seg_out}\t{seg_err}\n"
                )

            if not args.keep_input_fasta and one_fasta.exists():
                one_fasta.unlink()

    print(f"Input FASTA      : {input_fasta}")
    print(f"Output directory : {outdir}")
    print(f"Summary TSV      : {summary_path}")
    print(f"Total sequences  : {n_total}")
    print(f"Successful runs  : {n_ok}")
    print(f"Failed runs      : {n_fail}")


if __name__ == "__main__":
    main()