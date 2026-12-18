#!/usr/bin/env python3
import argparse
import hashlib
import difflib
from pathlib import Path


def list_files(directory, suffix):
    return sorted(Path(directory).glob(f"*{suffix}"))


def protein_id_from_name(path, suffix):
    name = path.name
    if name.endswith(suffix):
        name = name[:-len(suffix)]
    return name


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def first_diff_offset(a, b):
    n = min(len(a), len(b))
    for i in range(n):
        if a[i] != b[i]:
            return i
    if len(a) != len(b):
        return n
    return None


def safe_decode(data):
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return data.decode("latin1", errors="replace")


def build_unified_diff(ref_bytes, new_bytes, ref_name, new_name, max_lines=200):
    ref_text = safe_decode(ref_bytes).splitlines()
    new_text = safe_decode(new_bytes).splitlines()

    diff = list(
        difflib.unified_diff(
            ref_text,
            new_text,
            fromfile=ref_name,
            tofile=new_name,
            lineterm=""
        )
    )
    if len(diff) > max_lines:
        diff = diff[:max_lines] + [f"... diff truncated after {max_lines} lines ..."]
    return "\n".join(diff)


def main():
    parser = argparse.ArgumentParser(
        description="Strict full-file comparison of original SEG outputs and regenerated outputs."
    )
    parser.add_argument("--ref-dir", required=True, help="Directory with reference/original files")
    parser.add_argument("--new-dir", required=True, help="Directory with regenerated files")
    parser.add_argument("--ref-suffix", default=".seg.out", help="Suffix of reference files")
    parser.add_argument("--new-suffix", default=".seg.out", help="Suffix of regenerated files")
    parser.add_argument("--summary-out", required=True, help="Output TSV summary")
    parser.add_argument("--details-out", required=True, help="Output text file with mismatch details")
    parser.add_argument(
        "--diff-out",
        default=None,
        help="Optional text file containing unified diffs for non-identical files"
    )
    parser.add_argument(
        "--normalize-newlines",
        action="store_true",
        help="Normalize CRLF/CR to LF before comparing (default: strict byte comparison)"
    )
    args = parser.parse_args()

    ref_files = {
        protein_id_from_name(p, args.ref_suffix): p
        for p in list_files(args.ref_dir, args.ref_suffix)
    }
    new_files = {
        protein_id_from_name(p, args.new_suffix): p
        for p in list_files(args.new_dir, args.new_suffix)
    }

    all_ids = sorted(set(ref_files) | set(new_files))

    n_total = 0
    n_identical = 0
    n_different = 0
    n_missing_ref = 0
    n_missing_new = 0

    diff_fh = open(args.diff_out, "w", encoding="utf-8") if args.diff_out else None

    with open(args.summary_out, "w", encoding="utf-8") as fout_sum, \
         open(args.details_out, "w", encoding="utf-8") as fout_det:

        fout_sum.write(
            "protein_id\tstatus\tidentical\tsize_ref\tsize_new\tsha256_ref\tsha256_new\tfirst_diff_offset\tref_file\tnew_file\n"
        )

        for pid in all_ids:
            n_total += 1
            ref_path = ref_files.get(pid)
            new_path = new_files.get(pid)

            if ref_path is None:
                n_missing_ref += 1
                fout_sum.write(
                    f"{pid}\tmissing_ref\tFalse\tNA\tNA\tNA\tNA\tNA\t\t{new_path}\n"
                )
                fout_det.write(f"## {pid}\nmissing reference file\nnew={new_path}\n\n")
                continue

            if new_path is None:
                n_missing_new += 1
                fout_sum.write(
                    f"{pid}\tmissing_new\tFalse\tNA\tNA\tNA\tNA\tNA\t{ref_path}\t\n"
                )
                fout_det.write(f"## {pid}\nmissing regenerated file\nref={ref_path}\n\n")
                continue

            ref_bytes = ref_path.read_bytes()
            new_bytes = new_path.read_bytes()

            if args.normalize_newlines:
                ref_bytes_cmp = ref_bytes.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
                new_bytes_cmp = new_bytes.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
            else:
                ref_bytes_cmp = ref_bytes
                new_bytes_cmp = new_bytes

            sha_ref = sha256_bytes(ref_bytes_cmp)
            sha_new = sha256_bytes(new_bytes_cmp)

            identical = ref_bytes_cmp == new_bytes_cmp
            first_diff = first_diff_offset(ref_bytes_cmp, new_bytes_cmp)

            if identical:
                status = "identical"
                n_identical += 1
            else:
                status = "different"
                n_different += 1

            fout_sum.write(
                f"{pid}\t{status}\t{identical}\t{len(ref_bytes_cmp)}\t{len(new_bytes_cmp)}\t"
                f"{sha_ref}\t{sha_new}\t{first_diff}\t{ref_path}\t{new_path}\n"
            )

            if not identical:
                fout_det.write(f"## {pid}\n")
                fout_det.write(f"ref={ref_path}\n")
                fout_det.write(f"new={new_path}\n")
                fout_det.write(f"size_ref={len(ref_bytes_cmp)}\n")
                fout_det.write(f"size_new={len(new_bytes_cmp)}\n")
                fout_det.write(f"sha256_ref={sha_ref}\n")
                fout_det.write(f"sha256_new={sha_new}\n")
                fout_det.write(f"first_diff_offset={first_diff}\n")

                if first_diff is not None:
                    start = max(0, first_diff - 30)
                    end_ref = min(len(ref_bytes_cmp), first_diff + 30)
                    end_new = min(len(new_bytes_cmp), first_diff + 30)

                    ref_snip = ref_bytes_cmp[start:end_ref]
                    new_snip = new_bytes_cmp[start:end_new]

                    fout_det.write(f"ref_context={repr(ref_snip)}\n")
                    fout_det.write(f"new_context={repr(new_snip)}\n")

                fout_det.write("\n")

                if diff_fh is not None:
                    diff_fh.write(f"## {pid}\n")
                    diff_fh.write(f"ref={ref_path}\n")
                    diff_fh.write(f"new={new_path}\n")
                    diff_fh.write(
                        build_unified_diff(
                            ref_bytes_cmp,
                            new_bytes_cmp,
                            ref_path.name,
                            new_path.name
                        )
                    )
                    diff_fh.write("\n\n")

    if diff_fh is not None:
        diff_fh.close()

    print(f"Total files       : {n_total}")
    print(f"Identical         : {n_identical}")
    print(f"Different         : {n_different}")
    print(f"Missing reference : {n_missing_ref}")
    print(f"Missing new       : {n_missing_new}")
    print(f"Summary TSV       : {args.summary_out}")
    print(f"Details file      : {args.details_out}")
    if args.diff_out:
        print(f"Diff file         : {args.diff_out}")


if __name__ == "__main__":
    main()