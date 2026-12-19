#!/usr/bin/env python3
"""
BARK_1.4.py

BARK: Background-Aware Compositional Bias Detection in Protein Sequences

Author: Alexandre G. de Brevern
Affiliation: Université Paris Cité and Université de la Réunion, INSERM,
    EFS, BIGR U1134, DSIMB Bioinformatics team, F-75015 Paris, France
Contact: alexandre.debrevern@u-pariscite.fr
ORCID: https://orcid.org/0000-0001-7112-5626
Project stabilization and testing date: 19 December 2026

Associated manuscript (in preparation):
    BARK: a background-aware framework for detecting low-complexity
    compositionally biased regions in proteins

SEG provenance:
    The SEG mode includes a Python adaptation of the SEG implementation by
    John C. Wootton and Scott Federhen, downloaded from NCBI in April 2026:
    https://ftp.ncbi.nlm.nih.gov/pub/seg/seg/
    Wootton JC, Federhen S. Computers & Chemistry. 1993;17:149-163.

Unified command-line tool for:
  1) classical SEG-like low-complexity detection
  2) BARK: background-aware compositional bias detection
     using KL divergence against amino-acid background frequencies

Main modes
----------
--mode seg
    Classical compositional-entropy mode.
    Lower entropy = more biased / lower complexity.
    Defaults: W=12, K1=2.2, K2=2.5

--mode bark
    Background-aware mode.
    Higher KL divergence = more biased relative to the background.
    Defaults: W=12, K1=1.0, K2=0.7
    These BARK thresholds are heuristic and should be calibrated on the target dataset.

Primary output formats
----------------------
--output-format report
    Human-readable per-sequence report

--output-format masked
    FASTA output with detected regions masked as 'x'

--output-format window-table
    Per-window tabular output

--output-format seg-classic
    Historical SEG layout

--output-format seg-bark-simple
    Simple comparison block with:
      1) header
      2) full amino-acid sequence
      3) #SEG K1=... K2=...
      4) SEG low-complexity positions (lowercase, otherwise '-')
      5) #BARK K1=... K2=...
      6) BARK low-complexity positions (lowercase, otherwise '-')
      7) #SEG and BARK ...
      8) overlap (SEG AND BARK)
      9) union   (SEG OR BARK)

Optional extra outputs
----------------------
--segments-out FILE
    Global TSV with all detected segments

--summary-out FILE
    Global TSV with one summary line per sequence

--background-out FILE
    Write the effective background frequencies used by BARK

Per-sequence outputs
--------------------
--per-sequence-dir DIR
    Write one primary output file per sequence

Background input
----------------
--background-tsv FILE
    TSV with amino-acid frequencies.
    Accepted columns:
      aa + normalized_frequency
      aa + freq
      aa + probability
    If omitted, a built-in Swiss-Prot-like background is used.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple


AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA20_SET = set(AA20)
LN2 = math.log(2.0)
LN20 = math.log(20.0)

DEFAULT_BACKGROUND_DICT = {
    "A": 0.0825,
    "C": 0.0138,
    "D": 0.0546,
    "E": 0.0671,
    "F": 0.0386,
    "G": 0.0707,
    "H": 0.0227,
    "I": 0.0590,
    "K": 0.0579,
    "L": 0.0964,
    "M": 0.0241,
    "N": 0.0406,
    "P": 0.0474,
    "Q": 0.0393,
    "R": 0.0552,
    "S": 0.0666,
    "T": 0.0536,
    "V": 0.0685,
    "W": 0.0110,
    "Y": 0.0292,
}


@dataclass
class SequenceRecord:
    seq_id: str
    header: str
    seq: str


@dataclass
class Segment:
    begin: int
    end: int


@dataclass
class Metrics:
    global_entropy: float
    global_complexity: float
    global_bark_kl: float
    n_segments: int
    covered_residues: int
    covered_fraction: float


WINDOW = 12
LOCUT = 2.2
HICUT = 2.5
DOWNSET = (WINDOW + 1) // 2 - 1
UPSET = WINDOW - DOWNSET
HILENMIN = 0
OVERLAPS = False
MAXTRIM = 100
CHARLINE = 60
MODE = "seg"
ENTRAY: List[float] = []
THEWINDOW: Optional[int] = None
ACTIVE_BACKGROUND: List[float] = [DEFAULT_BACKGROUND_DICT[aa] for aa in AA20]
BACKGROUND_NAME = "builtin_swissprot_like"


def read_fasta(path: str) -> Iterable[SequenceRecord]:
    header = None
    seq_lines: List[str] = []
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield SequenceRecord(
                        seq_id=header[1:].split()[0],
                        header=header,
                        seq="".join(seq_lines).upper(),
                    )
                header = line
                seq_lines = []
            else:
                seq_lines.append(line)
        if header is not None:
            yield SequenceRecord(
                seq_id=header[1:].split()[0],
                header=header,
                seq="".join(seq_lines).upper(),
            )


def wrap(text: str, width: int) -> str:
    return "\n".join(text[i:i + width] for i in range(0, len(text), width))


def safe_name(name: str) -> str:
    allowed = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")
    x = "".join(c if c in allowed else "_" for c in name)
    x = x.strip("_")
    return x if x else "sequence"


def normalize_background(bg: Dict[str, float]) -> Dict[str, float]:
    missing = [aa for aa in AA20 if aa not in bg]
    if missing:
        raise ValueError(f"Background is missing amino acids: {','.join(missing)}")
    total = sum(bg[aa] for aa in AA20)
    if total <= 0:
        raise ValueError("Background total frequency must be > 0")
    return {aa: bg[aa] / total for aa in AA20}


def load_background_tsv(path: str) -> Dict[str, float]:
    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        fields_lower = {f.lower(): f for f in fields}

        aa_col = None
        for c in ("aa", "amino_acid", "residue"):
            if c in fields_lower:
                aa_col = fields_lower[c]
                break
        if aa_col is None:
            raise ValueError("Could not find amino-acid column in background TSV")

        val_col = None
        for c in ("normalized_frequency", "freq", "frequency", "probability", "p"):
            if c in fields_lower:
                val_col = fields_lower[c]
                break
        if val_col is None:
            raise ValueError("Could not find frequency column in background TSV")

        bg: Dict[str, float] = {}
        for row in reader:
            aa = row[aa_col].strip().upper()
            if aa not in AA20_SET:
                continue
            bg[aa] = float(row[val_col])

    return normalize_background(bg)


@lru_cache(maxsize=None)
def lnfac(n: int) -> float:
    return math.lgamma(n + 1.0)


def entropy_init(winlen: int) -> None:
    global ENTRAY, THEWINDOW
    ENTRAY = [0.0] * (winlen + 1)
    xw = float(winlen)
    for i in range(1, winlen + 1):
        x = i / xw
        ENTRAY[i] = -x * math.log(x) / LN2
    THEWINDOW = winlen


def composition(seq: str) -> List[int]:
    comp = [0] * 20
    aa_index = {aa: i for i, aa in enumerate(AA20)}
    for aa in seq:
        if aa in AA20_SET:
            comp[aa_index[aa]] += 1
    return comp


def state_from_comp(comp: List[int]) -> List[int]:
    counts = [c for c in comp if c > 0]
    counts.sort(reverse=True)
    return counts + [0] * (21 - len(counts))


def entropy_from_state(sv: List[int]) -> float:
    total = 0
    svmax = 0
    while svmax < len(sv) and sv[svmax] != 0:
        total += sv[svmax]
        svmax += 1

    if total == 0:
        return 0.0

    ent = 0.0
    if total == THEWINDOW:
        for j in range(svmax):
            ent += ENTRAY[sv[j]]
        return ent

    recip = 1.0 / float(total)
    for j in range(svmax):
        x = float(sv[j])
        ent += x * math.log(x * recip)
    return -ent * recip / LN2


def entropy_of_seq(seq: str) -> float:
    return entropy_from_state(state_from_comp(composition(seq)))


def normalized_complexity_bits(entropy_bits: float, length: int) -> float:
    if length <= 1:
        return 0.0
    denom = math.log2(min(20, length))
    if denom <= 0.0:
        return 0.0
    return entropy_bits / denom


def kl_divergence_from_comp(comp: List[int], bg: List[float]) -> float:
    total = sum(comp)
    if total <= 0:
        return 0.0
    totalf = float(total)
    kl = 0.0
    for i, c in enumerate(comp):
        if c <= 0:
            continue
        p = c / totalf
        q = bg[i]
        kl += p * math.log(p / q, 2.0)
    return kl


def bark_kl_of_seq(seq: str, bg: List[float]) -> float:
    return kl_divergence_from_comp(composition(seq), bg)


def score_window(seq: str) -> float:
    if MODE == "seg":
        return entropy_of_seq(seq)
    if MODE == "bark":
        return bark_kl_of_seq(seq, ACTIVE_BACKGROUND)
    raise ValueError(f"Unknown mode: {MODE}")


def is_trigger_score(value: float) -> bool:
    if value < 0:
        return False
    if MODE == "seg":
        return value <= LOCUT
    return value >= LOCUT


def breaks_extension(value: float) -> bool:
    if value < 0:
        return True
    if MODE == "seg":
        return value > HICUT
    return value < HICUT


def seqent(seq: str) -> Optional[List[float]]:
    if WINDOW > len(seq):
        return None
    H = [-1.0] * len(seq)
    first = DOWNSET
    last = len(seq) - UPSET
    for center in range(first, last + 1):
        start = center - DOWNSET
        end = center + UPSET
        winseq = seq[start:end]
        H[center] = score_window(winseq)
    return H


def findlo(i: int, limit: int, H: List[float]) -> int:
    j = i
    while j >= limit:
        if breaks_extension(H[j]):
            break
        j -= 1
    return j + 1


def findhi(i: int, limit: int, H: List[float]) -> int:
    j = i
    while j <= limit:
        if breaks_extension(H[j]):
            break
        j += 1
    return j - 1


def lnperm(sv: List[int], total: int) -> float:
    ans = lnfac(total)
    i = 0
    while i < len(sv) and sv[i] != 0:
        ans -= lnfac(sv[i])
        i += 1
    return ans


def lnass(sv: List[int]) -> float:
    ans = lnfac(20)
    if sv[0] == 0:
        return ans

    total = 20
    cls = 1
    svim1 = sv[0]
    i = 0
    while True:
        i += 1
        if i == 20:
            ans -= lnfac(cls)
            break
        svi = sv[i]
        if svi == svim1:
            cls += 1
            continue
        total -= cls
        ans -= lnfac(cls)
        if svi == 0:
            ans -= lnfac(total)
            break
        cls = 1
        svim1 = svi
    return ans


def getprob_seg(seq: str) -> float:
    comp = composition(seq)
    sv = state_from_comp(comp)
    total = sum(comp)
    return lnass(sv) + lnperm(sv, total) - float(total) * LN20


def getprob_bark(seq: str) -> float:
    comp = composition(seq)
    total = sum(comp)
    ans = lnfac(total)
    for i, c in enumerate(comp):
        if c <= 0:
            continue
        ans -= lnfac(c)
        ans += c * math.log(ACTIVE_BACKGROUND[i])
    return ans


def trim_segment(raw_seq: str, leftend: int, rightend: int) -> Tuple[int, int]:
    lend = 0
    rend = len(raw_seq) - 1
    minlen = 1
    if (len(raw_seq) - MAXTRIM) > minlen:
        minlen = len(raw_seq) - MAXTRIM

    minprob = 1.0
    for seglen in range(len(raw_seq), minlen, -1):
        for i in range(0, len(raw_seq) - seglen + 1):
            sub = raw_seq[i:i + seglen]
            prob = getprob_seg(sub) if MODE == "seg" else getprob_bark(sub)
            if prob < minprob:
                minprob = prob
                lend = i
                rend = i + seglen - 1

    leftend = leftend + lend
    rightend = rightend - (len(raw_seq) - rend - 1)
    return leftend, rightend


def segseq_recursive(seq: str, segs: List[Segment], offset: int) -> None:
    H = seqent(seq)
    if H is None:
        return

    first = DOWNSET
    last = len(seq) - UPSET
    lowlim = first
    i = first

    while i <= last:
        if is_trigger_score(H[i]):
            loi = findlo(i, lowlim, H)
            hii = findhi(i, last, H)

            leftend = loi - DOWNSET
            rightend = hii + UPSET - 1
            raw = seq[leftend:rightend + 1]

            leftend, rightend = trim_segment(raw, leftend, rightend)

            if i + UPSET - 1 < leftend:
                lend = loi - DOWNSET
                rend = leftend - 1
                leftseq = seq[lend:rend + 1]
                leftsegs: List[Segment] = []
                segseq_recursive(leftseq, leftsegs, offset + lend)
                if leftsegs:
                    segs.extend(leftsegs)

            segs.append(Segment(leftend + offset, rightend + offset))
            i = min(hii, rightend + DOWNSET)
            lowlim = i + 1
        i += 1


def mergesegs(seq: str, segs: List[Segment]) -> None:
    if OVERLAPS or not segs:
        return

    if segs[0].begin < HILENMIN:
        segs[0].begin = 0

    merged = [segs[0]]
    for nxt in segs[1:]:
        cur = merged[-1]
        if cur.end >= nxt.begin:
            cur.end = max(cur.end, nxt.end)
            continue
        gaplen = nxt.begin - cur.end - 1
        if gaplen < HILENMIN:
            cur.end = nxt.end
            continue
        merged.append(nxt)

    tail_len = len(seq) - merged[-1].end - 1
    if tail_len < HILENMIN:
        merged[-1].end = len(seq) - 1

    segs[:] = merged


def detect_segments(seq: str) -> List[Segment]:
    segs: List[Segment] = []
    segseq_recursive(seq, segs, 0)
    mergesegs(seq, segs)
    return segs


def detect_segments_with_mode_and_thresholds(
    seq: str,
    mode: str,
    k1: float,
    k2: float,
) -> List[Segment]:
    global MODE, LOCUT, HICUT

    old_mode = MODE
    old_locut = LOCUT
    old_hicut = HICUT

    MODE = mode
    LOCUT = k1
    HICUT = k2

    try:
        return detect_segments(seq)
    finally:
        MODE = old_mode
        LOCUT = old_locut
        HICUT = old_hicut


def compute_position_scores_with_mode(seq: str, mode: str) -> List[Optional[float]]:
    global MODE

    old_mode = MODE
    MODE = mode
    try:
        H = seqent(seq)
    finally:
        MODE = old_mode

    if H is None:
        return [None] * len(seq)
    return [None if x < 0 else x for x in H]


def segment_coverage(segs: List[Segment]) -> int:
    return sum(seg.end - seg.begin + 1 for seg in segs)


def compute_metrics(seq: str, segs: List[Segment]) -> Metrics:
    ge = entropy_of_seq(seq)
    gc = normalized_complexity_bits(ge, sum(composition(seq)))
    gk = bark_kl_of_seq(seq, ACTIVE_BACKGROUND)
    covered = segment_coverage(segs)
    frac = covered / len(seq) if len(seq) > 0 else 0.0
    return Metrics(
        global_entropy=ge,
        global_complexity=gc,
        global_bark_kl=gk,
        n_segments=len(segs),
        covered_residues=covered,
        covered_fraction=frac,
    )


def render_report(record: SequenceRecord, segs: List[Segment], metrics: Metrics) -> str:
    lines = []
    lines.append(f"#{record.seq_id}")
    lines.append(f"mode\t{MODE}")
    lines.append(f"window\t{WINDOW}")
    lines.append(f"trigger_cutoff\t{LOCUT:.6f}")
    lines.append(f"extension_cutoff\t{HICUT:.6f}")
    if MODE == "bark":
        lines.append(f"background\t{BACKGROUND_NAME}")
    lines.append(f"seq_length\t{len(record.seq)}")
    lines.append(f"global_entropy\t{metrics.global_entropy:.6f}")
    lines.append(f"global_complexity\t{metrics.global_complexity:.6f}")
    lines.append(f"global_bark_kl\t{metrics.global_bark_kl:.6f}")
    lines.append(f"n_segments\t{metrics.n_segments}")
    lines.append(f"covered_residues\t{metrics.covered_residues}")
    lines.append(f"covered_fraction\t{metrics.covered_fraction:.6f}")
    lines.append("start\tend\tlength\tsegment")
    if segs:
        for seg in segs:
            s = record.seq[seg.begin:seg.end + 1]
            lines.append(f"{seg.begin + 1}\t{seg.end + 1}\t{seg.end - seg.begin + 1}\t{s}")
    else:
        lines.append("NA\tNA\t0\t")
    lines.append("")
    return "\n".join(lines) + "\n\n"


def render_masked_fasta(record: SequenceRecord, segs: List[Segment]) -> str:
    chars = list(record.seq)
    for seg in segs:
        for i in range(seg.begin, seg.end + 1):
            chars[i] = "x"
    return f"{record.header}\n{wrap(''.join(chars), CHARLINE)}\n"


def render_seg_classic_layout(record: SequenceRecord, segs: List[Segment]) -> str:
    """
    Render the historical SEG classical layout.
    """
    CHUNK = 30
    HIGH_CONT = " " * 41

    def coord_field(start1: int, end1: int) -> str:
        s1 = str(start1)
        s2 = str(end1)
        lead = max(1, 5 - len(s1))
        trail = max(1, 5 - len(s2))
        return (" " * lead) + f"{s1}-{s2}" + (" " * trail)

    def emit_high(start0: int, end0: int) -> List[str]:
        if start0 > end0:
            return []
        seq = record.seq[start0:end0 + 1].upper()
        first = seq[:CHUNK]
        out = [(" " * 30) + coord_field(start0 + 1, end0 + 1) + first]
        for i in range(CHUNK, len(seq), CHUNK):
            out.append(HIGH_CONT + seq[i:i + CHUNK])
        return out

    def emit_low(start0: int, end0: int) -> List[str]:
        if start0 > end0:
            return []
        seq = record.seq[start0:end0 + 1].lower()
        out = [f"{seq[:CHUNK]:>30}{coord_field(start0 + 1, end0 + 1)}"]
        for i in range(CHUNK, len(seq), CHUNK):
            out.append(f"{seq[i:i + CHUNK]:>30}")
        return out

    lines = [record.header, ""]
    cursor = 0
    for seg in segs:
        if cursor < seg.begin:
            lines.extend(emit_high(cursor, seg.begin - 1))
        lines.extend(emit_low(seg.begin, seg.end))
        cursor = seg.end + 1
    if cursor < len(record.seq):
        lines.extend(emit_high(cursor, len(record.seq) - 1))
    if len(record.seq) == 0:
        lines.append("")
    lines.append("")
    return "\n".join(lines) + "\n"


def mask_segments_lower(seq: str, segs: List[Segment]) -> str:
    chars = ["-"] * len(seq)
    for seg in segs:
        for i in range(seg.begin, seg.end + 1):
            chars[i] = seq[i].lower()
    return "".join(chars)


def combine_mask_lines(seq: str, line1: str, line2: str, mode: str) -> str:
    out: List[str] = []
    for i, aa in enumerate(seq):
        a = line1[i] != "-"
        b = line2[i] != "-"
        if mode == "overlap":
            keep = a and b
        elif mode == "union":
            keep = a or b
        else:
            raise ValueError(f"Unknown combine mode: {mode}")
        out.append(aa.lower() if keep else "-")
    return "".join(out)


def render_seg_bark_simple(record: SequenceRecord, args: argparse.Namespace) -> str:
    seg_k1 = args.seg_k1
    seg_k2 = args.seg_k2

    bark_k1 = args.bark_k1
    bark_k2 = args.bark_k2

    seg_segs = detect_segments_with_mode_and_thresholds(record.seq, "seg", seg_k1, seg_k2)
    bark_segs = detect_segments_with_mode_and_thresholds(record.seq, "bark", bark_k1, bark_k2)

    seg_line = mask_segments_lower(record.seq, seg_segs)
    bark_line = mask_segments_lower(record.seq, bark_segs)
    overlap_line = combine_mask_lines(record.seq, seg_line, bark_line, "overlap")
    union_line = combine_mask_lines(record.seq, seg_line, bark_line, "union")

    return (
        f"{record.header}\n"
        f"{record.seq}\n"
        f"#SEG K1={seg_k1:.6f} K2={seg_k2:.6f}\n"
        f"{seg_line}\n"
        f"#BARK K1={bark_k1:.6f} K2={bark_k2:.6f}\n"
        f"{bark_line}\n"
        f"#SEG and BARK SEG_K1={seg_k1:.6f} SEG_K2={seg_k2:.6f} "
        f"BARK_K1={bark_k1:.6f} BARK_K2={bark_k2:.6f}\n"
        f"{overlap_line}\n"
        f"{union_line}\n\n"
    )


def render_seg_bark_residue_scores(record: SequenceRecord, args: argparse.Namespace) -> str:
    seg_scores = compute_position_scores_with_mode(record.seq, "seg")
    bark_scores = compute_position_scores_with_mode(record.seq, "bark")

    lines = [
        record.header,
        (
            f"# SEG and BARK SEG_K1={args.seg_k1:.6f} SEG_K2={args.seg_k2:.6f} "
            f"BARK_K1={args.bark_k1:.6f} BARK_K2={args.bark_k2:.6f}"
        ),
    ]

    for i, aa in enumerate(record.seq, start=1):
        seg_s = "NA" if seg_scores[i - 1] is None else f"{seg_scores[i - 1]:.6f}"
        bark_s = "NA" if bark_scores[i - 1] is None else f"{bark_scores[i - 1]:.6f}"
        lines.append(f"{i} {aa} {seg_s} {bark_s}")

    return "\n".join(lines) + "\n\n"


def iter_window_rows(record: SequenceRecord) -> Iterable[List[str]]:
    H = seqent(record.seq)
    if H is None:
        return

    ge = entropy_of_seq(record.seq)
    gc = normalized_complexity_bits(ge, sum(composition(record.seq)))
    gk = bark_kl_of_seq(record.seq, ACTIVE_BACKGROUND)

    first = DOWNSET
    last = len(record.seq) - UPSET

    for center in range(first, last + 1):
        start0 = center - DOWNSET
        end0 = center + UPSET - 1
        win = record.seq[start0:end0 + 1]
        we = entropy_of_seq(win)
        wc = normalized_complexity_bits(we, sum(composition(win)))
        wk = bark_kl_of_seq(win, ACTIVE_BACKGROUND)
        active_score = H[center]
        yield [
            record.seq_id,
            str(len(record.seq)),
            f"{ge:.6f}",
            f"{gc:.6f}",
            f"{gk:.6f}",
            str(start0 + 1),
            str(end0 + 1),
            win,
            f"{we:.6f}",
            f"{wc:.6f}",
            f"{wk:.6f}",
            MODE,
            f"{active_score:.6f}",
        ]


def primary_extension(output_format: str) -> str:
    if output_format == "report":
        return "txt"
    if output_format == "masked":
        return "fasta"
    if output_format == "window-table":
        return "tsv"
    if output_format == "seg-classic":
        return "seg.out"
    if output_format == "seg-bark-simple":
        return "txt"
    if output_format == "seg-bark-residue-scores":
        return "txt"
    return "out"


def build_primary_output(
    record: SequenceRecord,
    segs: List[Segment],
    metrics: Metrics,
    output_format: str,
    args: argparse.Namespace,
) -> str:
    if output_format == "report":
        return render_report(record, segs, metrics)
    if output_format == "masked":
        return render_masked_fasta(record, segs)
    if output_format == "seg-classic":
        return render_seg_classic_layout(record, segs)
    if output_format == "seg-bark-simple":
        return render_seg_bark_simple(record, args)
    if output_format == "seg-bark-residue-scores":
        return render_seg_bark_residue_scores(record, args)
    raise ValueError("window-table must be handled separately")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Unified SEG + BARK detector",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument("fasta", help="input FASTA file")
    parser.add_argument("W", nargs="?", type=int, default=12, help="window size")
    parser.add_argument("K1", nargs="?", type=float, default=None, help="trigger threshold for the selected --mode")
    parser.add_argument("K2", nargs="?", type=float, default=None, help="extension threshold for the selected --mode")

    parser.add_argument(
        "--mode",
        choices=["seg", "bark"],
        default="seg",
        help="Detection mode",
    )

    parser.add_argument(
        "--output-format",
        choices=["report", "masked", "window-table", "seg-classic", "seg-bark-simple", "seg-bark-residue-scores"],
        default="report",
        help="Primary output format",
    )

    parser.add_argument(
        "--seg-k1",
        type=float,
        default=2.2,
        help="SEG trigger threshold for the simple SEG/BARK comparison output. In SEG mode, windows with score <= K1 trigger detection of a low-complexity region. Default: 2.2.",
    )
    parser.add_argument(
        "--seg-k2",
        type=float,
        default=2.5,
        help="SEG extension threshold for the simple SEG/BARK comparison output. In SEG mode, a detected region is extended while neighboring windows remain <= K2. Default: 2.5.",
    )
    parser.add_argument(
        "--bark-k1",
        type=float,
        default=1.7,
        help="BARK trigger threshold for the simple SEG/BARK comparison output. In BARK mode, windows with score >= K1 trigger detection of a low-complexity/compositionally biased region. Default: 1.7.",
    )
    parser.add_argument(
        "--bark-k2",
        type=float,
        default=1.7,
        help="BARK extension threshold for the simple SEG/BARK comparison output. In BARK mode, a detected region is extended while neighboring windows remain >= K2. Default: 1.7.",
    )

    parser.add_argument(
        "-o", "--per-sequence-dir",
        default=None,
        help="Write one primary output file per sequence in this directory",
    )

    parser.add_argument(
        "--output",
        default=None,
        help="Single primary output file; default is stdout if --per-sequence-dir is not used",
    )

    parser.add_argument(
        "--segments-out",
        default=None,
        help="Global TSV output for detected segments",
    )

    parser.add_argument(
        "--summary-out",
        default=None,
        help="Global TSV output for per-sequence summary",
    )

    parser.add_argument(
        "--background-out",
        default=None,
        help="Write the effective BARK background to a TSV file",
    )

    parser.add_argument(
        "--background-tsv",
        default=None,
        help="TSV file containing amino-acid frequencies for BARK",
    )

    parser.add_argument(
        "-m",
        type=int,
        default=0,
        help="Minimum high-complexity linker length; shorter gaps are merged",
    )

    parser.add_argument(
        "--allow-overlap",
        action="store_true",
        help="Keep overlapping detected segments; do not merge",
    )

    parser.add_argument(
        "-t",
        type=int,
        default=100,
        help="Maximum trim length",
    )

    parser.add_argument(
        "-c",
        type=int,
        default=60,
        help="Characters per line in masked FASTA output",
    )

    parser.add_argument(
        "--strict-aa",
        action="store_true",
        help="Fail if a sequence contains anything other than the 20 standard amino acids",
    )

    args = parser.parse_args()

    if args.seg_k1 > args.seg_k2:
        parser.error("--seg-k1 must be <= --seg-k2 for SEG")

    if args.bark_k2 > args.bark_k1:
        parser.error("--bark-k2 must be <= --bark-k1 for BARK")

    return args


def validate_sequence(record: SequenceRecord, strict: bool) -> None:
    bad = sorted(set(record.seq) - AA20_SET)
    if bad and strict:
        raise ValueError(
            f"Sequence {record.seq_id} contains non-standard residues: {','.join(bad)}"
        )


def write_background(path: str) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("aa\tnormalized_frequency\n")
        for aa, p in zip(AA20, ACTIVE_BACKGROUND):
            fh.write(f"{aa}\t{p:.10f}\n")


def configure_runtime(args: argparse.Namespace) -> None:
    global WINDOW, LOCUT, HICUT, DOWNSET, UPSET, HILENMIN, OVERLAPS, MAXTRIM, CHARLINE
    global MODE, ACTIVE_BACKGROUND, BACKGROUND_NAME

    WINDOW = args.W
    MODE = args.mode

    if MODE == "seg":
        LOCUT = 2.2 if args.K1 is None else args.K1
        HICUT = 2.5 if args.K2 is None else args.K2
        if LOCUT > HICUT:
            HICUT = LOCUT
    else:
        LOCUT = 1.0 if args.K1 is None else args.K1
        HICUT = 0.7 if args.K2 is None else args.K2
        if HICUT > LOCUT:
            HICUT = LOCUT

    DOWNSET = (WINDOW + 1) // 2 - 1
    UPSET = WINDOW - DOWNSET
    HILENMIN = args.m
    OVERLAPS = args.allow_overlap
    MAXTRIM = args.t
    CHARLINE = args.c

    if args.background_tsv is not None:
        bg = load_background_tsv(args.background_tsv)
        ACTIVE_BACKGROUND = [bg[aa] for aa in AA20]
        BACKGROUND_NAME = args.background_tsv
    else:
        bg = normalize_background(DEFAULT_BACKGROUND_DICT)
        ACTIVE_BACKGROUND = [bg[aa] for aa in AA20]
        BACKGROUND_NAME = "builtin_swissprot_like"

    entropy_init(WINDOW)


def main() -> None:
    args = parse_args()
    configure_runtime(args)

    if args.background_out is not None:
        write_background(args.background_out)

    records = list(read_fasta(args.fasta))

    seg_fh = None
    if args.segments_out:
        seg_fh = open(args.segments_out, "w", encoding="utf-8")
        seg_fh.write("seq_id\tmode\tstart\tend\tlength\tsegment\n")

    sum_fh = None
    if args.summary_out:
        sum_fh = open(args.summary_out, "w", encoding="utf-8")
        sum_fh.write(
            "seq_id\tmode\tseq_length\tglobal_entropy\tglobal_complexity\tglobal_bark_kl\t"
            "n_segments\tcovered_residues\tcovered_fraction\n"
        )

    primary_single_fh = None
    if args.output is not None and args.per_sequence_dir is None:
        primary_single_fh = open(args.output, "w", encoding="utf-8")

    if args.per_sequence_dir is not None:
        Path(args.per_sequence_dir).mkdir(parents=True, exist_ok=True)

    wrote_window_header_to_single = False

    try:
        for record in records:
            validate_sequence(record, args.strict_aa)

            segs = detect_segments(record.seq)
            metrics = compute_metrics(record.seq, segs)

            if seg_fh is not None:
                for seg in segs:
                    s = record.seq[seg.begin:seg.end + 1]
                    seg_fh.write(
                        f"{record.seq_id}\t{MODE}\t{seg.begin + 1}\t{seg.end + 1}\t{seg.end - seg.begin + 1}\t{s}\n"
                    )

            if sum_fh is not None:
                sum_fh.write(
                    f"{record.seq_id}\t{MODE}\t{len(record.seq)}\t"
                    f"{metrics.global_entropy:.6f}\t{metrics.global_complexity:.6f}\t{metrics.global_bark_kl:.6f}\t"
                    f"{metrics.n_segments}\t{metrics.covered_residues}\t{metrics.covered_fraction:.6f}\n"
                )

            if args.output_format == "window-table":
                header = (
                    "seq_id\tseq_length\tglobal_entropy\tglobal_complexity\tglobal_bark_kl\t"
                    "window_start\twindow_end\twindow_seq\twindow_entropy\twindow_complexity\t"
                    "window_bark_kl\tscore_mode\twindow_active_score\n"
                )

                rows = ["\t".join(r) for r in iter_window_rows(record)]
                content = header + "\n".join(rows) + ("\n" if rows else "")

                if args.per_sequence_dir is not None:
                    outpath = Path(args.per_sequence_dir) / f"{safe_name(record.seq_id)}.{MODE}.window_table.tsv"
                    with open(outpath, "w", encoding="utf-8") as fh:
                        fh.write(content)
                else:
                    target = primary_single_fh if primary_single_fh is not None else sys.stdout
                    if not wrote_window_header_to_single:
                        target.write(header)
                        wrote_window_header_to_single = True
                    for r in iter_window_rows(record):
                        target.write("\t".join(r) + "\n")

            else:
                content = build_primary_output(record, segs, metrics, args.output_format, args)
                if args.per_sequence_dir is not None:
                    if args.output_format == "seg-classic":
                        if MODE == "seg":
                            filename = f"{safe_name(record.seq_id)}.seg.out"
                        else:
                            filename = f"{safe_name(record.seq_id)}.bark.seg.out"
                        outpath = Path(args.per_sequence_dir) / filename
                    elif args.output_format == "seg-bark-simple":
                        filename = f"{safe_name(record.seq_id)}.seg_bark_simple.txt"
                        outpath = Path(args.per_sequence_dir) / filename
                    elif args.output_format == "seg-bark-residue-scores":
                        filename = f"{safe_name(record.seq_id)}.seg_bark_residue_scores.txt"
                        outpath = Path(args.per_sequence_dir) / filename
                    else:
                        ext = primary_extension(args.output_format)
                        outpath = Path(args.per_sequence_dir) / f"{safe_name(record.seq_id)}.{MODE}.{ext}"
                    with open(outpath, "w", encoding="utf-8") as fh:
                        fh.write(content)
                else:
                    target = primary_single_fh if primary_single_fh is not None else sys.stdout
                    target.write(content)

    finally:
        if seg_fh is not None:
            seg_fh.close()
        if sum_fh is not None:
            sum_fh.close()
        if primary_single_fh is not None:
            primary_single_fh.close()


if __name__ == "__main__":
    main()
