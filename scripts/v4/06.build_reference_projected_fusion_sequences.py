#!/usr/bin/env python3
"""Build defensible reference-projected sequences for HC fusion isoforms.

Revision 4 adds evidence-constrained rescue for internal alignment block
boundaries, reproducible extended anchors, fuzzy core splice chains, terminal
read truncation, and non-competing extra alignments.  The original strict run
should be retained as a baseline and revision 2 written to a new output folder.

This program deliberately does *not* reconstruct the lost CTAT ``LR-FI_targets.fa``
and does not use an unconstrained whole-read POA as the database sequence.  For
each high-confidence (HC) sample/isoform call it:

1. recovers the exact raw reads assigned to the local CTAT-LR isoform;
2. maps only those retained fusion reads to GRCh38 with minimap2;
3. requires one alignment anchored at each expected genomic breakpoint;
4. requires coherent transcript orientation and a single left-to-right junction;
5. chooses the modal genomic splice chain and a median-boundary medoid read;
6. extracts the corresponding exon blocks from GRCh38 and concatenates the two
   partners exactly once.

The main FASTA therefore contains reference-projected, observed-span sequences.
Sample variants and unsupported insertions are intentionally not invented.  Every
decision is recorded in gzip-compressed audit tables.  Per-sample checkpoints make
large runs resumable.

Fusion reads must be mapped without a fixed transcript-strand option.  A
strand-forced minimap2 invocation (for example ``-uf``) is inappropriate for
an inversion fusion such as EML4--ALK: its two genomic partners legitimately
map on opposite reference strands.  Mapping remains splice-aware, while the
per-partner orientation checks below decide whether the two split alignments
are transcript coherent.

For a strictly anchored alignment, the declared CTAT breakpoint remains the
sequence-projection boundary.  A nearest CIGAR block boundary is evidence that
the read supports that breakpoint, not a licence to replace it by one or two
bases.  Such a replacement can manufacture a frame shift at a coding fusion
junction.  Only a reproducible *extended* anchor rescue is allowed to change
the projected breakpoint.

Only minimap2 is required externally.  Reference extraction uses a pure-Python
FASTA index reader; an existing ``.fai`` is required (create once with
``samtools faidx hg38.fa``).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


csv.field_size_limit(100_000_000)
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
ATTR_RE = re.compile(r'\s*([^;\s]+)\s+"([^"]*)"\s*;?')

ISOFORM_FIELDS = [
    "sample_id", "feature_id", "nr_isoform_id", "fusion_name", "left_gene",
    "right_gene", "left_breakpoint", "right_breakpoint", "splice_type",
    "projected_left_breakpoint", "projected_right_breakpoint",
    "declared_support_reads", "mapped_support_reads", "clean_support_reads",
    "modal_chain_support_reads", "modal_chain_fraction", "sequence_class",
    "projection_method", "sequence_length", "chosen_raw_id", "median_alignment_identity",
    "left_blocks", "right_blocks", "exon_chain_signature", "status", "reason",
]

READ_FIELDS = [
    "sample_id", "nr_isoform_id", "raw_id", "left_breakpoint", "right_breakpoint",
    "left_candidate_count", "right_candidate_count", "orientation_state",
    "left_anchor_distance", "right_anchor_distance", "left_aligned_query_bases",
    "right_aligned_query_bases", "alignment_identity", "left_anchor_method",
    "right_anchor_method", "left_observed_anchor", "right_observed_anchor",
    "chain_signature", "status", "reason", "warning",
]


def open_text(path: Path, mode: str = "rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8", newline="")
    return path.open(mode.replace("t", ""), encoding="utf-8", newline="")


def clean(value) -> str:
    return "" if value is None else str(value).strip()


def split_ids(value: str) -> list[str]:
    return [x for x in re.split(r"[,;]", clean(value)) if x]


def parse_attrs(text: str) -> dict[str, str]:
    return {m.group(1): m.group(2) for m in ATTR_RE.finditer(text)}


def locate(core: Path, sample: str, stem: str) -> Path | None:
    for name in (f"{sample}.{stem}", stem, f"{sample}.{stem}.gz", f"{stem}.gz"):
        path = core / name
        if path.is_file():
            return path
    return None


def parse_breakpoint(value: str) -> tuple[str, int, str]:
    chrom, pos, strand = clean(value).rsplit(":", 2)
    return chrom, int(pos.replace(",", "")), strand


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def wrap(seq: str, width: int = 80):
    for i in range(0, len(seq), width):
        yield seq[i:i + width]


def median_int(values: list[int]) -> int:
    return int(round(statistics.median(values)))


class FastaIndex:
    """Small random-access reader for an uncompressed indexed FASTA."""

    def __init__(self, fasta: Path):
        self.fasta = fasta
        fai = Path(str(fasta) + ".fai")
        if not fai.is_file():
            raise FileNotFoundError(
                f"Missing FASTA index: {fai}. Create it with: samtools faidx {fasta}"
            )
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with fai.open(encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 5:
                    self.index[fields[0]] = tuple(map(int, fields[1:5]))
        self.handle = fasta.open("rb")

    def close(self):
        self.handle.close()

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        if chrom not in self.index:
            alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
            if alt not in self.index:
                raise KeyError(f"Reference contig not found: {chrom}")
            chrom = alt
        length, offset, line_bases, line_width = self.index[chrom]
        start0, end0 = max(0, start0), min(length, end0)
        if end0 <= start0:
            return ""
        start_byte = offset + (start0 // line_bases) * line_width + start0 % line_bases
        end_byte = offset + ((end0 - 1) // line_bases) * line_width + (end0 - 1) % line_bases + 1
        self.handle.seek(start_byte)
        return re.sub(rb"\s+", b"", self.handle.read(end_byte - start_byte)).decode().upper()


@dataclass(frozen=True)
class SamRecord:
    qname: str
    flag: int
    rname: str
    pos1: int
    mapq: int
    cigar: str
    tags: dict[str, str]

    @property
    def reverse(self) -> bool:
        return bool(self.flag & 16)

    @property
    def secondary(self) -> bool:
        return bool(self.flag & 256)

    @property
    def supplementary(self) -> bool:
        return bool(self.flag & 2048)


@dataclass(frozen=True)
class ParsedAlignment:
    record: SamRecord
    blocks: tuple[tuple[int, int], ...]  # zero-based, half-open reference blocks
    query_aligned: int
    identity: float
    score: int


def parse_cigar(record: SamRecord) -> ParsedAlignment:
    ref = record.pos1 - 1
    blocks: list[tuple[int, int]] = []
    block_start = ref
    query_aligned = 0
    denom = 0
    for number, op in CIGAR_RE.findall(record.cigar):
        n = int(number)
        if op in "M=X":
            ref += n; query_aligned += n; denom += n
        elif op == "I":
            query_aligned += n; denom += n
        elif op == "D":
            ref += n; denom += n
        elif op == "N":
            if ref > block_start:
                blocks.append((block_start, ref))
            ref += n; block_start = ref
        elif op == "S":
            pass
        elif op in "HP":
            pass
    if ref > block_start:
        blocks.append((block_start, ref))
    nm = int(record.tags.get("NM", "0") or 0)
    identity = max(0.0, 1.0 - nm / max(1, denom))
    score = int(record.tags.get("AS", str(query_aligned - nm)) or 0)
    return ParsedAlignment(record, tuple(blocks), query_aligned, identity, score)


def read_sam(path: Path) -> dict[str, list[ParsedAlignment]]:
    grouped: dict[str, list[ParsedAlignment]] = defaultdict(list)
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 11 or f[2] == "*" or f[5] == "*":
                continue
            flag = int(f[1])
            if flag & 4 or flag & 256:
                continue
            tags = {}
            for item in f[11:]:
                bits = item.split(":", 2)
                if len(bits) == 3:
                    tags[bits[0]] = bits[2]
            rec = SamRecord(f[0], flag, f[2], int(f[3]), int(f[4]), f[5], tags)
            grouped[rec.qname].append(parse_cigar(rec))
    return grouped


def contig_equal(a: str, b: str) -> bool:
    return a.removeprefix("chr") == b.removeprefix("chr")


def anchor_metrics(aln: ParsedAlignment, bp: tuple[str, int, str], side: str) -> tuple[int, int, int]:
    """Return whole-alignment distance, nearest block-boundary distance and coordinate.

    A fusion junction can be internal to one spliced SAM record, especially for
    intrachromosomal/read-through events.  Treating only the overall alignment
    start/end as an anchor caused systematic false negatives in revision 1.
    """
    _, pos1, strand = bp
    start1 = min(x[0] for x in aln.blocks) + 1
    end1 = max(x[1] for x in aln.blocks)
    if side == "left":
        observed = end1 if strand == "+" else start1
        boundaries = [end if strand == "+" else start + 1 for start, end in aln.blocks]
    else:
        observed = start1 if strand == "+" else end1
        boundaries = [start + 1 if strand == "+" else end for start, end in aln.blocks]
    nearest = min(boundaries, key=lambda x: (abs(x - pos1), x))
    return abs(observed - pos1), abs(nearest - pos1), nearest


def anchor_distance(aln: ParsedAlignment, bp: tuple[str, int, str], side: str) -> int:
    return anchor_metrics(aln, bp, side)[1]


def anchor_method(aln: ParsedAlignment, bp: tuple[str, int, str], side: str,
                  strict_tolerance: int) -> str:
    whole, block, _ = anchor_metrics(aln, bp, side)
    if whole <= strict_tolerance:
        return "STRICT_ALIGNMENT_END"
    if block <= strict_tolerance:
        return "INTERNAL_BLOCK_BOUNDARY_RESCUE"
    return "EXTENDED_BLOCK_BOUNDARY_RESCUE"


def orientation_state(aln: ParsedAlignment, gene_strand: str) -> int:
    return int(aln.record.reverse) ^ int(gene_strand == "-")


def candidate_alignments(
    alignments: list[ParsedAlignment], bp: tuple[str, int, str], side: str,
    anchor_tolerance: int, min_mapq: int, min_side_bases: int,
) -> list[ParsedAlignment]:
    chrom, _, _ = bp
    result = []
    for aln in alignments:
        if not aln.blocks or not contig_equal(aln.record.rname, chrom):
            continue
        if aln.record.mapq < min_mapq or aln.query_aligned < min_side_bases:
            continue
        if anchor_distance(aln, bp, side) <= anchor_tolerance:
            result.append(aln)
    return sorted(
        result,
        key=lambda x: (anchor_distance(x, bp, side), -x.score, -x.record.mapq, -x.identity, -x.query_aligned),
    )


def ambiguous(candidates: list[ParsedAlignment], ratio: float) -> bool:
    if len(candidates) < 2:
        return False
    first, second = candidates[:2]
    return second.score >= first.score * ratio and second.blocks != first.blocks


def trim_blocks(aln: ParsedAlignment, bp: tuple[str, int, str], side: str) -> tuple[tuple[int, int], ...]:
    """Take the transcript-contiguous side of the nearest breakpoint block.

    This is essential when one intrachromosomal SAM record spans both partners:
    coordinate-wide filtering can accidentally copy partner-B blocks into the
    partner-A sequence (or vice versa).
    """
    _, pos1, strand = bp
    p0 = pos1 - 1
    ordered = list(transcript_order(aln.blocks, strand))
    if side == "left":
        boundaries = [end if strand == "+" else start + 1 for start, end in ordered]
    else:
        boundaries = [start + 1 if strand == "+" else end for start, end in ordered]
    index = min(range(len(ordered)), key=lambda i: (abs(boundaries[i] - pos1), i))
    out = ordered[:index + 1] if side == "left" else ordered[index:]
    out = list(out)
    start, end = out[-1] if side == "left" else out[0]
    if side == "left":
        out[-1] = (start, min(end, pos1)) if strand == "+" else (max(start, p0), end)
    else:
        out[0] = (max(start, p0), end) if strand == "+" else (start, min(end, pos1))
    return tuple((a, b) for a, b in out if b > a)


def transcript_order(blocks: tuple[tuple[int, int], ...], strand: str) -> tuple[tuple[int, int], ...]:
    return tuple(sorted(blocks, reverse=(strand == "-")))


def internal_junctions(blocks: tuple[tuple[int, int], ...], strand: str) -> tuple[tuple[int, int], ...]:
    ordered = transcript_order(blocks, strand)
    result = []
    for prev, nxt in zip(ordered, ordered[1:]):
        if strand == "+":
            result.append((prev[1], nxt[0] + 1))
        else:
            result.append((prev[0] + 1, nxt[1]))
    return tuple(result)


def chain_signature(left, right, left_bp, right_bp) -> str:
    lj = internal_junctions(left, left_bp[2])
    rj = internal_junctions(right, right_bp[2])
    return "L:" + ",".join(f"{a}>{b}" for a, b in lj) + "|F|R:" + ",".join(f"{a}>{b}" for a, b in rj)


def junction_equal(a: tuple[int, int], b: tuple[int, int], tolerance: int) -> bool:
    return abs(a[0] - b[0]) <= tolerance and abs(a[1] - b[1]) <= tolerance


def contiguous_subset(shorter, longer, tolerance: int) -> bool:
    """Whether one junction chain is a terminally truncated part of another."""
    if not shorter:
        return True
    if len(shorter) > len(longer):
        return False
    width = len(shorter)
    return any(
        all(junction_equal(x, y, tolerance) for x, y in zip(shorter, longer[start:start + width]))
        for start in range(len(longer) - width + 1)
    )


def chain_compatible(a, b, tolerance: int) -> bool:
    """Compare core left/right chains while allowing fuzzy sites and truncated ends."""
    return (
        contiguous_subset(a[0], b[0], tolerance) or contiguous_subset(b[0], a[0], tolerance)
    ) and (
        contiguous_subset(a[1], b[1], tolerance) or contiguous_subset(b[1], a[1], tolerance)
    )


def cluster_compatible_chains(reads: list[dict], tolerance: int) -> list[dict]:
    """Greedy longest-core clustering; representatives retain maximal structure."""
    ordered = sorted(
        reads,
        key=lambda r: (len(r["junctions"][0]) + len(r["junctions"][1]), r["aligned"], r["raw_id"]),
        reverse=True,
    )
    clusters: list[dict] = []
    for read in ordered:
        compatible = [c for c in clusters if chain_compatible(read["junctions"], c["representative"]["junctions"], tolerance)]
        if compatible:
            best = max(compatible, key=lambda c: (
                len(c["members"]),
                len(c["representative"]["junctions"][0]) + len(c["representative"]["junctions"][1]),
            ))
            best["members"].append(read)
        else:
            clusters.append({"representative": read, "members": [read]})
    return sorted(clusters, key=lambda c: (len(c["members"]), len(c["representative"]["chain"])), reverse=True)


def serialize_blocks(chrom: str, blocks, strand: str) -> str:
    return ";".join(f"{chrom}:{a + 1}-{b}:{strand}" for a, b in transcript_order(blocks, strand))


def projected_sequence(ref: FastaIndex, chrom: str, blocks, strand: str) -> str:
    pieces = []
    for start, end in transcript_order(blocks, strand):
        seq = ref.fetch(chrom, start, end)
        pieces.append(revcomp(seq) if strand == "-" else seq)
    return "".join(pieces)


def load_hc(path: Path) -> dict[str, list[dict[str, str]]]:
    result: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open_text(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if clean(row.get("feature_level")) not in ("", "isoform"):
                continue
            if clean(row.get("main_analysis_eligible_after_step01")).upper() == "FALSE":
                continue
            # Step 01 stores genomic coordinates inside breakpoint_id/event_id,
            # rather than duplicating them into separate columns.
            if not clean(row.get("left_breakpoint")) or not clean(row.get("right_breakpoint")):
                parts = clean(row.get("breakpoint_id") or row.get("event_id")).split("|")
                if len(parts) >= 5:
                    row["left_breakpoint"], row["right_breakpoint"] = parts[3], parts[4]
            result[clean(row.get("sample_id"))].append(row)
    return result


def load_nr_metadata(path: Path) -> list[dict[str, str]]:
    with open_text(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def breakpoint_close(a: str, b: str, tolerance: int) -> bool:
    try:
        ca, pa, sa = parse_breakpoint(a); cb, pb, sb = parse_breakpoint(b)
        return contig_equal(ca, cb) and sa == sb and abs(pa - pb) <= tolerance
    except Exception:
        return False


def match_hc_to_nr(hc: dict[str, str], nr_rows: list[dict[str, str]],
                   breakpoint_tolerance: int = 5) -> tuple[dict[str, str] | None, str]:
    if hc.get("local_nr_id"):
        exact = [r for r in nr_rows if r["nr_isoform_id"] == hc["local_nr_id"]]
        return (exact[0], "") if len(exact) == 1 else (None, "NO_UNIQUE_NR_MATCH")
    fields = ("fusion_name", "left_breakpoint", "right_breakpoint", "splice_type", "internal_junction_chain")
    candidates = [r for r in nr_rows if all(clean(r.get(k)) == clean(hc.get(k)) for k in fields)]
    if len(candidates) == 1:
        return candidates[0], ""
    # Legacy runs can differ only in the synthetic-coordinate chain spelling.
    core = ("fusion_name", "left_breakpoint", "right_breakpoint", "splice_type")
    candidates = [r for r in nr_rows if all(clean(r.get(k)) == clean(hc.get(k)) for k in core)]
    if len(candidates) == 1:
        return candidates[0], "CHAIN_TEXT_DIFFERED"
    fuzzy = [
        r for r in nr_rows
        if clean(r.get("fusion_name")) == clean(hc.get("fusion_name"))
        and clean(r.get("splice_type")) == clean(hc.get("splice_type"))
        and breakpoint_close(r.get("left_breakpoint", ""), hc.get("left_breakpoint", ""), breakpoint_tolerance)
        and breakpoint_close(r.get("right_breakpoint", ""), hc.get("right_breakpoint", ""), breakpoint_tolerance)
    ]
    if len(fuzzy) == 1:
        return fuzzy[0], "FUZZY_NR_BREAKPOINT_MATCH"
    return None, "NO_UNIQUE_NR_MATCH" if candidates or fuzzy else "NO_NR_MATCH"


def load_support(path: Path) -> dict[str, list[str]]:
    result = {}
    with open_text(path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            result[clean(row.get("nr_isoform_id"))] = split_ids(row.get("support_raw_ids", ""))
    return result


def run_minimap2(exe: str, index: Path, reads: Path, sam: Path, threads: int):
    sam.parent.mkdir(parents=True, exist_ok=True)
    tmp = sam.with_suffix(sam.suffix + ".tmp")
    # Do not use -uf/-ur here.  Fusion RNA can connect partners on opposite
    # genomic strands, so a single global transcript-strand assumption loses
    # a legitimate split alignment (notably the 5' EML4 segment in EML4--ALK).
    cmd = [exe, "-ax", "splice:hq", "--secondary=no", "--cs=long", "-t", str(threads), str(index), str(reads)]
    with tmp.open("wb") as out:
        proc = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE)
    if proc.returncode:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"minimap2 failed ({proc.returncode}): {proc.stderr.decode(errors='replace')[-4000:]}")
    os.replace(tmp, sam)


def file_signature(paths: list[Path], settings: dict) -> str:
    h = hashlib.sha256(json.dumps(settings, sort_keys=True).encode())
    for path in paths:
        st = path.stat()
        h.update(f"{path.resolve()}|{st.st_size}|{st.st_mtime_ns}".encode())
    return h.hexdigest()


def checkpoint_signature(sample: str, hc_rows: list[dict], paths: list[Path], args) -> str:
    settings = {
        "algorithm_revision": 4,
        "sample": sample,
        "hc_rows": hc_rows,
        "reference_fasta": str(args.reference_fasta.resolve()),
        "reference_index": str(args.reference_index.resolve()),
        "anchor_tolerance": args.anchor_tolerance,
        "extended_anchor_tolerance": args.extended_anchor_tolerance,
        "extended_anchor_min_reads": args.extended_anchor_min_reads,
        "junction_cluster_tolerance": args.junction_cluster_tolerance,
        "extra_alignment_score_ratio": args.extra_alignment_score_ratio,
        "nr_breakpoint_tolerance": args.nr_breakpoint_tolerance,
        "min_mapq": args.min_mapq,
        "min_side_bases": args.min_side_bases,
        "min_identity": args.min_identity,
        "ambiguity_score_ratio": args.ambiguity_score_ratio,
        "min_modal_chain_fraction": args.min_modal_chain_fraction,
        "hq_min_reads": args.hq_min_reads,
        "hq_min_modal_fraction": args.hq_min_modal_fraction,
        "hq_min_identity": args.hq_min_identity,
    }
    return file_signature(paths + [args.reference_fasta, Path(str(args.reference_fasta) + ".fai")], settings)


def write_tsv(path: Path, fields: list[str], rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)


def process_sample(sample: str, hc_rows: list[dict], args, ref: FastaIndex) -> tuple[list[dict], list[dict], list[tuple[str, str]]]:
    core = args.metadata_root / sample / "core"
    nr_path = locate(core, sample, "fusion_isoforms.nr_metadata.tsv")
    support_path = locate(core, sample, "fusion_isoform_read_support.tsv")
    reads_path = locate(core, sample, "fusion_isoforms.raw_reads.fa")
    if not all((nr_path, support_path, reads_path)):
        missing = [name for name, p in (("nr_metadata", nr_path), ("support", support_path), ("raw_reads", reads_path)) if not p]
        return ([{"sample_id": sample, "status": "FAILED", "reason": "MISSING_INPUT:" + ",".join(missing)}], [], [])

    checkpoint = args.output_dir / "checkpoints" / sample
    checkpoint.mkdir(parents=True, exist_ok=True)
    sam_path = checkpoint / f"{sample}.fusion_reads.hg38.sam"
    settings = {
        "algorithm_revision": 4,
        "minimap2": args.minimap2,
        "index": str(args.reference_index),
        "threads": args.threads,
        "strand_mode": "unconstrained_for_chimeric_fusion_reads",
        "projection_boundary": "declared_breakpoint_unless_extended_rescue",
    }
    sig = file_signature([reads_path, args.reference_index], settings)
    sig_path = checkpoint / "alignment.signature"
    if not sam_path.is_file() or not sig_path.is_file() or sig_path.read_text().strip() != sig:
        run_minimap2(args.minimap2, args.reference_index, reads_path, sam_path, args.threads)
        sig_path.write_text(sig + "\n", encoding="utf-8")

    alignments = read_sam(sam_path)
    nr_rows = load_nr_metadata(nr_path)
    by_id = defaultdict(list)
    for entry in nr_rows:
        by_id[entry["nr_isoform_id"]].append(entry)
    support = load_support(support_path)
    iso_audit: list[dict] = []
    read_audit: list[dict] = []
    fasta: list[tuple[str, str]] = []

    for hc in hc_rows:
        base = {"sample_id": sample, "feature_id": clean(hc.get("feature_id")), "fusion_name": clean(hc.get("fusion_name")),
                "left_gene": clean(hc.get("left_gene")), "right_gene": clean(hc.get("right_gene")),
                "left_breakpoint": clean(hc.get("left_breakpoint")), "right_breakpoint": clean(hc.get("right_breakpoint")),
                "splice_type": clean(hc.get("splice_type"))}
        pool = by_id[hc["local_nr_id"]] if hc.get("local_nr_id") else nr_rows
        nr, match_note = match_hc_to_nr(hc, pool, args.nr_breakpoint_tolerance)
        if nr is None:
            iso_audit.append({**base, "status": "FAILED", "reason": match_note})
            continue
        nrid = clean(nr.get("nr_isoform_id")); base["nr_isoform_id"] = nrid
        raw_ids = support.get(nrid, [])
        base["declared_support_reads"] = len(raw_ids)
        try:
            left_bp = parse_breakpoint(base["left_breakpoint"]); right_bp = parse_breakpoint(base["right_breakpoint"])
        except Exception as exc:
            iso_audit.append({**base, "status": "FAILED", "reason": f"BAD_BREAKPOINT:{exc}"})
            continue

        clean_reads = []
        mapped = 0
        for raw_id in raw_ids:
            alns = alignments.get(raw_id, [])
            if alns: mapped += 1
            left = candidate_alignments(alns, left_bp, "left", args.extended_anchor_tolerance, args.min_mapq, args.min_side_bases)
            right = candidate_alignments(alns, right_bp, "right", args.extended_anchor_tolerance, args.min_mapq, args.min_side_bases)
            rr = {"sample_id": sample, "nr_isoform_id": nrid, "raw_id": raw_id,
                  "left_breakpoint": base["left_breakpoint"], "right_breakpoint": base["right_breakpoint"],
                  "left_candidate_count": len(left), "right_candidate_count": len(right)}
            reason = ""
            if not left or not right: reason = "MISSING_BREAKPOINT_ANCHORED_SIDE"
            elif ambiguous(left, args.ambiguity_score_ratio) or ambiguous(right, args.ambiguity_score_ratio): reason = "AMBIGUOUS_GENOMIC_PLACEMENT"
            else:
                la, ra = left[0], right[0]
                lo = orientation_state(la, left_bp[2]); ro = orientation_state(ra, right_bp[2])
                lm = anchor_metrics(la, left_bp, "left"); rm = anchor_metrics(ra, right_bp, "right")
                left_method = anchor_method(la, left_bp, "left", args.anchor_tolerance)
                right_method = anchor_method(ra, right_bp, "right", args.anchor_tolerance)
                rr.update({"orientation_state": f"{lo}/{ro}", "left_anchor_distance": lm[1],
                           "right_anchor_distance": rm[1], "left_anchor_method": left_method,
                           "right_anchor_method": right_method, "left_observed_anchor": lm[2],
                           "right_observed_anchor": rm[2],
                           "left_aligned_query_bases": la.query_aligned, "right_aligned_query_bases": ra.query_aligned,
                           "alignment_identity": f"{(la.identity + ra.identity) / 2:.6f}"})
                if lo != ro: reason = "INCOHERENT_TRANSCRIPT_ORIENTATION"
                elif min(la.identity, ra.identity) < args.min_identity: reason = "LOW_ALIGNMENT_IDENTITY"
                else:
                    chosen_keys = {
                        (la.record.rname, la.record.pos1, la.record.cigar, la.record.flag),
                        (ra.record.rname, ra.record.pos1, ra.record.cigar, ra.record.flag),
                    }
                    extra = [
                        a for a in alns
                        if a.record.mapq >= args.min_mapq
                        and a.query_aligned >= args.min_side_bases
                        and (a.record.rname, a.record.pos1, a.record.cigar, a.record.flag) not in chosen_keys
                    ]
                    competing = [a for a in extra if a.score >= min(la.score, ra.score) * args.extra_alignment_score_ratio]
                    if competing:
                        reason = "ADDITIONAL_STRONG_ALIGNMENT_SEGMENT"
                    elif extra:
                        rr["warning"] = "NONCOMPETING_EXTRA_ALIGNMENT_RETAINED"
                if not reason:
                    # For strict/internal-boundary support, retain the event
                    # breakpoint supplied by CTAT.  Moving a boundary by even
                    # 1--2 nt changes the translation frame.  An observed
                    # boundary is used only for an independently reproducible
                    # 21--100 bp extended-anchor rescue.
                    effective_left_bp = (
                        left_bp[0],
                        lm[2] if left_method == "EXTENDED_BLOCK_BOUNDARY_RESCUE" else left_bp[1],
                        left_bp[2],
                    )
                    effective_right_bp = (
                        right_bp[0],
                        rm[2] if right_method == "EXTENDED_BLOCK_BOUNDARY_RESCUE" else right_bp[1],
                        right_bp[2],
                    )
                    lb = trim_blocks(la, effective_left_bp, "left")
                    rb = trim_blocks(ra, effective_right_bp, "right")
                    if not lb or not rb: reason = "EMPTY_BLOCKS_AFTER_BREAKPOINT_TRIM"
                    else:
                        chain = chain_signature(lb, rb, effective_left_bp, effective_right_bp)
                        rr["chain_signature"] = chain
                        clean_reads.append({"raw_id": raw_id, "left": lb, "right": rb, "chain": chain,
                                            "junctions": (internal_junctions(lb, left_bp[2]),
                                                          internal_junctions(rb, right_bp[2])),
                                            "anchor_pair": (lm[2], rm[2]),
                                            "effective_left_bp": effective_left_bp,
                                            "effective_right_bp": effective_right_bp,
                                            "extended_anchor": (left_method == "EXTENDED_BLOCK_BOUNDARY_RESCUE"
                                                                or right_method == "EXTENDED_BLOCK_BOUNDARY_RESCUE"),
                                            "audit_row": rr,
                                            "identity": (la.identity + ra.identity) / 2,
                                            "aligned": la.query_aligned + ra.query_aligned})
            rr["status"] = "PASS" if not reason else "REJECT"
            rr["reason"] = reason
            read_audit.append(rr)

        # A 21-100 bp breakpoint shift is accepted only when independently
        # reproduced.  This rescues consistent alternative breakpoint placement
        # without accepting a single-read minimap2 boundary excursion.
        retained_reads = []
        for read in clean_reads:
            if read["extended_anchor"]:
                support_n = sum(
                    (read["audit_row"].get("left_anchor_method") != "EXTENDED_BLOCK_BOUNDARY_RESCUE"
                     or abs(other["anchor_pair"][0] - read["anchor_pair"][0]) <= args.junction_cluster_tolerance)
                    and (read["audit_row"].get("right_anchor_method") != "EXTENDED_BLOCK_BOUNDARY_RESCUE"
                         or abs(other["anchor_pair"][1] - read["anchor_pair"][1]) <= args.junction_cluster_tolerance)
                    for other in clean_reads
                )
                if support_n < args.extended_anchor_min_reads:
                    read["audit_row"]["status"] = "REJECT"
                    read["audit_row"]["reason"] = "EXTENDED_ANCHOR_NOT_REPRODUCED"
                    continue
                read["audit_row"]["warning"] = (
                    (read["audit_row"].get("warning", "") + ";REPRODUCIBLE_EXTENDED_ANCHOR_RESCUE").strip(";")
                )
            retained_reads.append(read)
        clean_reads = retained_reads
        base["mapped_support_reads"] = mapped; base["clean_support_reads"] = len(clean_reads)
        if not clean_reads:
            iso_audit.append({**base, "status": "FAILED", "reason": "NO_CLEAN_SINGLE_JUNCTION_READ"})
            continue
        clusters = cluster_compatible_chains(clean_reads, args.junction_cluster_tolerance)
        dominant = clusters[0]
        modal_reads = dominant["members"]
        modal_n = len(modal_reads)
        modal = dominant["representative"]["chain"]
        fraction = modal_n / len(clean_reads)
        base["modal_chain_support_reads"] = modal_n; base["modal_chain_fraction"] = f"{fraction:.6f}"
        if fraction < args.min_modal_chain_fraction:
            iso_audit.append({**base, "status": "FAILED", "reason": "NO_DOMINANT_GENOMIC_EXON_CHAIN"})
            continue

        # Choose the medoid by terminal boundaries, then identity/aligned span.
        def boundaries(r):
            lb, rb = r["left"], r["right"]
            return (min(x[0] for x in lb), max(x[1] for x in lb), min(x[0] for x in rb), max(x[1] for x in rb))
        med = [median_int([boundaries(r)[i] for r in modal_reads]) for i in range(4)]
        chosen = min(modal_reads, key=lambda r: (sum(abs(a-b) for a,b in zip(boundaries(r), med)), -r["identity"], -r["aligned"], r["raw_id"]))
        left_seq = projected_sequence(ref, left_bp[0], chosen["left"], left_bp[2])
        right_seq = projected_sequence(ref, right_bp[0], chosen["right"], right_bp[2])
        sequence = left_seq + right_seq
        if not left_seq or not right_seq:
            iso_audit.append({**base, "status": "FAILED", "reason": "REFERENCE_EXTRACTION_FAILED"})
            continue
        median_identity = statistics.median(r["identity"] for r in modal_reads)
        modal_audits = [r["audit_row"] for r in modal_reads]
        if any(r["extended_anchor"] for r in modal_reads):
            projection_method = "REPRODUCIBLE_EXTENDED_ANCHOR_RESCUE"
        elif any(
            a.get("left_anchor_method") == "INTERNAL_BLOCK_BOUNDARY_RESCUE"
            or a.get("right_anchor_method") == "INTERNAL_BLOCK_BOUNDARY_RESCUE"
            for a in modal_audits
        ):
            projection_method = "INTERNAL_BLOCK_BOUNDARY_RESCUE"
        else:
            projection_method = "STRICT_ALIGNMENT_END"
        if any("NONCOMPETING_EXTRA_ALIGNMENT_RETAINED" in a.get("warning", "") for a in modal_audits):
            projection_method += "+NONCOMPETING_EXTRA_ALIGNMENT"
        if modal_n >= args.hq_min_reads and fraction >= args.hq_min_modal_fraction and median_identity >= args.hq_min_identity:
            seq_class = "HQ_REFERENCE_PROJECTED"
        elif modal_n >= 1:
            seq_class = "REFERENCE_PROJECTED_LOW_SUPPORT"
        else:
            seq_class = "NO_RELIABLE_SEQUENCE"
        reason_parts = [x for x in (match_note,) if x]
        base.update({"sequence_class": seq_class, "projection_method": projection_method,
                     "projected_left_breakpoint": f"{chosen['effective_left_bp'][0]}:{chosen['effective_left_bp'][1]}:{chosen['effective_left_bp'][2]}",
                     "projected_right_breakpoint": f"{chosen['effective_right_bp'][0]}:{chosen['effective_right_bp'][1]}:{chosen['effective_right_bp'][2]}",
                     "sequence_length": len(sequence), "chosen_raw_id": chosen["raw_id"],
                     "median_alignment_identity": f"{median_identity:.6f}",
                     "left_blocks": serialize_blocks(left_bp[0], chosen["left"], left_bp[2]),
                     "right_blocks": serialize_blocks(right_bp[0], chosen["right"], right_bp[2]),
                     "exon_chain_signature": modal, "status": "PASS", "reason": ";".join(reason_parts)})
        iso_audit.append(base)
        isoform_key = hashlib.sha256(base["feature_id"].encode()).hexdigest()[:20]
        header = (f"sample={sample}|nr_isoform={nrid}|isoform_key={isoform_key}|fusion={base['fusion_name']}|class={seq_class}"
                  f"|projection={projection_method}"
                  f"|clean_reads={len(clean_reads)}|modal_reads={modal_n}|junction_offset={len(left_seq)}"
                  f"|left_bp={base['left_breakpoint']}|right_bp={base['right_breakpoint']}")
        fasta.append((header, sequence))
    return iso_audit, read_audit, fasta


def sample_ids(path: Path | None, hc: dict[str, list[dict]]) -> list[str]:
    if path is None:
        return sorted(hc)
    # Accept either a normal one-column TSV with ``sample_id`` as its header,
    # or a simple headerless one-ID-per-line file.  The latter is convenient
    # for focused validation panels assembled with printf.
    with open_text(path) as handle:
        lines = [line.rstrip("\n\r") for line in handle if clean(line)]
    if not lines:
        return []
    if clean(lines[0].split("\t", 1)[0]).lower() == "sample_id":
        return [
            clean(line.split("\t", 1)[0])
            for line in lines[1:]
            if clean(line.split("\t", 1)[0]) in hc
        ]
    return [clean(line.split("\t", 1)[0]) for line in lines if clean(line.split("\t", 1)[0]) in hc]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--metadata-root", type=Path, required=True, help="Root containing <sample>/core directories")
    p.add_argument("--hc-isoform-calls", type=Path, required=True, help="01_high_confidence_isoform_sample_calls.tsv.gz")
    p.add_argument("--sample-list", type=Path, help="Optional TSV containing sample_id")
    p.add_argument("--reference-fasta", type=Path, required=True, help="Uncompressed GRCh38 FASTA with .fai")
    p.add_argument("--reference-index", type=Path, help="minimap2 .mmi; defaults to reference FASTA")
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--minimap2", default="minimap2")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--anchor-tolerance", type=int, default=20,
                   help="Strict tolerance for alignment ends or internal exon-block boundaries")
    p.add_argument("--extended-anchor-tolerance", type=int, default=100,
                   help="Maximum block-boundary distance eligible for reproducible multi-read rescue")
    p.add_argument("--extended-anchor-min-reads", type=int, default=2,
                   help="Minimum reads reproducing the same 21-100 bp anchor shift")
    p.add_argument("--junction-cluster-tolerance", type=int, default=5,
                   help="Coordinate tolerance for core-junction clustering and terminal-subset compatibility")
    p.add_argument("--extra-alignment-score-ratio", type=float, default=0.90,
                   help="Reject an extra segment only when its score competes with a selected partner")
    p.add_argument("--nr-breakpoint-tolerance", type=int, default=5,
                   help="Safe unique fallback when step-01 and NR metadata breakpoints differ slightly")
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--min-side-bases", type=int, default=50)
    p.add_argument("--min-identity", type=float, default=0.85)
    p.add_argument("--ambiguity-score-ratio", type=float, default=0.95)
    p.add_argument("--min-modal-chain-fraction", type=float, default=0.60)
    p.add_argument("--hq-min-reads", type=int, default=3)
    p.add_argument("--hq-min-modal-fraction", type=float, default=0.80)
    p.add_argument("--hq-min-identity", type=float, default=0.90)
    p.add_argument("--keep-sam", action="store_true", help="Keep per-sample SAM files after checkpoint publication")
    args = p.parse_args()
    args.reference_index = args.reference_index or args.reference_fasta
    for path in (args.metadata_root, args.hc_isoform_calls, args.reference_fasta, args.reference_index):
        if not path.exists(): p.error(f"Not found: {path}")
    if not Path(str(args.reference_fasta) + ".fai").is_file():
        p.error(f"Missing {args.reference_fasta}.fai; run samtools faidx first")
    if shutil.which(args.minimap2) is None and not Path(args.minimap2).is_file():
        p.error(f"minimap2 executable not found: {args.minimap2}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    hc = load_hc(args.hc_isoform_calls)
    samples = sample_ids(args.sample_list, hc)
    if args.sample_list is not None and not samples:
        p.error(f"No sample IDs from {args.sample_list} were found in --hc-isoform-calls")
    ref = FastaIndex(args.reference_fasta)
    all_iso, all_reads, all_fasta = [], [], []
    try:
        for index, sample in enumerate(samples, 1):
            done = args.output_dir / "checkpoints" / sample / "published.json"
            iso_cp = done.parent / "isoform_audit.tsv.gz"
            read_cp = done.parent / "read_audit.tsv.gz"
            fa_cp = done.parent / "reference_projected.fa.gz"
            core = args.metadata_root / sample / "core"
            cp_inputs = [p for p in (
                locate(core, sample, "fusion_isoforms.nr_metadata.tsv"),
                locate(core, sample, "fusion_isoform_read_support.tsv"),
                locate(core, sample, "fusion_isoforms.raw_reads.fa"),
            ) if p]
            expected_cp_sig = checkpoint_signature(sample, hc[sample], cp_inputs, args)
            existing = {}
            if done.is_file():
                try: existing = json.loads(done.read_text(encoding="utf-8"))
                except Exception: existing = {}
            if (existing.get("signature") == expected_cp_sig and iso_cp.is_file()
                    and read_cp.is_file() and fa_cp.is_file()):
                print(f"[{index}/{len(samples)}] {sample}: reuse checkpoint", flush=True)
            else:
                print(f"[{index}/{len(samples)}] {sample}: align and project", flush=True)
                iso_rows, read_rows, fasta_rows = process_sample(sample, hc[sample], args, ref)
                write_tsv(iso_cp, ISOFORM_FIELDS, iso_rows); write_tsv(read_cp, READ_FIELDS, read_rows)
                with gzip.open(fa_cp, "wt", encoding="utf-8") as out:
                    for header, seq in fasta_rows:
                        out.write(">" + header + "\n"); out.write("\n".join(wrap(seq)) + "\n")
                done.write_text(json.dumps({"sample": sample, "isoforms": len(iso_rows),
                                            "sequences": len(fasta_rows), "signature": expected_cp_sig}, indent=2), encoding="utf-8")
                if not args.keep_sam:
                    (done.parent / f"{sample}.fusion_reads.hg38.sam").unlink(missing_ok=True)
            with gzip.open(iso_cp, "rt", encoding="utf-8") as h: all_iso.extend(csv.DictReader(h, delimiter="\t"))
            with gzip.open(read_cp, "rt", encoding="utf-8") as h: all_reads.extend(csv.DictReader(h, delimiter="\t"))
            with gzip.open(fa_cp, "rt", encoding="utf-8") as h:
                header, chunks = None, []
                for line in h:
                    line = line.strip()
                    if line.startswith(">"):
                        if header is not None: all_fasta.append((header, "".join(chunks)))
                        header, chunks = line[1:], []
                    elif line: chunks.append(line)
                if header is not None: all_fasta.append((header, "".join(chunks)))
    finally:
        ref.close()

    # Revision 2.1 reporting fix: classify the published sequence by the read
    # actually chosen as its medoid, not by any other member of its compatible
    # chain cluster.  This is a merge-only correction and safely reuses all
    # revision-2 per-sample checkpoints without remapping reads.
    chosen_read_lookup = {
        (r.get("sample_id", ""), r.get("nr_isoform_id", ""), r.get("raw_id", "")): r
        for r in all_reads
    }
    method_lookup = {}
    for row in all_iso:
        if row.get("status") != "PASS":
            continue
        read = chosen_read_lookup.get((row.get("sample_id", ""), row.get("nr_isoform_id", ""), row.get("chosen_raw_id", "")))
        if not read:
            continue
        methods_for_sides = {read.get("left_anchor_method", ""), read.get("right_anchor_method", "")}
        if "EXTENDED_BLOCK_BOUNDARY_RESCUE" in methods_for_sides:
            method = "REPRODUCIBLE_EXTENDED_ANCHOR_RESCUE"
        elif "INTERNAL_BLOCK_BOUNDARY_RESCUE" in methods_for_sides:
            method = "INTERNAL_BLOCK_BOUNDARY_RESCUE"
        else:
            method = "STRICT_ALIGNMENT_END"
        if "NONCOMPETING_EXTRA_ALIGNMENT_RETAINED" in (read.get("warning", "") or ""):
            method += "+NONCOMPETING_EXTRA_ALIGNMENT"
        row["projection_method"] = method
        method_lookup[(row.get("sample_id", ""), row.get("nr_isoform_id", ""))] = method
    corrected_fasta = []
    for header, seq in all_fasta:
        parts = dict(item.split("=", 1) for item in header.split("|") if "=" in item)
        method = method_lookup.get((parts.get("sample", ""), parts.get("nr_isoform", "")))
        if method:
            header = re.sub(r"\|projection=[^|]+", "|projection=" + method, header)
        corrected_fasta.append((header, seq))
    all_fasta = corrected_fasta

    write_tsv(args.output_dir / "06_reference_projected_isoform_audit.tsv.gz", ISOFORM_FIELDS, all_iso)
    write_tsv(args.output_dir / "06_support_read_projection_audit.tsv.gz", READ_FIELDS, all_reads)
    with gzip.open(args.output_dir / "06_all_reference_projected_isoforms.fa.gz", "wt", encoding="utf-8") as out:
        for header, seq in all_fasta:
            out.write(">" + header + "\n"); out.write("\n".join(wrap(seq)) + "\n")
    with gzip.open(args.output_dir / "06_hq_reference_projected_isoforms.fa.gz", "wt", encoding="utf-8") as out:
        for header, seq in all_fasta:
            if "|class=HQ_REFERENCE_PROJECTED|" in header:
                out.write(">" + header + "\n"); out.write("\n".join(wrap(seq)) + "\n")

    # Publish one best-supported sequence for each standardized HC isoform while
    # retaining every sample-level projection above for reproducibility.
    seq_lookup = {}
    for header, seq in all_fasta:
        parts = dict(item.split("=", 1) for item in header.split("|") if "=" in item)
        seq_lookup[(parts.get("sample", ""), parts.get("nr_isoform", ""))] = seq
    eligible = [r for r in all_iso if r.get("status") == "PASS" and r.get("feature_id")]
    grouped = defaultdict(list)
    for row in eligible:
        if (row.get("sample_id", ""), row.get("nr_isoform_id", "")) in seq_lookup:
            grouped[row["feature_id"]].append(row)
    best_rows = []
    best_fasta = []
    for feature_id, rows in sorted(grouped.items()):
        def rank(r):
            method = r.get("projection_method", "")
            if method == "STRICT_ALIGNMENT_END":
                method_rank = 5
            elif method == "INTERNAL_BLOCK_BOUNDARY_RESCUE":
                method_rank = 4
            elif method == "STRICT_ALIGNMENT_END+NONCOMPETING_EXTRA_ALIGNMENT":
                method_rank = 3
            elif method == "INTERNAL_BLOCK_BOUNDARY_RESCUE+NONCOMPETING_EXTRA_ALIGNMENT":
                method_rank = 2
            elif method == "REPRODUCIBLE_EXTENDED_ANCHOR_RESCUE":
                method_rank = 1
            else:
                method_rank = 0
            return (
                int(r.get("sequence_class") == "HQ_REFERENCE_PROJECTED"),
                method_rank,
                int(r.get("modal_chain_support_reads") or 0),
                float(r.get("modal_chain_fraction") or 0),
                float(r.get("median_alignment_identity") or 0),
                -abs(int(r.get("sequence_length") or 0) - median_int([int(x.get("sequence_length") or 0) for x in rows])),
                r.get("sample_id", ""),
            )
        chosen = max(rows, key=rank)
        seq = seq_lookup[(chosen["sample_id"], chosen["nr_isoform_id"])]
        isoform_key = hashlib.sha256(feature_id.encode()).hexdigest()[:20]
        header = (f"isoform_key={isoform_key}|fusion={chosen['fusion_name']}|class={chosen['sequence_class']}"
                  f"|chosen_sample={chosen['sample_id']}|nr_isoform={chosen['nr_isoform_id']}"
                  f"|modal_reads={chosen['modal_chain_support_reads']}|junction_offset="
                  f"{sum(int(x.split('-')[1].split(':')[0]) - int(x.split(':')[1].split('-')[0]) + 1 for x in chosen['left_blocks'].split(';') if x)}")
        best_fasta.append((header, seq))
        best_rows.append({**chosen, "reason": (chosen.get("reason", "") + ";BEST_ACROSS_SAMPLES").strip(";")})
    with gzip.open(args.output_dir / "06_best_hc_isoform_reference_sequences.fa.gz", "wt", encoding="utf-8") as out:
        for header, seq in best_fasta:
            out.write(">" + header + "\n"); out.write("\n".join(wrap(seq)) + "\n")
    write_tsv(args.output_dir / "06_best_hc_isoform_reference_sequence_audit.tsv.gz", ISOFORM_FIELDS, best_rows)
    classes = Counter(r.get("sequence_class", "") or r.get("status", "") for r in all_iso)
    methods = Counter(r.get("projection_method", "") or "NO_SEQUENCE" for r in all_iso)
    summary = {"algorithm_revision": "4.0", "samples": len(samples), "hc_isoform_calls": len(all_iso),
               "sample_level_sequences": len(all_fasta), "best_unique_isoform_sequences": len(best_fasta),
               "classes": dict(classes), "projection_methods": dict(methods)}
    (args.output_dir / "06_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
