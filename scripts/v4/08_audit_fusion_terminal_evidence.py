#!/usr/bin/env python3
"""Add annotation-terminal evidence tiers to V4 fusion RNA reconstructions.

The V4 reconstruction establishes a read-supported *observed RNA span*.  This
script separately asks whether one of the same clean, fusion-junction-spanning
raw reads reaches an annotated 5-prime transcript end of the left parent and
an annotated 3-prime transcript end of the right parent.  This is not a claim
of cap capture, poly(A)-tail capture, or complete UTR validation.

Tier names deliberately avoid the unqualified term ``full length``:

* TERMINAL_AND_CDS_SPAN_SUPPORTED: one read supports both annotated termini
  and both parental CDS termini, with each end and CDS boundary assigned to
  the same annotated transcript on its respective parent.
* ANNOTATED_BI_TERMINAL_SUPPORTED: one read supports both annotated termini.
* CDS_COMPLETE_SPAN_ONLY: one read supports both CDS termini but not both
  annotated transcript ends.
* OBSERVED_SPAN_ONLY: read-supported fusion structure without either claim.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
ATTR = re.compile(r'([^;\s]+) "([^"]+)"')


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else path.open("r", encoding="utf-8", newline="")


def parse_bp(value: str):
    chrom, pos, strand = value.rsplit(":", 2)
    return chrom, int(pos), strand


def same_chrom(a: str, b: str) -> bool:
    return a.removeprefix("chr") == b.removeprefix("chr")


def cigar_blocks(pos1: int, cigar: str):
    ref = pos1 - 1
    start = ref
    result = []
    for length_text, op in CIGAR.findall(cigar):
        length = int(length_text)
        if op in "M=X":
            ref += length
        elif op == "D":
            ref += length
        elif op == "N":
            if ref > start:
                result.append((start, ref))
            ref += length
            start = ref
    if ref > start:
        result.append((start, ref))
    return tuple(result)


def transcript_blocks(blocks, strand: str):
    return tuple(sorted(blocks, reverse=(strand == "-")))


def bp_boundaries(blocks, strand: str, side: str):
    ordered = transcript_blocks(blocks, strand)
    if side == "left":
        return [end if strand == "+" else start + 1 for start, end in ordered]
    return [start + 1 if strand == "+" else end for start, end in ordered]


def trim_to_partner(blocks, breakpoint: int, strand: str, side: str):
    """Keep blocks on one parental side of the declared fusion breakpoint."""
    ordered = list(transcript_blocks(blocks, strand))
    if not ordered:
        return ()
    boundaries = bp_boundaries(ordered, strand, side)
    index = min(range(len(ordered)), key=lambda i: (abs(boundaries[i] - breakpoint), i))
    kept = ordered[:index + 1] if side == "left" else ordered[index:]
    start, end = kept[-1] if side == "left" else kept[0]
    p0 = breakpoint - 1
    if side == "left":
        kept[-1] = (start, min(end, breakpoint)) if strand == "+" else (max(start, p0), end)
    else:
        kept[0] = (max(start, p0), end) if strand == "+" else (start, min(end, breakpoint))
    return tuple((a, b) for a, b in kept if b > a)


def bp_distance(blocks, breakpoint: int, strand: str, side: str) -> int:
    return min(abs(x - breakpoint) for x in bp_boundaries(blocks, strand, side))


def outer_terminal(blocks, strand: str, side: str) -> int | None:
    ordered = transcript_blocks(blocks, strand)
    if not ordered:
        return None
    if side == "left":  # transcript 5' end
        start, end = ordered[0]
        return start + 1 if strand == "+" else end
    start, end = ordered[-1]  # transcript 3' end
    return end if strand == "+" else start + 1


def covers(blocks, coordinate: int) -> bool:
    return any(start <= coordinate - 1 < end for start, end in blocks)


def load_transcripts(gtf: Path, genes: set[str]):
    exons = defaultdict(list)
    cds = defaultdict(list)
    with open_text(gtf) as handle:
        for raw in handle:
            if not raw or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in {"exon", "CDS"}:
                continue
            attrs = dict(ATTR.findall(fields[8]))
            gene = attrs.get("gene_name", "")
            transcript = attrs.get("transcript_id", "")
            if gene not in genes or not transcript:
                continue
            key = (gene, transcript, fields[0], fields[6])
            interval = (int(fields[3]), int(fields[4]))
            (exons if fields[2] == "exon" else cds)[key].append(interval)
    output = defaultdict(list)
    for (gene, transcript, chrom, strand), parts in exons.items():
        tss = min(start for start, _ in parts) if strand == "+" else max(end for _, end in parts)
        tts = max(end for _, end in parts) if strand == "+" else min(start for start, _ in parts)
        coding = cds.get((gene, transcript, chrom, strand), [])
        cds_start = (min(start for start, _ in coding) if strand == "+" else max(end for _, end in coding)) if coding else None
        cds_stop = (max(end for _, end in coding) if strand == "+" else min(start for start, _ in coding)) if coding else None
        output[(gene, chrom, strand)].append({"transcript_id": transcript, "tss": tss, "tts": tts,
                                               "cds_start": cds_start, "cds_stop": cds_stop})
    return output


def write_tsv(path: Path, rows: list[dict], fields: list[str]):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


READ_FIELDS = [
    "sample_id", "feature_id", "nr_isoform_id", "fusion_name", "left_gene", "right_gene",
    "left_breakpoint", "right_breakpoint", "raw_id", "left_observed_terminal",
    "right_observed_terminal", "left_tss_transcripts", "right_tts_transcripts",
    "left_cds_start_transcripts", "right_cds_stop_transcripts", "terminal_evidence_status",
    "left_terminal_cds_transcripts", "right_terminal_cds_transcripts",
    "five_prime_terminal_supported", "three_prime_terminal_supported",
    "bi_terminal_supported", "cds_span_supported",
]
ISOFORM_FIELDS = [
    "sample_id", "feature_id", "fusion_name", "nr_isoform_id", "sequence_class",
    "sequence_available", "annotation_supported_full_length",
    "clean_support_reads", "modal_chain_support_reads", "reads_audited",
    "direct_5p_terminal_reads", "direct_3p_terminal_reads", "direct_bi_terminal_reads",
    "direct_cds_span_reads", "direct_terminal_and_cds_reads", "terminal_evidence_tier",
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--terminal-tolerance", type=int, default=50,
                        help="Maximum distance to an annotated TSS/TTS; 50 bp is the strict operational default (default: 50 bp)")
    parser.add_argument("--junction-anchor-tolerance", type=int, default=100,
                        help="Maximum distance used to recover the already V4-passing partner alignment (default: 100 bp)")
    args = parser.parse_args()
    if args.terminal_tolerance < 0 or args.junction_anchor_tolerance < 0:
        parser.error("tolerances must be non-negative")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    with open_text(args.run_dir / "06_reference_projected_isoform_audit.tsv.gz") as handle:
        iso_rows = list(csv.DictReader(handle, delimiter="\t"))
    passed = [row for row in iso_rows if row.get("status") == "PASS"]
    genes = {row["left_gene"] for row in passed if row.get("left_gene")} | {row["right_gene"] for row in passed if row.get("right_gene")}
    tx = load_transcripts(args.gtf, genes)

    targets = {}
    for row in passed:
        key = (row["sample_id"], row.get("nr_isoform_id", ""), row["left_breakpoint"], row["right_breakpoint"])
        targets[key] = row
    clean = defaultdict(lambda: defaultdict(set))
    for checkpoint in sorted((args.run_dir / "checkpoints").glob("*")):
        read_audit = checkpoint / "read_audit.tsv.gz"
        if not read_audit.is_file():
            continue
        with open_text(read_audit) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = (checkpoint.name, row.get("nr_isoform_id", ""), row.get("left_breakpoint", ""), row.get("right_breakpoint", ""))
                if row.get("status") == "PASS" and key in targets:
                    clean[checkpoint.name][key].add(row["raw_id"])

    read_rows = []
    # Keep the individual evidence dimensions as well as the mutually exclusive
    # display tier.  A read can support only one annotated terminal; that
    # information must not be silently discarded when reporting an isoform.
    counts_by_iso = defaultdict(Counter)
    for sample, key_to_reads in clean.items():
        sam = args.run_dir / "checkpoints" / sample / f"{sample}.fusion_reads.hg38.sam"
        if not sam.is_file():
            continue
        alignments = defaultdict(list)
        with sam.open("r", encoding="utf-8", errors="replace") as handle:
            for raw in handle:
                if raw.startswith("@"):
                    continue
                fields = raw.rstrip("\n").split("\t")
                if len(fields) >= 6 and fields[2] != "*":
                    exon_blocks = cigar_blocks(int(fields[3]), fields[5])
                    if exon_blocks:
                        alignments[fields[0]].append((fields[2], exon_blocks))
        for key, raw_ids in key_to_reads.items():
            row = targets[key]
            lc, lp, ls = parse_bp(row["left_breakpoint"])
            rc, rp, rs = parse_bp(row["right_breakpoint"])
            left_tx = tx[(row["left_gene"], lc, ls)]
            right_tx = tx[(row["right_gene"], rc, rs)]
            for raw_id in sorted(raw_ids):
                records = alignments.get(raw_id, [])
                left_candidates = [x for x in records if same_chrom(x[0], lc) and bp_distance(x[1], lp, ls, "left") <= args.junction_anchor_tolerance]
                right_candidates = [x for x in records if same_chrom(x[0], rc) and bp_distance(x[1], rp, rs, "right") <= args.junction_anchor_tolerance]
                if not left_candidates or not right_candidates:
                    state = "TERMINAL_ALIGNMENT_NOT_RECOVERED"
                    lterm = rterm = None
                    l_tss = r_tts = l_cds = r_cds = []
                else:
                    left_blocks = trim_to_partner(min(left_candidates, key=lambda x: bp_distance(x[1], lp, ls, "left"))[1], lp, ls, "left")
                    right_blocks = trim_to_partner(min(right_candidates, key=lambda x: bp_distance(x[1], rp, rs, "right"))[1], rp, rs, "right")
                    lterm, rterm = outer_terminal(left_blocks, ls, "left"), outer_terminal(right_blocks, rs, "right")
                    l_tss = [t["transcript_id"] for t in left_tx if lterm is not None and abs(lterm - t["tss"]) <= args.terminal_tolerance]
                    r_tts = [t["transcript_id"] for t in right_tx if rterm is not None and abs(rterm - t["tts"]) <= args.terminal_tolerance]
                    l_cds = [t["transcript_id"] for t in left_tx if t["cds_start"] is not None and covers(left_blocks, t["cds_start"])]
                    r_cds = [t["transcript_id"] for t in right_tx if t["cds_stop"] is not None and covers(right_blocks, t["cds_stop"])]
                    # A left-parent TSS and left-parent CDS start must belong to
                    # the same GENCODE transcript; likewise on the right.  It is
                    # not sufficient to satisfy the two tests using different
                    # isoforms from the same gene.
                    l_terminal_cds = sorted(set(l_tss).intersection(l_cds))
                    r_terminal_cds = sorted(set(r_tts).intersection(r_cds))
                    five_prime_terminal = bool(l_tss)
                    three_prime_terminal = bool(r_tts)
                    terminal = five_prime_terminal and three_prime_terminal
                    cds = bool(l_cds and r_cds)
                    terminal_and_cds = bool(l_terminal_cds and r_terminal_cds)
                    state = ("TERMINAL_AND_CDS_SPAN_SUPPORTED" if terminal_and_cds else
                             "ANNOTATED_BI_TERMINAL_SUPPORTED" if terminal else
                             "CDS_COMPLETE_SPAN_ONLY" if cds else
                             "OBSERVED_SPAN_ONLY")
                if not left_candidates or not right_candidates:
                    five_prime_terminal = three_prime_terminal = terminal = cds = False
                    terminal_and_cds = False
                    l_terminal_cds = r_terminal_cds = []
                read_rows.append({"sample_id": sample, "feature_id": row["feature_id"], "nr_isoform_id": key[1],
                                  "fusion_name": row["fusion_name"], "left_gene": row["left_gene"], "right_gene": row["right_gene"],
                                  "left_breakpoint": row["left_breakpoint"], "right_breakpoint": row["right_breakpoint"], "raw_id": raw_id,
                                  "left_observed_terminal": lterm or "", "right_observed_terminal": rterm or "",
                                  "left_tss_transcripts": ";".join(l_tss), "right_tts_transcripts": ";".join(r_tts),
                                  "left_cds_start_transcripts": ";".join(l_cds), "right_cds_stop_transcripts": ";".join(r_cds),
                                  "left_terminal_cds_transcripts": ";".join(l_terminal_cds),
                                  "right_terminal_cds_transcripts": ";".join(r_terminal_cds),
                                  "terminal_evidence_status": state,
                                  "five_prime_terminal_supported": int(five_prime_terminal),
                                  "three_prime_terminal_supported": int(three_prime_terminal),
                                  "bi_terminal_supported": int(terminal),
                                  "cds_span_supported": int(cds)})
                counts_by_iso[(sample, row["feature_id"])][state] += 1
                counts_by_iso[(sample, row["feature_id"])]["__5P"] += int(five_prime_terminal)
                counts_by_iso[(sample, row["feature_id"])]["__3P"] += int(three_prime_terminal)
                counts_by_iso[(sample, row["feature_id"])]["__BI"] += int(terminal)
                counts_by_iso[(sample, row["feature_id"])]["__CDS"] += int(cds)
                counts_by_iso[(sample, row["feature_id"])]["__BI_CDS_SAME_TX"] += int(terminal_and_cds)

    isoform_rows = []
    for row in passed:
        counts = counts_by_iso[(row["sample_id"], row["feature_id"])]
        both_terminal = counts["__BI"]
        cds_span = counts["__CDS"]
        if counts["__BI_CDS_SAME_TX"]:
            tier = "TERMINAL_AND_CDS_SPAN_SUPPORTED"
        elif both_terminal:
            tier = "ANNOTATED_BI_TERMINAL_SUPPORTED"
        elif cds_span:
            tier = "CDS_COMPLETE_SPAN_ONLY"
        else:
            tier = "OBSERVED_SPAN_ONLY"
        isoform_rows.append({"sample_id": row["sample_id"], "feature_id": row["feature_id"], "fusion_name": row["fusion_name"],
                             "nr_isoform_id": row.get("nr_isoform_id", ""), "sequence_class": row.get("sequence_class", ""),
                             "sequence_available": "YES",
                             "annotation_supported_full_length": "YES" if tier == "TERMINAL_AND_CDS_SPAN_SUPPORTED" else "NO",
                             "clean_support_reads": row.get("clean_support_reads", ""), "modal_chain_support_reads": row.get("modal_chain_support_reads", ""),
                             "reads_audited": sum(counts[x] for x in ("TERMINAL_AND_CDS_SPAN_SUPPORTED", "ANNOTATED_BI_TERMINAL_SUPPORTED", "CDS_COMPLETE_SPAN_ONLY", "OBSERVED_SPAN_ONLY", "TERMINAL_ALIGNMENT_NOT_RECOVERED")),
                             "direct_5p_terminal_reads": counts["__5P"],
                             "direct_3p_terminal_reads": counts["__3P"],
                             "direct_bi_terminal_reads": both_terminal, "direct_cds_span_reads": cds_span,
                             "direct_terminal_and_cds_reads": counts["__BI_CDS_SAME_TX"], "terminal_evidence_tier": tier})

    write_tsv(args.output_dir / "read_level_terminal_evidence.tsv", read_rows, READ_FIELDS)
    write_tsv(args.output_dir / "isoform_level_terminal_evidence.tsv", isoform_rows, ISOFORM_FIELDS)
    annotation_supported = sum(row["annotation_supported_full_length"] == "YES" for row in isoform_rows)
    summary = {"passed_sample_level_sequences": len(passed), "reads_audited": len(read_rows),
               "sequence_available_yes": len(isoform_rows),
               "annotation_supported_full_length_yes": annotation_supported,
               "annotation_supported_full_length_no": len(isoform_rows) - annotation_supported,
               "read_terminal_evidence": dict(Counter(row["terminal_evidence_status"] for row in read_rows)),
               "isoform_terminal_evidence": dict(Counter(row["terminal_evidence_tier"] for row in isoform_rows)),
               "terminal_tolerance_bp": args.terminal_tolerance,
               "terminal_evidence_definition": "same clean fusion-junction-spanning raw read reaches a GENCODE v44 left-parent TSS and/or right-parent TTS within the stated tolerance",
               "database_fields": {
                   "sequence_available": "YES for every V4 PASS sequence; terminal evidence never removes an ORF input",
                   "annotation_supported_full_length": "YES only for TERMINAL_AND_CDS_SPAN_SUPPORTED; otherwise NO"
               },
               "interpretation": "annotated transcript-end proximity; not cap/poly(A), primer, or FLNC evidence and not an unconditional full-length RNA claim"}
    (args.output_dir / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
