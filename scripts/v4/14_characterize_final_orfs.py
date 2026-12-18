#!/usr/bin/env python3
"""Characterize final TransDecoder ORFs before the final Pfam scan finishes."""
import argparse
import csv
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path


def fasta(path):
    header, parts = None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header, parts = line[1:], []
            else:
                parts.append(line)
    if header is not None:
        yield header, "".join(parts)


def metadata(header):
    token = header.split()[0]
    fields = dict(part.split("=", 1) for part in token.split("|") if "=" in part)
    match = re.search(r"\.p\d+$", token)
    transcript = token[:match.start()] if match else token
    if match and "right_bp" in fields:
        fields["right_bp"] = re.sub(r"\.p\d+$", "", fields["right_bp"])
    coords = re.search(r":(\d+)-(\d+)\(([+-])\)", header)
    if not coords:
        raise ValueError(f"Missing ORF coordinates: {header[:180]}")
    return transcript, fields, tuple(map(int, coords.group(1, 2))), coords.group(3)


def write_tsv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pep", type=Path, required=True)
    parser.add_argument("--input-fasta", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    input_ids = {header.split()[0] for header, _ in fasta(args.input_fasta)}
    records, groups = [], defaultdict(list)
    seen = set()
    for header, protein in fasta(args.pep):
        transcript, meta, (start, end), strand = metadata(header)
        if transcript not in input_ids:
            raise ValueError(f"ORF transcript absent from input FASTA: {transcript}")
        if transcript in seen:
            raise ValueError(f"More than one final ORF for {transcript}")
        seen.add(transcript)
        junction = int(meta["junction_offset"])
        crosses = min(start, end) <= junction < max(start, end)
        pair = meta["fusion"]
        event = f"{pair}|{meta['left_bp']}|{meta['right_bp']}"
        row = dict(transcript_id=transcript, sample_id=meta.get("sample", ""), isoform_key=meta.get("isoform_key", ""),
                   fusion=pair, event=event, sequence_class=meta.get("class", ""), orf_start_nt=start,
                   orf_end_nt=end, junction_offset_nt=junction, crosses_junction=int(crosses),
                   protein_aa=len(protein), protein_sha256=hashlib.sha256(protein.encode()).hexdigest(),
                   orf_strand=strand, modal_reads=int(meta.get("modal_reads", 0)))
        records.append(row)
        groups[event].append(row)
    fields = list(records[0]) if records else []
    write_tsv(args.output_dir / "final_orf_characterization.tsv", records, fields)
    comparisons = []
    for event, rows in sorted(groups.items()):
        by_isoform = defaultdict(list)
        for row in rows:
            by_isoform[row["isoform_key"]].append(row)
        signatures = {key: {r["protein_sha256"] for r in members} for key, members in by_isoform.items()}
        proteins = set().union(*signatures.values())
        comparisons.append(dict(event=event, fusion=rows[0]["fusion"], isoform_keys=len(by_isoform),
                                final_orfs=len(rows), distinct_proteins=len(proteins),
                                isoform_associated_protein_difference=int(len(by_isoform) > 1 and len(proteins) > 1),
                                same_isoform_multiple_proteins=int(any(len(s) > 1 for s in signatures.values())),
                                junction_crossing_orfs=sum(r["crosses_junction"] for r in rows)))
    write_tsv(args.output_dir / "event_isoform_orf_comparison.tsv", comparisons,
              ["event", "fusion", "isoform_keys", "final_orfs", "distinct_proteins",
               "isoform_associated_protein_difference", "same_isoform_multiple_proteins", "junction_crossing_orfs"])
    summary = dict(input_sequences=len(input_ids), final_orfs=len(records), no_final_orf=len(input_ids)-len(records),
                   junction_crossing_orfs=sum(r["crosses_junction"] for r in records),
                   events=len(comparisons), multi_isoform_events=sum(r["isoform_keys"] > 1 for r in comparisons),
                   multi_isoform_events_with_protein_difference=sum(r["isoform_associated_protein_difference"] for r in comparisons),
                   caveat="Association only; terminal differences and prediction uncertainty may explain protein differences. Pfam is not included.")
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
