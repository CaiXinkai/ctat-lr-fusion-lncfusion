"""Join V4 evidence without dropping failures or treating absent ORFs as missing RNA."""
import csv
import gzip
import hashlib
import sys
from pathlib import Path


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def internal(text):
    blocks = []
    for item in text.split(";"):
        _, span, strand = item.rsplit(":", 2)
        a, b = span.split("-")
        blocks.append((a, b) if strand == "+" else (b, a))
    return ",".join(a[1] + ">" + b[0] for a, b in zip(blocks, blocks[1:]))


def report(root):
    terminal = {r["feature_id"]:r for r in records(root / "terminal/isoform_level_terminal_evidence.tsv")}
    proteins = {r["isoform_key"]:r for r in records(root / "characterization/final_orf_characterization.tsv")}
    fields = ("sample_id feature_id fusion_name projected_left_breakpoint projected_right_breakpoint "
              "structure_id sequence_available annotation_supported_full_length sequence_class "
              "modal_chain_support_reads sequence_length reason orf_predicted orf_strand "
              "orf_start_nt orf_end_nt crosses_junction protein_aa protein_sha256 transcript_id").split()
    with (root / "isoform_orf.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for r in records(root / "rna/06_reference_projected_isoform_audit.tsv.gz"):
            feature = r["feature_id"]
            ok = r["status"] == "PASS"
            r.update(sequence_available="YES" if ok else "NO", annotation_supported_full_length="NO",
                     orf_predicted="NA")
            if ok:
                key = "|".join([r["fusion_name"], r["projected_left_breakpoint"],
                                r["projected_right_breakpoint"], internal(r["left_blocks"]), internal(r["right_blocks"])])
                r["structure_id"] = hashlib.sha256(key.encode()).hexdigest()[:20]
                r["annotation_supported_full_length"] = terminal.pop(feature)["annotation_supported_full_length"]
                protein = proteins.pop(hashlib.sha256(feature.encode()).hexdigest()[:20], {})
                r["orf_predicted"] = "YES" if protein else "NO"
                r.update(protein)
            writer.writerow(r)
        if terminal or proteins:
            raise ValueError("Unmatched terminal/ORF records")


if __name__ == "__main__":
    report(Path(sys.argv[1]))
