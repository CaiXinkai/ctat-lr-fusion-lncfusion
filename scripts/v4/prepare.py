"""Stage existing CTAT core files or LncFusion tier 01 + original FASTQ."""
import argparse
import csv
import gzip
import re
from pathlib import Path

csv.field_size_limit(100000000)
FIELDS = "sample_id feature_id local_nr_id nr_isoform_id fusion_name left_gene right_gene left_breakpoint right_breakpoint splice_type internal_junction_chain".split()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def save(path, fields, records):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)


def extract(path, wanted, output):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream, output.open("w") as fasta:
        for header in stream:
            seq = stream.readline().strip()
            if (not header.startswith("@") or not seq or not stream.readline().startswith("+")
                    or len(stream.readline().rstrip()) != len(seq)):
                raise ValueError(f"Invalid four-line FASTQ: {path}")
            rid = header[1:].split()[0]
            if rid in wanted:
                if wanted[rid]:
                    raise ValueError(f"Duplicate read: {rid}")
                wanted[rid] = True
                fasta.write(f">{rid}\n{seq}\n")
    return {rid for rid, found in wanted.items() if not found}


def final_support(path, sample, data):
    final = path.parent.parent / "CTAT_LR" / "ctat-LR-fusion.fusion_predictions.tsv"
    def key(r):
        return tuple(r[k] for k in ("left_gene", "right_gene", "left_breakpoint", "right_breakpoint", "splice_type"))
    allowed = {}
    for row in rows(final):
        event = tuple(row[k] for k in ("LeftGene", "RightGene", "LeftBreakpoint", "RightBreakpoint", "SpliceType"))
        allowed.setdefault(event, set()).update(row["LR_accessions"].split(","))
    raw = {r["raw_id"]: key(r) for r in rows(path.with_name(f"{sample}.fusion_isoforms.raw_manifest.tsv"))
           if r["read_id"] in allowed.get(key(r), ()) and r["in_read_fasta"].lower() == "yes"}
    support = {r["nr_isoform_id"]: r["support_raw_ids"].replace(";", ",").split(",")
               for r in rows(path.with_name(f"{sample}.fusion_isoform_read_support.tsv"))}
    for row in data:
        valid = sorted({i for i in support[row["nr_isoform_id"]] if raw.get(i) == key(row)})
        if valid:
            row["support_raw_ids"] = ",".join(valid)
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--core", nargs="+", type=Path, default=[])
    parser.add_argument("--tier", nargs=2, action="append", default=[], metavar=("TSV", "FASTQ"))
    args = parser.parse_args()
    inputs = [(next_path, None) for directory in args.core
              for next_path in directory.glob("*.fusion_isoforms.nr_metadata.tsv")]
    if len(inputs) != len(args.core):
        parser.error("Expected one NR metadata TSV per core directory")
    inputs.extend((Path(t), Path(q)) for t, q in args.tier)
    calls = []
    for path, fastq in inputs:
        suffix = ".01_clustered_all.tsv" if fastq else ".fusion_isoforms.nr_metadata.tsv"
        sample = path.name.removesuffix(suffix)
        if not path.name.endswith(suffix) or not re.fullmatch(r"[A-Za-z0-9_][\w.-]*", sample):
            parser.error(f"Unexpected sample filename {path}")
        dest = args.output / sample / "core"
        dest.mkdir(parents=True, exist_ok=False)
        data = list(rows(path))
        if not fastq:
            data = list(final_support(path, sample, data))
            print(sample, "NR groups with exact final-call support:", len(data))
            if not data:
                parser.error(f"No matching final support for {sample}")
        ids = set()
        wanted = {}
        for row in data:
            nr = row["cluster_id"].split("|")[-1] if fastq else row["nr_isoform_id"]
            if not nr or nr in ids:
                raise ValueError(f"Invalid or duplicate ID {nr}")
            ids.add(nr)
            row.update(sample_id=sample, feature_id=f"{sample}:{nr}", local_nr_id=nr, nr_isoform_id=nr)
            if fastq:
                row["support_raw_ids"] = row["support_read_ids"]
                wanted.update(dict.fromkeys(filter(None, row["support_read_ids"].split(",")), False))
        if fastq:
            missing = extract(fastq, wanted, dest / "fusion_isoforms.raw_reads.fa")
            if missing:
                raise ValueError(f"{sample}: {len(missing)} FASTQ IDs missing, example {min(missing)}")
            save(dest / "fusion_isoforms.nr_metadata.tsv", FIELDS, data)
            save(dest / "fusion_isoform_read_support.tsv", ["nr_isoform_id", "support_raw_ids"], data)
        else:
            save(dest / "fusion_isoform_read_support.tsv", ["nr_isoform_id", "support_raw_ids"], data)
            for stem in ("fusion_isoforms.raw_reads.fa", "fusion_isoforms.nr_metadata.tsv"):
                source = path.with_name(f"{sample}.{stem}")
                (dest / stem).symlink_to(source.resolve(strict=True))
        calls.extend(data)
    if not calls:
        parser.error("No calls")
    save(args.output / "calls.tsv", FIELDS, calls)


if __name__ == "__main__":
    main()
