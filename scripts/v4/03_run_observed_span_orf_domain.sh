#!/usr/bin/env bash
# Predict ORFs/domains for every sequence_available fusion RNA isoform.
#
# This script deliberately labels its output "observed_span": a sequence that
# passes raw-read/GRCh38 splice-chain QC is suitable for a sequence-based ORF
# candidate analysis, but is not necessarily a complete 5'-to-3' transcript.
# Terminal evidence is an interpretation label only and MUST NOT be used to
# remove otherwise valid sequence_available isoforms from this ORF input.
# Do not report these predictions as full-length fusion proteins without the
# separate annotation_supported_full_length label and appropriate caveats.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  03_run_observed_span_orf_domain.sh \
    --fasta ALL_SEQUENCE_AVAILABLE.fa.gz \
    --work-dir OUTPUT_DIRECTORY \
    --pfam Pfam-A.hmm \
    --swissprot uniprot_sprot_human.dmnd \
    [--threads 16] [--min-aa 100] [--no-refine-starts]
EOF
}

FASTA=""
WORK=""
PFAM=""
SWISSPROT=""
THREADS=16
MIN_AA=100
NO_REFINE_STARTS=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --fasta) FASTA=$2; shift 2 ;;
    --work-dir) WORK=$2; shift 2 ;;
    --pfam) PFAM=$2; shift 2 ;;
    --swissprot) SWISSPROT=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --min-aa) MIN_AA=$2; shift 2 ;;
    --no-refine-starts) NO_REFINE_STARTS=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
done

for value in "$FASTA" "$WORK" "$PFAM" "$SWISSPROT"; do
  [[ -n "$value" ]] || { usage >&2; exit 2; }
done
[[ -s "$FASTA" ]] || { echo "Missing FASTA: $FASTA" >&2; exit 2; }
[[ -s "$PFAM" ]] || { echo "Missing Pfam HMM: $PFAM" >&2; exit 2; }
[[ -s "$SWISSPROT" ]] || { echo "Missing DIAMOND database: $SWISSPROT" >&2; exit 2; }
for cmd in TransDecoder.LongOrfs TransDecoder.Predict diamond hmmscan gzip; do
  command -v "$cmd" >/dev/null || { echo "Missing executable: $cmd" >&2; exit 2; }
done

mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
INPUT="$WORK/read_supported_fusion_rna_sequences.fa"

# Materialize a stable uncompressed input inside the output folder.  This also
# ensures TransDecoder's sidecar directory cannot be created in the caller's CWD.
if [[ "$FASTA" == *.gz ]]; then
  gzip -cd "$FASTA" > "$INPUT"
else
  cp "$FASTA" "$INPUT"
fi
[[ $(grep -c '^>' "$INPUT") -gt 0 ]] || { echo "No FASTA records in input" >&2; exit 2; }

cd "$WORK"
TransDecoder.LongOrfs -t "$INPUT" -m "$MIN_AA"
CANDIDATE_PEP="${INPUT}.transdecoder_dir/longest_orfs.pep"
[[ -s "$CANDIDATE_PEP" ]] || { echo "No candidate ORFs generated" >&2; exit 1; }

diamond blastp \
  --query "$CANDIDATE_PEP" --db "$SWISSPROT" \
  --out candidate_orfs.swissprot.outfmt6 --outfmt 6 \
  --max-target-seqs 5 --evalue 1e-5 --threads "$THREADS"

hmmscan --cpu "$THREADS" --cut_ga \
  --domtblout candidate_orfs.pfam.domtblout "$PFAM" "$CANDIDATE_PEP" \
  > candidate_orfs.pfam.txt

PREDICT_OPTIONS=()
if [[ "$NO_REFINE_STARTS" -eq 1 ]]; then
  # Required for very small validation panels, where a start-codon PWM cannot
  # be trained robustly. This changes start-site refinement only, not ORF
  # enumeration or the DIAMOND/Pfam evidence filters.
  PREDICT_OPTIONS+=(--no_refine_starts)
fi

TransDecoder.Predict -t "$INPUT" \
  --retain_blastp_hits candidate_orfs.swissprot.outfmt6 \
  --retain_pfam_hits candidate_orfs.pfam.domtblout \
  --single_best_only "${PREDICT_OPTIONS[@]}"

FINAL_PEP="${INPUT}.transdecoder.pep"
[[ -s "$FINAL_PEP" ]] || { echo "No final ORFs selected" >&2; exit 1; }

hmmscan --cpu "$THREADS" --cut_ga \
  --domtblout final_orfs.pfam.domtblout "$PFAM" "$FINAL_PEP" \
  > final_orfs.pfam.txt

printf '{\n  "input_policy": "all sequence_available fusion RNA isoforms; terminal evidence is not an input filter",\n  "interpretation": "ORF candidates on read-supported fusion RNA sequences; not unconditional full-length protein calls",\n  "input_sequences": %s,\n  "final_orfs": %s\n}\n' \
  "$(grep -c '^>' "$INPUT")" "$(grep -c '^>' "$FINAL_PEP")" \
  > run_summary.json

echo "Completed all-sequence-available ORF/domain annotation."
echo "Final peptide FASTA: $FINAL_PEP"
