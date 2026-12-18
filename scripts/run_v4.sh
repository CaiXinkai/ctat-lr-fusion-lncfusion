#!/usr/bin/env bash
set -euo pipefail
dir=$(cd "$(dirname "$0")/v4" && pwd)
stage=${1:?prepare, rna or orf}
root=${2:?run directory}
shift 2
threads=${THREADS:-8}
case "$stage" in
  prepare)
    python3 "$dir/prepare.py" "$root/input" "$@"
    ;;
  rna)
    ref=${1:?GRCh38 FASTA}
    gtf=${2:?GENCODE GTF}
    python3 "$dir/06.build_reference_projected_fusion_sequences.py" \
      --metadata-root "$root/input" --hc-isoform-calls "$root/input/calls.tsv" \
      --reference-fasta "$ref" --output-dir "$root/rna" --threads "$threads" --keep-sam
    python3 "$dir/08_audit_fusion_terminal_evidence.py" --run-dir "$root/rna" \
      --gtf "$gtf" --terminal-tolerance 50 --junction-anchor-tolerance 100 --output-dir "$root/terminal"
    ;;
  orf)
    pfam=$(realpath "${1:?Pfam-A.hmm}")
    swiss=$(realpath "${2:?Swiss-Prot .dmnd}")
    shift 2
    bash "$dir/03_run_observed_span_orf_domain.sh" \
      --fasta "$root/rna/06_all_reference_projected_isoforms.fa.gz" --work-dir "$root/orf" \
      --pfam "$pfam" --swissprot "$swiss" --threads "$threads" --min-aa 100 "$@"
    input="$root/orf/read_supported_fusion_rna_sequences.fa"
    python3 "$dir/14_characterize_final_orfs.py" --pep "$input.transdecoder.pep" \
      --input-fasta "$input" --output-dir "$root/characterization"
    python3 "$dir/report.py" "$root"
    ;;
  *) echo "Expected prepare, rna or orf" >&2; exit 2 ;;
esac
