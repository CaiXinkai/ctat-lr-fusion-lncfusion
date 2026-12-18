#!/usr/bin/env bash
# Existing MCF7 CTAT results, independent of the caller's working directory.
set -euo pipefail
dir=$(cd "$(dirname "$0")" && pwd)
base=/data4/cxk/CTAT_LncFusion
run=${RUN_DIR:-$base/CTL_E2_v4}
db=/data4/cxk/longread_data
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate longread_fusion
case "${1:-all}" in
  all|rna|orf) ;;
  *) echo "Usage: bash run_mcf7_ctl_e2.sh [all|rna|orf]" >&2; exit 2 ;;
esac
if [[ ${1:-all} == all ]]; then
    mkdir "$run"
    tiers=()
    for s in MCF7_CTL MCF7_E2; do
        f="$base/$s/final"
        python3 "$dir/cluster_and_tier_isoforms.py" --sample "$s" \
            --entities "$f/$s.fusion_isoforms.entities.tsv" \
            --sequences "$f/$s.fusion_isoforms.reference.fa.gz" \
            --final-tsv "$f/$s.ctat-LR-fusion.fusion_predictions.tsv" \
            --output-dir "$run/tiers"
        tiers+=(--tier "$run/tiers/$s.01_clustered_all.tsv" "/data3/LFF_data/data/$s.pass.fq.gz")
    done
    bash "$dir/run_v4.sh" prepare "$run" "${tiers[@]}"
fi
if [[ ${1:-all} != orf ]]; then
    bash "$dir/run_v4.sh" rna "$run" \
        /data3/LncFusion/Lib/LncFusion_v1_CTAT/ctat_genome_lib_build_dir/ref_genome.fa \
        "$db/references/gencode.v44.annotation.gtf.gz"
fi
conda activate fusion-functional
bash "$dir/run_v4.sh" orf "$run" \
    "$db/databases_lite/Pfam/Pfam-A.hmm" \
    "$db/databases_lite/uniprot/uniprot_sprot_human.dmnd"
