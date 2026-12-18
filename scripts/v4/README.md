# 从 CTAT 结果补齐 RNA 和 ORF

移植自 [Atlas V4](https://github.com/CaiXinkai/fusion-longread-atlas/tree/main/analysis/pipeline/mature_isoform)。在仓库根目录运行，使用 Linux、Python 3.10+。每批数据使用独立的新目录。prepare 只执行一次，RNA 阶段保留 SAM 和样本检查点。

## MCF7_CTL 和 MCF7_E2 一键补跑

在 liulab3 的仓库根目录执行 `THREADS=8 bash scripts/run_mcf7_ctl_e2.sh`。
只读 /data4/cxk/CTAT_LncFusion 下两份 final 和 /data3/LFF_data/data 下对应的 pass.fq.gz。
结果写到 /data4/cxk/CTAT_LncFusion/CTL_E2_v4/isoform_orf.tsv。
首次运行要求输出目录尚不存在。prepare 成功后可加参数 `rna` 从重建续跑，或加 `orf` 仅续跑功能分析。
重新从头跑时用 RUN_DIR 指定新路径。下文列出分步命令。

## 其他数据可选的旧 CTAT_output 入口（本批跳过）

```bash
conda activate longread_fusion
run=/data4/cxk/MCF7_LONGREAD/v4_results
bash scripts/run_v4.sh prepare "$run" --core /data4/cxk/MCF7_LONGREAD/CTAT_output/*/core
```

读取每个 core 下带样本前缀的 fusion_isoforms.nr_metadata.tsv、fusion_isoforms.raw_reads.fa、fusion_isoforms.raw_manifest.tsv 和 fusion_isoform_read_support.tsv。按文件前缀识别样本，原始文件通过符号链接引用，请保留原路径。按有向基因对、两端精确断点、剪接类型和 read ID 与同级 CTAT_LR/ctat-LR-fusion.fusion_predictions.tsv 求交集。仅将匹配的原始读段用于该 NR 簇。已有 NR 簇直接按 ID 关联，不额外应用泛癌 HC 阈值。

## 从本项目 CTL 与 E2 开始

已有 01 表时可跳过循环。旧 final 仅有 entities 时先生成聚类表。循环的输出目录应为新目录。

```bash
conda activate longread_fusion
run=/data4/cxk/CTAT_LncFusion/CTL_E2_v4
for s in MCF7_CTL MCF7_E2; do
  f=/data4/cxk/CTAT_LncFusion/$s/final
  python scripts/cluster_and_tier_isoforms.py --sample "$s" \
    --entities "$f/$s.fusion_isoforms.entities.tsv" \
    --sequences "$f/$s.fusion_isoforms.reference.fa.gz" \
    --final-tsv "$f/$s.ctat-LR-fusion.fusion_predictions.tsv" --output-dir "$run/tiers"
done
bash scripts/run_v4.sh prepare "$run" \
  --tier "$run/tiers/MCF7_CTL.01_clustered_all.tsv" /data3/LFF_data/data/MCF7_CTL.pass.fq.gz \
  --tier "$run/tiers/MCF7_E2.01_clustered_all.tsv" /data3/LFF_data/data/MCF7_E2.pass.fq.gz
```

每个 --tier 接受一个 01 表和对应四行式 FASTQ。使用 support_read_ids 精确匹配 FASTQ 标题首字段，缺失或重复时停止。使用本项目新生成的表时把上面的 tiers 路径换成各样本 final/isoform_tiers 下的实际路径。

## 两种输入共用的后续命令

```bash
export THREADS=8
base=/data4/cxk/longread_data
bash scripts/run_v4.sh rna "$run" \
  /data3/LncFusion/Lib/LncFusion_v1_CTAT/ctat_genome_lib_build_dir/ref_genome.fa \
  "$base/references/gencode.v44.annotation.gtf.gz" &&
conda activate fusion-functional &&
bash scripts/run_v4.sh orf "$run" \
  "$base/databases_lite/Pfam/Pfam-A.hmm" \
  "$base/databases_lite/uniprot/uniprot_sprot_human.dmnd"
```

参考 FASTA 需要 .fai。minimap2 使用 splice:hq，允许两个亲本具有不同基因组方向。要求同一 read 两侧 MAPQ ≥20、比对长度各 ≥50 bp、identity ≥0.85，检查方向、歧义与竞争片段。严格锚定和内部边界救援保留声明断点，21–100 bp 扩展救援需要至少两条支持。按基因组剪接链聚类（5 bp 容差），主导链占比 ≥60% 时，选择边界最接近中位数的实际 read，从参考基因组按转录方向拼接其覆盖区间。主导链 ≥3 reads、占比 ≥80%、中位 identity ≥90% 为 HQ。

- rna/06_all_reference_projected_isoforms.fa.gz 包含全部成功的样本级序列。06_reference_projected_isoform_audit.tsv.gz 记录失败原因。此处 feature_id 按样本构建，06_best_hc 文件不能用作跨样本去重结果。
- terminal/isoform_level_terminal_evidence.tsv 记录注释支持。YES 要求同一条合格 read 距左 TSS 和右 TTS 各 ≤50 bp，且每侧 CDS 边界与端点命中同一亲本转录本。GENCODE v44 仅用于审计。缺少 CDS 的 lncRNA 或未收录伙伴也会得到 NO，不能据此判定截短。
- orf/ 下 TransDecoder 默认最短 100 aa，DIAMOND 检索 Swiss-Prot，HMMER 扫描已 hmmpress 的 Pfam-A，每条 RNA 最多保留一个预测 ORF。使用 read_supported_fusion_rna_sequences.fa.transdecoder.cds 和 .pep 获取核酸和蛋白，final_orfs.pfam.domtblout 查看结构域。
- isoform_orf.tsv 汇总所有参与重建的样本簇。structure_id 按基因对、投影断点和两侧内部剪接边界归并，忽略最外端覆盖差异。orf_predicted 为 NA 表示无可用 RNA。crosses_junction 只说明坐标跨越断点，需结合 orf_strand 判读，不能证明翻译或亲本读框保持。characterization/summary.json 的统计按样本级序列计算。

所有成功序列均进入 ORF，包括低支持和无端点支持的序列。若没有可用序列或没有候选肽，ORF 工具会停止，请查看 RNA 审计及运行日志。
