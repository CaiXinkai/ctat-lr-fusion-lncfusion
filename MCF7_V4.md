# MCF7 CTL 与 E2 的融合 RNA 序列重建和 ORF 分析

本指南适用于已有 CTAT 鉴定结果的两个样本。流程从样本内 isoform 聚类开始，只重新比对支持融合的 reads。已有的 BAM 和 CTAT 鉴定结果可直接保留。

## 1. 输入和运行环境

双样本入口使用以下目录。换服务器时请参考[分步运行说明](scripts/v4/README.md)调整参数。

| 资源 | 路径或要求 |
|---|---|
| 样本结果 | `/data4/cxk/CTAT_LncFusion/MCF7_CTL/final/` 和 `/data4/cxk/CTAT_LncFusion/MCF7_E2/final/` |
| 原始读段 | `/data3/LFF_data/data/MCF7_CTL.pass.fq.gz` 和 `/data3/LFF_data/data/MCF7_E2.pass.fq.gz` |
| GRCh38 | `/data3/LncFusion/Lib/LncFusion_v1_CTAT/ctat_genome_lib_build_dir/ref_genome.fa` 及同名 .fai |
| 端点注释 | `/data4/cxk/longread_data/references/gencode.v44.annotation.gtf.gz` |
| 功能数据库 | `/data4/cxk/longread_data/databases_lite/` 下的 Pfam/Pfam-A.hmm 及索引、uniprot/uniprot_sprot_human.dmnd |
| Conda 环境 | longread_fusion 提供 Python 和 minimap2，fusion-functional 提供 Python、TransDecoder、DIAMOND、HMMER |

每个 final 目录需要以下三个以样本名开头的文件。

```text
SAMPLE.ctat-LR-fusion.fusion_predictions.tsv
SAMPLE.fusion_isoforms.entities.tsv
SAMPLE.fusion_isoforms.reference.fa.gz
```

旧版参考 FASTA 用于样本内聚类时比较序列长度。后续 ORF 使用原始读段支持的 V4 重建序列。

## 2. 运行与续跑

首次使用可执行 `git clone https://github.com/CaiXinkai/ctat-lr-fusion-lncfusion.git ~/ctat-lr-fusion-lncfusion`。已有 Git 工作副本时直接进入仓库。

```bash
cd ~/ctat-lr-fusion-lncfusion
git pull --ff-only origin main
git rev-parse HEAD
OUT=/data4/cxk/CTAT_LncFusion
THREADS=16 nohup bash scripts/run_mcf7_ctl_e2.sh > "$OUT/CTL_E2_v4.log" 2>&1 &
echo $! > "$OUT/CTL_E2_v4.pid"
tail -f "$OUT/CTL_E2_v4.log"
```

默认输出目录为 `/data4/cxk/CTAT_LncFusion/CTL_E2_v4`。首次运行时脚本会新建目录。中断后先查看日志，按已完成的阶段选择下列一条命令。

```bash
# 两个样本的 prepare 均已完成，从 RNA 重建继续，随后运行 ORF
THREADS=16 bash scripts/run_mcf7_ctl_e2.sh rna

# RNA 重建和端点审计均已完成，仅重跑 ORF、结构域及汇总
THREADS=16 bash scripts/run_mcf7_ctl_e2.sh orf

# 需要重新提取 reads 时，另建一批结果
RUN_DIR=/data4/cxk/CTAT_LncFusion/CTL_E2_v4_rerun THREADS=16 bash scripts/run_mcf7_ctl_e2.sh
```

使用自定义 RUN_DIR 后，续跑也要指定相同路径。若日志提示 FASTQ ID 缺失，请核对建库批次和 read 名称。

## 3. 代码与功能

| 执行顺序 | 代码 | 功能 |
|---|---|---|
| 总入口 | [run_mcf7_ctl_e2.sh](scripts/run_mcf7_ctl_e2.sh) | 指定两个样本及参考库，切换 Conda 环境，依次执行聚类、重建、功能分析和汇总 |
| 阶段调度 | [run_v4.sh](scripts/run_v4.sh) | 接收 prepare、rna、orf 三种命令，传递输入和线程数 |
| 1 | [cluster_and_tier_isoforms.py](scripts/cluster_and_tier_isoforms.py) | 按融合方向、剪接类型、断点和剪接链聚类。双样本流程使用 01_clustered_all 层，保留低支持簇 |
| 2 | [prepare.py](scripts/v4/prepare.py) | 用 support_read_ids 匹配原始 FASTQ，生成每个样本的支持读段 FASTA、归属表和批次 calls.tsv |
| 3 | [06.build_reference_projected_fusion_sequences.py](scripts/v4/06.build_reference_projected_fusion_sequences.py) | 用 minimap2 重比对，核对双侧锚定、方向和比对质量，从主导剪接链的代表 read 提取基因组区间并重建 RNA |
| 4 | [08_audit_fusion_terminal_evidence.py](scripts/v4/08_audit_fusion_terminal_evidence.py) | 检查同一条跨断点 read 的双端和亲本 CDS 边界，生成全长候选标签 |
| 5 | [03_run_observed_span_orf_domain.sh](scripts/v4/03_run_observed_span_orf_domain.sh) | TransDecoder 枚举至少 100 aa 的 ORF，结合 Swiss-Prot 同源证据和 Pfam 命中，每条 RNA 最多选择一个 ORF |
| 6 | [14_characterize_final_orfs.py](scripts/v4/14_characterize_final_orfs.py) | 解析 ORF 方向、坐标、肽长和融合位置，判定是否跨断点 |
| 7 | [report.py](scripts/v4/report.py) | 关联 RNA、端点和 ORF 结果，保留重建失败记录，并生成跨样本结构 ID |

## 4. 如何选择 RNA 序列

同一条 read 的左右亲本比对各需 MAPQ ≥20、比对长度 ≥50 bp、identity ≥0.85。严格锚定和内部边界救援沿用 CTAT 声明断点。21–100 bp 的扩展锚定偏移需要至少两条读段重复支持。

主导基因组剪接链至少占合格 reads 的 60%。程序选择边界最接近该簇中位数的实际 read，按转录方向从 GRCh38 拼接其外显子区间。成功序列代表读段覆盖的 RNA 区间。HQ 与低支持成功序列均进入 ORF 分析。

全长候选要求同一条合格 read 的左右外端分别距注释 TSS、TTS ≤50 bp，并覆盖左侧 CDS 起点和右侧 CDS 终点。每侧的端点与 CDS 必须属于该侧同一亲本转录本。缺少 CDS 的 lncRNA 伙伴可能无法满足这一条件，NO 不能单独证明 RNA 截短。

## 5. 先看汇总，再追溯序列

| RUN_DIR 下的文件 | 查看内容 |
|---|---|
| `isoform_orf.tsv` | 每个样本簇的重建状态、全长标签、ORF 和跨断点结果 |
| `rna/06_all_reference_projected_isoforms.fa.gz` | 所有成功重建的 RNA，供 ORF 预测 |
| `rna/06_reference_projected_isoform_audit.tsv.gz` | 主导链比例、选中的 read、投影断点、外显子区间和失败原因 |
| `terminal/isoform_level_terminal_evidence.tsv` | 读段对双端和 CDS 的支持数量 |
| `orf/read_supported_fusion_rna_sequences.fa.transdecoder.cds` | 预测编码核酸序列 |
| `orf/read_supported_fusion_rna_sequences.fa.transdecoder.pep` | 预测蛋白序列 |
| `orf/candidate_orfs.swissprot.outfmt6` | 候选 ORF 的 Swiss-Prot 命中 |
| `orf/final_orfs.pfam.domtblout` | 最终预测蛋白的 Pfam 命中 |
| `characterization/summary.json` | 输入序列、预测 ORF 和跨断点 ORF 数量 |

比较 CTL 与 E2 时用 `structure_id` 对应同方向融合、相同投影断点和内部剪接边界的结构，外侧覆盖长度差异不参与归组。保留 `sample_id` 和 `feature_id` 追溯原始簇。多个样本簇可能对应同一结构，统计结构数量时需要去重。

`sequence_available=NO` 表示本次未取得可靠序列，此时 `orf_predicted=NA`。有序列但未选出 ORF 时为 `orf_predicted=NO`。`crosses_junction=1` 表示预测 ORF 坐标跨越融合断点，需结合 `orf_strand` 判断方向。蛋白表达和亲本读框保持仍需独立证据。
