# vsiRNA pipeline

- 可选的 Conda 安装方式：

```bash
conda create -n vsirna -c bioconda -c conda-forge python=3.12 cutadapt bowtie mirdeep2
conda activate vsirna
command -v bwa_sam_converter.pl
```



## 0. 数据质控

```bash
PROJECT_DIR=/path/to/vsirna-pipeline
READS_DIR=/path/to/raw_fastq
REFERENCE=/path/to/virus_genome.fasta
OUT_DIR=/path/to/results/run_001
ADAPTER=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
THREADS=16
MISMATCHES=0
CONVERTER="$(command -v bwa_sam_converter.pl)"

mkdir -p "$OUT_DIR"/{00_trimmed,01_collapsed,02_alignment,03_summary,logs,reference}
cp "$REFERENCE" "$OUT_DIR/reference/virus.fasta"
```

### 1. 去接头并筛选 18–30 nt reads

逐个样本运行。若使用不同接头或不同长度阈值，只在此步修改并记录参数。

```bash
for READ_FILE in "$READS_DIR"/*.fq.gz; do
  [[ -f "$READ_FILE" ]] || continue
  FILE_NAME=$(basename "$READ_FILE")
  SAMPLE=${FILE_NAME%.gz}
  SAMPLE=${SAMPLE%.fastq}
  SAMPLE=${SAMPLE%.fq}
  cutadapt -j "$THREADS" -a "$ADAPTER" --minimum-length 18 --maximum-length 30 \
    -o "$OUT_DIR/00_trimmed/$SAMPLE.trimmed.fastq.gz" "$READ_FILE" \
    > "$OUT_DIR/logs/$SAMPLE.cutadapt.log" 2>&1
done
```

### 2. 去冗余并保留每条序列的原始丰度

生成的 FASTA header 为 `>sample_N_x<count>`，其中 `_x<count>` 是后续 ARF 统计所需的序列丰度标记。

```bash
for TRIMMED in "$OUT_DIR"/00_trimmed/*.trimmed.fastq.gz; do
  SAMPLE=$(basename "$TRIMMED" .trimmed.fastq.gz)
  python3 "$PROJECT_DIR/bin/collapse_fastq.py" "$TRIMMED" \
    "$OUT_DIR/01_collapsed/$SAMPLE.collapsed.fasta" --sample "$SAMPLE"
done
```

### 3. 构建病毒基因组 Bowtie 索引

```bash
bowtie-build "$OUT_DIR/reference/virus.fasta" "$OUT_DIR/reference/virus" \
  > "$OUT_DIR/logs/bowtie-build.log" 2>&1
```

### 4. 将 collapsed reads 比对到病毒基因组

默认 `MISMATCHES=0`，即精确匹配。需要容许错配时，例如设置 `MISMATCHES=1`，请在分析记录中明确说明。`-a` 会保留全部比对位置，避免直接丢弃多重比对 reads。

```bash
for COLLAPSED in "$OUT_DIR"/01_collapsed/*.collapsed.fasta; do
  SAMPLE=$(basename "$COLLAPSED" .collapsed.fasta)
  bowtie -f -v "$MISMATCHES" -p "$THREADS" --best --strata -a \
    "$OUT_DIR/reference/virus" "$COLLAPSED" \
    --al "$OUT_DIR/02_alignment/$SAMPLE.mapped.fasta" \
    -S "$OUT_DIR/02_alignment/$SAMPLE.sam" \
    > "$OUT_DIR/logs/$SAMPLE.bowtie.log" 2>&1
done
```

### 5. 将 SAM 转换为 miRDeep2 ARF

```bash
for SAM in "$OUT_DIR"/02_alignment/*.sam; do
  SAMPLE=$(basename "$SAM" .sam)
  perl "$CONVERTER" -i "$SAM" -a "$OUT_DIR/02_alignment/$SAMPLE.arf" \
    > "$OUT_DIR/logs/$SAMPLE.arf-conversion.log" 2>&1
done
```

### 6. 统计 vsiRNA 丰度

```bash
python3 "$PROJECT_DIR/bin/summarize_arf.py" \
  --input "$OUT_DIR"/02_alignment/*.arf \
  --output "$OUT_DIR/03_summary/vsiRNA_by_length_5p_nt.tsv"
```

## 输出目录

```text
results/run_001/
├── 00_trimmed/<sample>.trimmed.fastq.gz      # 去接头后的 18–30 nt reads
├── 01_collapsed/<sample>.collapsed.fasta     # 去冗余序列及其丰度
├── 02_alignment/<sample>.{sam,arf}           # Bowtie 与 miRDeep2 比对结果
├── 03_summary/vsiRNA_by_length_5p_nt.tsv     # 最终统计表
├── logs/                                     # 各步骤日志
└── reference/virus.fasta 与 Bowtie 索引
```

## 最终统计表

`vsiRNA_by_length_5p_nt.tsv` 为最终结果文件，包含：

| 字段 | 含义 |
| --- | --- |
| `sample` | 由 ARF 文件名得到的样本名 |
| `reference_id` | 病毒 FASTA record ID |
| `strand` | `+` 或 `-` 比对链 |
| `read_length` | 去接头后 read 长度 |
| `five_prime_nt` | 测序 read 的第一个（5'）碱基 |
| `unique_sequence_count` | 分组中的不同 read 序列数 |
| `alignment_count` | 分组中的 ARF alignment record 数 |
| `raw_read_count` | 所有报告 alignment 的 collapsed count 之和 |
| `weighted_read_count` | 每条 read 的 count 按其比对数均分后的总和 |

也可对已有 ARF 文件直接统计：

```bash
python3 bin/summarize_arf.py -i /path/to/*.arf -o summary.tsv
```

## 可重复性说明

每次运行应保存：完整命令行、病毒参考 FASTA 的校验和、接头序列、软件版本和非默认错配参数。本流程不自动执行宿主、rRNA 或 tRNA 去除；若实验设计需要该步骤，请在病毒比对前加入单独、可记录的 depletion 步骤。比对结果仅表示 reads 匹配提供的病毒参考，不能单独证明其病毒来源。

## License

MIT，见 [LICENSE](LICENSE)。
