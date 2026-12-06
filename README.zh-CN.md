# PseudoFinder

[English](README.md)

PseudoFinder 用一条或多条查询蛋白在一个目标基因组中识别候选假基因和候选编码位点。

## 从源码运行

在仓库根目录使用 Python 3.11 或更高版本，确保 PATH 中有 `miniprot` 和 `diamond`。位点触发结构复查时，还需安装 `genewise` 并配置其数据文件。

```python
from pseudofinder import run_simple

results = run_simple("query.faa", "genome.fa", "results", gff="annotation.gff3")
```

```sh
python -m pseudofinder simple --query query.faa --target genome.fa --out results --gff annotation.gff3 --threads 8
```

## 运行模式

安装后可以使用 `pf` 命令。三种模式都使用一个目标基因组 `--target`、一个结果目录 `--out` 和可选的目标注释 `--gff`。原来的位置参数命令和 `run_pseudofinder` 接口仍可使用。

| 模式 | Query 输入 | 当前输出 |
| --- | --- | --- |
| `simple` | `--query` 蛋白 FASTA | 每条原始 query 一份 CSV、GFF3、伪 CDS 和伪蛋白 FASTA |
| `family` | `--query` 蛋白 FASTA，可用 `--query-metadata` 保留 OG 和权重 | 一个家族的逐代表证据，以及完全相同的 CDS 结构的支持统计 |
| `genome` | `--orthogroups Orthogroups.tsv --proteomes proteomes/` | 各 OG 的逐代表证据、带 OG 标识的结构支持表和 `query_sources.tsv` |

```sh
pf family --query p450.faa --target genome.fa --out results/p450
pf genome --orthogroups Orthogroups.tsv --proteomes proteomes/ --target genome.fa --out results/genome
```

`Orthogroups.tsv` 首列为 `Orthogroup`，其余列名为物种 ID。每行一个 OG，物种单元格可为空，也可写入逗号分隔的蛋白 ID。每个物种须有同名的 `<species>.faa` 或 `<species>.faa.gz`，蛋白 ID 对应 FASTA 标题的第一个字段。PF 按物种和蛋白 ID 查找序列，按 OG 去冗余，并在比对前检查缺失或重复的 ID。`query_sources.tsv` 保留每条 query 的 OG、物种和原始蛋白 ID。

Python 接口为 `run_simple(query_fasta, genome_fasta, output_dir, ...)`、`run_family(query_fasta, genome_fasta, output_dir, ...)` 和 `run_genome(orthogroups, proteomes_dir, genome_fasta, output_dir, ...)`。当前家族和全基因组入口汇总已有结构证据，家族共识结构及跨 OG 位点归并将在各模式中单独实现。`--miniprot-mode` 继续控制 miniprot 的扫描方式。

### 简单模式输出

每条原始 query 都参与比对。单条和多条输入使用相同的目录布局，`queries.tsv` 将原始 ID 映射到 `queries/qNNNNNN/`。每个目录的四个主文件通过 `locus_id` 对应：

- `loci.csv` 有 14 列，每个位点一行，记录坐标、分类、最终工具、query 覆盖率、失活事件计数和最佳已知注释。最佳已知注释取覆盖候选 CDS 碱基最多的同链基因或假基因。没有符合条件的条目时留空，其他重叠可在明细里查看。
- `predictions.gff3` 记录 `protein_match → match_part → 失活事件` 层级，顶层保留 query、分类、覆盖率、失活计数和最佳已知注释等摘要属性。跨块事件的各段共享 `event_id`，计为一次事件。坐标为 1-based 闭区间。起止坐标相同时，`interbase=true` 表示该参考碱基之后的碱基间位置，无此标记则表示单碱基跨度。
- `pseudo_cds.fna` 保存按编码方向拼接的原始基因组碱基。
- `pseudo_aa.faa` 保存选中比对的预测蛋白，移码和提前终止用 `X` 表示。

完整信息放在 `details/annotation_overlaps.tsv`、`details/models.tsv` 和 `details/disruptions.tsv`，分别按重叠 feature、模型和事件片段逐行记录，并通过 `locus_id` 连接主表。模型明细保留选中标记、评分和 GeneWise 触发与复查状态。

已知编码 CDS 重叠参与 GeneWise 复查和选模。触发注释筛选的位点仍会写入简单模式报告，包括 GeneWise 复查后解析为已知编码结构的位点。CSV 和 GFF3 的 `query_coverage` 是 0–1 的小数。CSV 的 `candidate_overlap_pct` 和 `annotation_overlap_pct` 是 0–100 的百分数，分别以候选 CDS 和已知注释的 CDS 或 feature 区间为分母。无命中的 query 会得到只有表头的表格和 GFF3，以及空 FASTA。升级到此输出格式时使用新结果目录。

### 家族和全基因组模式的 query 去冗余

查询 FASTA 可以包含多条蛋白，ID 须唯一。家族和全基因组模式先合并全长完全相同的蛋白，再用 MMseqs2（PATH 上的 `mmseqs`）聚类。每个成员都须与其代表直接比对，默认氨基酸 identity 至少为 80%，比对须覆盖双方各自至少 80% 的长度。如果 MMseqs2 在输入中找不到任何可用的种子，PF 使用精确去重的结果。可用 `--query-min-identity` 和 `--query-min-coverage` 调整阈值，或用 `--no-query-deduplication` 逐条比对。可通过 `--query-metadata` 提供 TSV，表中须有 `query_id` 列，可选 `orthogroup` 和 `weight`。有 OG 标签时在各组内聚类，空标签归为同一组。每条成员默认权重为 1，也可填写有限的非负权重。

`--query-batch-size` 控制每批进入 miniprot 的代表蛋白数，默认 128。每条代表独立完成位点归并、DIAMOND 评分和 GeneWise 判定，DIAMOND 和 GeneWise 共享 `--threads` 限定的工作池。单条代表的多个 GeneWise 位点也可以同时使用空闲 worker。多 query 模式会把目标基因组载入内存，并省略原始 GFF3 中的 miniprot 比对详情行。

`query_representatives.faa` 保存参与基因组比对的代表序列，`query_members.tsv` 记录原始成员与代表的对应关系、OG 和成员权重。`queries.tsv` 记录代表的结果目录、成员数和权重之和。顶层 `loci.tsv` 汇总各代表的记录并附上 `query_id`。`locus_support.tsv` 按染色体、链方向和完全相同的最终 CDS 坐标，统计支持该结构的代表数（`query_count`）、这些代表对应的原始成员数，以及成员的总权重（`support_weight`）。基因组比对证据由代表序列提供，成员数和权重来自聚类。

原始 miniprot 输出和窗口表保存在 `raw/miniprot/`。用相同输入和分析参数续跑时，会复用代表与成员的对应关系、已完成的窗口和 query 结果。续跑时可以调整 `--threads`。旧版本的多 query 任务会按原来的 query 集合续跑。要对同一输入启用聚类，请使用新输出目录。

单 query 和多 query 作业自动共享 miniprot 索引，query FASTA 和输出目录可以不同。默认分窗缓存目录以 `w500000-s250000` 结尾，表示 500 kb 窗口和 250 kb 步长，内含分窗 FASTA、`.mpi` 和 `index.json`。参数签名包含目标 FASTA 文件哈希、miniprot 可执行文件哈希、扫描模式、窗口大小、步长和建索引参数。可用 `--index-cache-dir` 或 `PSEUDOFINDER_INDEX_CACHE` 指向作业都能访问的共享路径。默认使用 `XDG_CACHE_HOME` 或 `~/.cache` 下的 `pseudofinder/miniprot`。

默认在未屏蔽基因组上按 500 kb 窗口、250 kb 步长扫描。每个 miniprot 进程使用一个线程，空闲 worker 立即领取下一个窗口。结果按基因组窗口顺序汇总，确保模型选择可复现。`threads` 控制窗口和 GeneWise 任务的并发数，同时控制 DIAMOND 线程数。分窗参数为 `-p 0.2 -N 200 --outs 0.1`。可用 `miniprot_mode="genome"` 或 `--miniprot-mode genome` 一次扫描全基因组。miniprot 命中换回基因组坐标后，只对完全相同的比对去重，按扫描顺序保留第一条，再进行位点归并和注释过滤。去重要求染色体、链方向、完整 CDS 坐标、query 与基因组比对区间、CIGAR、翻译肽序列和失活事件都一致。原始窗口比对及其坐标表保存在 `raw/miniprot_windows/`。

提供 GFF3 时，PF 按同一编码转录本的相邻 CDS 间隔估算内含子长度。注释含 `protein_coding` 基因标签时，只统计明确标注的编码基因。没有该标签时，用未标注类型且含 CDS 的基因。按染色体、链方向和间隔坐标去重，取最近秩法的 P99，再乘以 5 作为 miniprot 的 `-G`。可用 `--max-intron`（Python 参数 `max_intron`，单位 bp）显式覆盖。缺少 GFF 或没有可统计的编码内含子时，分窗模式沿用 miniprot 默认值，全基因组模式使用 `-I`。自动计算时，`evidence.json` 和多 query 的 `run.json` 记录内含子数量、P99 和实际传给 miniprot 的 `-G`。如果有效参数发生变化，请用新的输出目录，已有 miniprot 索引仍可复用。

可直接传入完整 GFF3。候选 CDS 与同一条同链编码基因的 CDS 重叠至少 50%，或被多个同链编码基因的 CDS 完全覆盖时，过滤该模型。已有假基因仍可进入判定。省略 `gff` 即可跳过注释过滤。

DIAMOND 计算预测肽对原始查询蛋白的覆盖度，提前终止和移码用 `X` 表示。默认覆盖度低于 90% 时，在 miniprot 位点两端各扩 1 kb，用 GeneWise 重建结构。普通复查要求新模型通过注释过滤，并且共有 CDS 至少占较短模型 CDS 的一半。PF 用 query 覆盖率和 CDS 占比的调和平均值给合格模型排序。CDS 占比是 CDS 并集长度除以首尾 CDS 之间的总跨度。同分时优先保留 query 覆盖度更高的模型，再同分则保留当前模型。

只要有通过注释过滤的 miniprot 模型，其 CDS 块之间的间隔占总跨度超过 50%，就优先对整个候选位点加 flank 做一次 GeneWise。这个触发条件也适用于没有 GFF 的输入，可用 `--intron-fraction-threshold` 调整。默认要求新模型覆盖原候选至少一个 CDS 块的一半，且新模型至少一半的 CDS 位于候选跨度内。如果评分更高的新模型符合注释筛选条件，PF 会将位点标为已解析到已知编码 CDS。简单模式输出重建模型，并在 `details/models.tsv` 记录这项判定。采用另一套输出格式时，`evidence.json` 保留相关模型，`loci.tsv` 省略该位点。

同一染色体、同一链上的 miniprot 模型，如果共有 CDS 覆盖较短模型 CDS 的至少 50%，就归到同一个位点。通过中间模型相连的命中也会合并。只要合并位点有模型通过注释过滤，即使 query 覆盖度达标，也会跑一次 GeneWise。GeneWise 窗口覆盖通过过滤的模型，两侧各加 `flank`（默认 1 kb）。当长 intron 规则未触发时，编码 CDS 重叠复查优先于合并复查，并在邻近注释 CDS 处截短扩展区间。

通过注释过滤的候选位点，只要有模型与同一条同链编码基因的 CDS 重叠超过候选 CDS 的 10%，也会触发 GeneWise。复查以候选的未注释 CDS 为锚点，遇到邻近注释 CDS 时截短两侧扩展区间。新模型须得到 DIAMOND 支持、覆盖至少一半的未注释锚点，并将编码 CDS 重叠降至阈值以内。满足这些条件时，即使 query 覆盖度下降，也可替换疑似拼接模型。阈值可用 `--coding-overlap-threshold` 调整。

原位置参数命令、家族和全基因组模式使用每个 query 的 `loci.tsv`，记录最终模型的 CDS 占比和评分、GeneWise 的触发原因和锚定模型，以及最终模型与单个已知编码基因的最高 CDS 重叠比例。`predictions.gff3` 和 `predicted_proteins.faa` 保存选中的结构和肽序列。`evidence.json` 保留运行参数、GeneWise 窗口和锚点，以及各模型的注释重叠、失活坐标、query 覆盖率、CDS 和 intron 占比及评分。`raw/` 保存外部软件输出。预测 GFF3 和位点 TSV 使用 1-based 闭区间，窗口坐标表和 JSON 使用 0-based 半开区间。

## 工具开发约定

显式传入输入和输出路径、科学参数和计算资源设置。导入包时不会启动分析。新增分析接口时，说明所用格式、标识符、坐标约定、单位和输出。供复用的 Python 接口使用英文 NumPy 风格文档字符串。
