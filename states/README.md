# 逐核记录身份、状态与转录程序

身份判定先决定每个核进入哪个分支。分支内使用 [GBM-space](https://www.gbmspace.org/) 做标签迁移，找到参考图谱中表达最相似的状态。同时给恶性分支计算 [Nomura 等补表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081307/) 中的连续程序分数。全谱系迁移独立核对表达倾向，保留全部核和原身份判定。

## 输入和运行

先完成 [图谱准备](../reference/README.md) 和 [身份判定](../identity/README.md)。从仓库根目录运行。所有 TSV 有标题行，以制表符分隔，核名跨文库唯一。

- `work/query.rds` 和 `work/ref/reference.rds` 为带行列名的 R 稀疏计数矩阵（dgCMatrix），行是完整基因集的唯一 Ensembl ID，列是核。查询为去环境 RNA 后的计数。脚本先依全基因总量归一化至每万分子取 log1p，再选面板。
- `work/gates.tsv` 每核一行，含 cell_id、library、donor、region、family、lineage、tier。M_support 和 M_possible 进入 malignant 分支，Other_host 中的 Myeloid 进入 myeloid 分支。其他核保留在总表。
- `work/ref/labels.tsv` 含 cell_id、lineage、fine、middle、coarse。lineage 为 malignant、myeloid、other。每个 fine 唯一对应上级标签。
- `inputs/nomura.xlsx` 是自行准备的作者补充工作簿 `41588_2025_2167_MOESM2_ESM.xlsx`，含 TableS2。转换脚本使用 Python 标准库，按 `work/query_genes.tsv` 中的 gene_id 和 symbol 匹配。

```sh
Rscript states/transfer.R all work/ref/reference.rds work/ref/labels.tsv work/query.rds work/gates.tsv work/ref/features.txt work/global.tsv
Rscript states/transfer.R malignant work/ref/reference.rds work/ref/labels.tsv work/query.rds work/gates.tsv work/ref/features.txt work/malignant.tsv
Rscript states/transfer.R myeloid work/ref/reference.rds work/ref/labels.tsv work/query.rds work/gates.tsv work/ref/features.txt work/myeloid.tsv
python states/panel.py inputs/nomura.xlsx work/query_genes.tsv work/panel.tsv
Rscript states/programs.R work/query.rds work/gates.tsv work/panel.tsv work/programs.tsv
Rscript states/merge.R work/calls.tsv work/gates.tsv work/global.tsv work/malignant.tsv work/myeloid.tsv work/programs.tsv work/annotation.tsv
```

## 读懂总表

`work/annotation.tsv` 以 gates 的所有核为分母。合并前核对唯一键、文库、身份等级及各分支覆盖范围。未进入的分支留空，空白与程序分数为零有不同含义。

|字段|解释|
|---|---|
|donor、region、library、family|来源与表达谱系|
|tier、identity_*|身份等级、理由和染色体证据，区分支持恶性和倾向恶性|
|atlas_*|全谱系表达核对。恶性细类权重相加超过一半为 M，低于一半为 H，距一半不足 1e-10 记 tie。只在胜出一侧取最高权重细类。核对结果不改变分支。|
|malignant_*|按最高权重细类上卷，主要使用 middle 九个中类，另存 fine 与 coarse|
|myeloid_*|参考中排除 Ambiguous (TAMs)，具体状态看 fine|
|program_*|恶性分支保留 12 个原始分数与 10 个汇总分数。MES 可以与其他程序同时活跃。|

## 计算细节

分支使用固定特征表，重新计算参考主成分并逐文库查找锚点（两组数据中相似的核）。Seurat 5 使用前 30 个主成分，pcaproject 投影，k.anchor 为 5，k.score 为 30，Annoy 50 棵树，k.weight 为 50。参考种子 201219，查询种子在此基础上加文库在 gates 中首次出现的序号，从 1 起。锚点少于 50 时停止。用 `.scores.tsv` 核查所有细类权重，用 `.anchors.tsv` 核对计数与种子。max_score 是选中细类的转移权重。

恶性分层按 [de Jong 等图 1c](https://www.nature.com/articles/s41586-026-11234-8) 归并。

|中类|汇总类|
|---|---|
|OPC-like、OPC-NPC-like、OPC-neuronal-like|NPC-OPC-like|
|NPC-neuronal-like|NPC-neuronal-like|
|AC-progenitor-like、AC-gliosis-like、Gliosis-like、Hypoxic|AC-gliosis-hypoxia|
|Proliferative|Proliferative|

从补表 2 取第 2–10、13–15 个程序。每个符号只保留唯一匹配的基因 ID，每个程序至少要有 20 个检出基因。核对 `work/panel.tsv.mapping.tsv` 和 `work/programs.tsv.features.tsv` 可查看多重匹配、未匹配和未检出的基因。以所有选中恶性核中至少检出一次的基因为背景。[AddModuleScore](https://satijalab.org/seurat/reference/addmodulescore) 按平均表达分 24 档，每个签名基因抽取 100 个同档对照，种子 1。逐核取 ExN 和 NRGN 中较大值为 NEU，同理合并两个 Stress 程序，Cycling 单列。所有标签与程序均源自 RNA。
