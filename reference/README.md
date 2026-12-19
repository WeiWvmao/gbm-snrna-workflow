# 准备图谱和特征面板

该脚本读取使用者按授权在本地准备的 GBM-space 计数矩阵。依据 [GBM-space 门户](https://www.gbmspace.org/) 的 `GBM_LEAP_annotations_v2.18_12_24.h5ad` 文件结构编写。脚本不联网。对其他版本应先核对 X 的单位、稀疏格式、基因轴及标签含义。

`query_genes.tsv` 包含 `gene_id`（唯一 Ensembl ID）与 `symbol` 两列，列出所有查询基因。提供一份完整的符号表，基因 ID 版本号的写法应与图谱一致。运行前确认 X 的列顺序与 `raw/var/ENSEMBL` 一致，脚本在 `var/ENSEMBL` 可用时额外检查。

```sh
python reference/prepare.py inputs/GBM_LEAP_annotations_v2.18_12_24.h5ad work/query_genes.tsv work/ref
Rscript reference/to_rds.R work/ref
```

输出为 `ref/reference.rds`、`ref/labels.tsv`、`ref/features.txt` 与用于复核的中间表。参考计数矩阵保留所有基因，列名为 ref 加原文件从 0 开始的行号。输出和输入一起保存在个人计算环境中。

1. 按原行序中供者编号的连续区段抽样，每段随机选取约 3.6% 的相邻行，至少一行。未覆盖的细类各随机补一核，随机种子 201219。保留这些行能降低内存消耗，同一段内的核可能相似。记录源文件校验和与入选行号，不能把这个子集称作全图谱迁移。
2. 用 `cell_status` 识别恶性与微环境，`annotation_coarse` 和 `annotation_granular` 提供中类与细类。恶性中类向上归并采用 [de Jong 等图 1c](https://www.nature.com/articles/s41586-026-11234-8) 的四组。其他谱系的 coarse 复制 middle。
3. 对所有入选的参考核先用全基因总量换算每万分子表达。只选查询也有、在至少 10 个参考核中检出、且基因名不以 MT-、RPS 或 RPL 开头的基因。按 log1p 均值分 20 个等宽区间，在区间内标准化 log(方差 / 均值)。按标准化值降序、Ensembl ID 升序保留前 2,000 个。
4. 所有标签共享一个参考 PCA。每个查询文库只投影一次，细类权重逐层累加，详见[表达复核](../annotation/README.md)。

## 可选的非肿瘤脑对照转换器

如果已经按 [identity 输入格式](../identity/README.md) 准备了 `inputs/controls.tsv`，可以跳过转换。若持有 Siletti 和 GSE279180 相应版本原始计数，可在 expression 完成后运行以下命令。

```sh
python reference/controls.py work/query_genes.tsv work/controls --sil inputs/siletti --ms inputs/ms
```

Siletti 输入为该目录下的 `raw/HumanBrainCellAtlas_v1_All_non_neuronal_cells.h5ad` 和 `raw/HumanBrainCellAtlas_v1_All_neurons.h5ad`。保留至少 300 个记录的行，按供者、细胞类及大脑皮层与其他部位分层抽样。MS 输入为 `raw/annotations/GSE279180_sn_atlas.h5ad`，供者键取 patient_id 的首个空格分隔字段。核对输出的 `control_qc.tsv` 与原数据标注、同人多块组织对应关系后，将 `work/controls/controls.tsv` 复制到 `inputs/controls.tsv`。清单内的相对路径均以仓库根目录为基准。
