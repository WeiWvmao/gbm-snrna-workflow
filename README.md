# GBM 单核 RNA 注释与 Visium HD 参考构建

```mermaid
flowchart TD
 A["18 份 snRNA 文库 · 9 位供者<br/>每人外周 P 与核心 T"] --> B["逐库质控 · 单核清单<br/>UMI ≥ 1000 · 基因 ≥ 500 · mt &lt; 5%"]
 B --> C["Scrublet 评分 · 初始聚类<br/>逐库 DecontX · 保留双细胞分数 ≤ 0.25"]
 C --> D["214,393 个核<br/>每万归一化 · log1p"]
 D --> E["3,200 高变基因 · 36 PCs<br/>Harmony 校正供者与区域"]
 E --> F["Leiden 聚类 · marker 检查<br/>校正前后 UMAP"]
 G["GBM-space · 12 位供者<br/>1,025,329 个核 · 99 个细类"] --> H["参考内排序 · 20,000 个基因<br/>参考 PCA · 30 PCs"]
 H --> I["查询核投影 · Seurat Anchors<br/>TransferData 细类权重"]
 D --> I
 I --> J["Undefined 弃权 · 两侧权重求和<br/>逐核判定身份 → 中类 → 细类"]
 J --> K["按核编号合并 metadata<br/>保留平票核并标记 HD 可用性"]
 F --> K
 K --> L["HD 参考 · 214,348 个有标签核"]
 J -.-> M["补充分析 B1 · 固定参考双向复核<br/>独立保存，不回写正式身份"]
 classDef blue fill:#102d50,stroke:#477caf,color:#b9dcff,stroke-width:1.5px
 class A,B,C,D,E,F,G,H,I,J,K,L,M blue
```

正式身份直接取自全量 GBM-space 迁移。214,393 个核中，147,685 个标为恶性候选，66,663 个标为宿主，45 个平票。保留了 1,958 个宿主星形胶质细胞和 2,133 个宿主 OPC。这里的身份均为转录组预测。

## Methods

### 核质控及联合表达分析

纳入 9 位供者的配对外周和核心标本。每库在提供的单核条码内保留 UMI ≥1,000、检出基因 ≥500、线粒体比例低于 5% 的核。用 [Scrublet](https://pubmed.ncbi.nlm.nih.gov/30954476/) 估计双细胞分数，预期双细胞率 0.06，使用 20 个主成分。按库用初始群和低计数空液滴运行 [DecontX](https://doi.org/10.1186/s13059-020-1950-6)，保留双细胞分数 ≤0.25 的核。环境 RNA 扣减比例仅作记录。

将校正表达按核归一化至一万并取 log1p。各库选 2,500 个高变基因，按跨库入选次数排序，经[特征过滤](preprocess/expression.py)后取 3,200 个。标准化后截断至 ±10，计算 36 个主成分。[Harmony](https://www.nature.com/articles/s41592-019-0619-0) 同时校正供者和区域，θ=2，内部簇数 55。使用 18 近邻和 [Leiden](https://www.nature.com/articles/s41598-019-41695-z) 聚类，分辨率 1.1 和 2.2。UMAP 使用 min_dist=0.32、125 次迭代、种子 42。下图两侧均为质控后同一批核，左侧基于校正前 PCA，右侧基于 Harmony 坐标。

![表达整合前后，按匿名供者着色](figures/integration.png)

### 全图谱标签迁移

采用 [de Jong 等的 GBM-space](https://www.nature.com/articles/s41586-026-11234-8) 单核参考。根据全参考每万归一化表达的均值和方差，在有查询基因符号对应、至少 10 个核检出、符号唯一且不以 MT-、RPS、RPL 开头的基因中，按 log1p 均值分 20 组，组内标准化对数方差均值比并排序，选 20,000 个基因。基因按 Ensembl ID 对齐。

对参考 log1p 表达中心化、标准化并将上限截至 10，通过稀疏矩阵算子计算前 30 个主成分。查询表达使用相同参考均值、标准差和载荷投影。为减少内存占用，[映射脚本](transfer/map.R) 将预计算投影传入局部封装的 Seurat 投影函数。使用 [Seurat 锚点迁移](https://doi.org/10.1016/j.cell.2019.05.031)，维度 1–30，k.anchor=5、k.score=30、k.filter=NA、Annoy 50 棵树、k.weight=50、种子 42。Harmony 坐标仅用于表达分析和展示。

![参考图谱与查询核分开绘制，颜色对应同一中类](figures/transfer.png)

### 逐核判定及输出

将细类权重汇总到中类，Undefined 弃权。恶性侧总权重减去宿主侧总权重得到 margin。差值大于 1e−10 判为恶性，小于 −1e−10 判为宿主，其余保留未定。先选获胜侧权重最高的中类，再取该中类中权重最高的细类。margin 表示相对支持度，未经概率校准。表达簇、marker 及染色体复核均不改写标签。

![中央为逐核身份，由内向外为身份、中类、类内供者构成](figures/identity.png)

### 使用与局限

按 `cell_id = library|barcode` 与矩阵匹配。正式输出 `work/metadata.tsv.gz` 保留所有核。建 HD 参考时取 `use_for_hd=True`，大类用 `hd_class`，中类用 `gbmspace_coarse`，细类用 `cell_subtype`。恶性中类表示表达状态。分析损伤相关星胶时需特别考虑误判，预留非肿瘤病灶星胶仅 51.03% 被迁移为宿主。详见[补充验证与 B1 敏感性分析](supplement/README.md)。

## 复现

1. 配置 Python 及 requirements.txt，另需 R、Matrix、Bioconductor decontX 和 Seurat 5。确保 Rscript --vanilla 可见这些包。使用独立空工作目录和充足的内存、临时空间。
2. 准备[文库清单](preprocess/README.md)及 [GBM-space](https://www.gbmspace.org/) 单核 H5AD。要求 X 为核×基因 CSR 原始计数，var 含唯一 Ensembl ID，obs 含 donor_id、cell_status、annotation_coarse、annotation_granular。参考索引使用 HDF5 外部链接，生成后保留原文件路径。
3. 从仓库根运行以下命令，最后一个参数换成实际 var 中的 Ensembl ID 字段。脚本针对上述全量参考的核数和特征规模。用新目录运行以保护已有输出。

```bash
python -m pip install -r requirements.txt
python smoke.py
python run.py /path/to/reference.h5ad gene_id
```

合成测试覆盖参考索引、投影、Seurat 迁移和 metadata 导出。研究数据使用分阶段脚本完成。公开入口整理了文件路径和输入适配，未从原始 H5 完整重跑公开封装。Seurat 内部投影接口可能随版本变化，升级后请先运行测试。公开内容不含研究对象逐核数据、表达矩阵和第三方图谱。原创代码沿用 MIT 许可。
