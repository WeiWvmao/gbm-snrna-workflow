# 质控、表达注释和染色体信号

**联合分析回答核的表达像哪类细胞。逐文库分析回答它与同库参考相比，哪些染色体区段的表达偏高或偏低。** 两者通过唯一核编号 `cell_id` 关联。参考库独立建立，核心和外周各算一次。

本流程先用同一套参考完成全谱标签迁移，再将表达证据与同库染色体偏移逐核核对。可以分阶段检查输入输出。

## 运行顺序

所有命令都从仓库根目录执行。Python 需要 h5py、anndata、numpy、pandas、scipy、scanpy、scikit-learn、harmonypy、igraph、leidenalg 和 UMAP 的相应依赖。R 需要能从命令行调用 Rscript、Matrix 和 Bioconductor decontX。准备充足内存与磁盘，脚本同时保留多个稀疏计数矩阵和稠密主成分输入。R 合并的稀疏矩阵非零元素总数不得超过 32 位有符号整数上限。

1. 准备 UTF-8 制表符文件 `inputs/libraries.tsv`，含 `library donor region filtered_h5 raw_h5 singlets` 六列。每位供者有一个 P 外周和一个 T 核心文库。文库名使用唯一的字母、数字、下划线、点和连字符组合，以字母或数字开头。三个路径相对该清单解析，也可用绝对路径。前两个指向同一文库的 10x filtered、raw RNA H5，基因轴应为相同顺序的 Ensembl ID，名称为基因符号。最后一列指向 DoubletFinder 保留的原始条码，每行一条、无表头，可 gzip 压缩。
2. 执行 `python -B workflow.py expression`。首次运行需要空输出目录。默认按首库基因符号去重，重复项加数字后缀。核编号为 `library|barcode`。
3. 执行 `python -B workflow.py transfer`。对照 `work/annotation/cluster_review.tsv` 和 `sub_review.tsv`，核查分群、标志与参考候选数。
4. 执行 `python -B workflow.py chromosomes`。[profiles.R](profiles.R) 按核编号读取 `work/review.tsv`，逐库独立选参考。

`work/query.rds` 保存全基因去污染计数，行为 Ensembl ID、列为保留的核。`work/query_genes.tsv` 记录基因顺序。`work/graph.h5ad` 保存图和降维坐标，表达量另存。`work/libs/<library>/expression.npz` 为核 × 基因的 SciPy CSR 矩阵，数值为去污染计数按每万分子归一化再取 log1p，行列分别对应同目录的 `cells.tsv`、`genes.tsv`。核表的 `cluster` 对应分辨率 2.2，`coarse` 对应 1.1，`ambient` 表示校正所去除的分子比例，`native_genes` 为校正后计数 ≥ 0.5 的基因数。

## 1　从哪里开始，哪些核保留

以各文库的 filtered UMI 整数计数矩阵为起点。核查基因 ID 及顺序，确保条码在库内唯一，跨库用文库名和条码拼成唯一键。各项门槛使用去污染前的值。

1. 匹配上游 DoubletFinder 保留名单。记录名单来源和参数，不能从保留名单反推出上游参数。
2. 保留原始分子数 ≥ 1,000、检出基因数 ≥ 500、以 `MT-` 开头基因的分子比例 < 5% 的核。此集合称为 B。
3. 每库在 B 内重新运行 Scanpy Scrublet（检测疑似双核），使用原始整数计数。预期比例 0.06，20 个主成分，精确邻居，种子 42。记录分数，暂不删核。
4. 用整个 B 做下文的预分群和去污染，完成后再保留 Scrublet 分数 ≤ 0.25 的核。校正后保留小数分子数，未重新应用上述原始计数门槛。

## 2　联合分析做两次

第一轮用 B 的原始计数做预分群。第二轮用去污染后且通过双核筛选的核重新选基因、建图和分群。

|步骤|参数|
|---|---|
|归一化|先用全基因总量归一化至每核 10,000，再取自然对数 log1p|
|选高变基因|Scanpy 的 Seurat 风格每库选 2,500 个，按入选文库数降序取 3,200 个，同票按首次出现顺序。建图时跳过 MT-、RPS、RPL 开头基因及 VWF、P2RY12、AQP4、EGFR、MBP、RBFOX3、PCDH15、CD3D，保留完整表达矩阵供后续分析|
|降维与校正|基因中心化并除以总体标准差（下限 0.01），截到 ±10。随机 SVD 取 36 个主成分，迭代 4 次。Harmony 以个体和部位为两个变量，55 个中心，theta=2，内外循环各最多 12 次|
|建图与分群|18 邻居，igraph 无向 Leiden，迭代 3 次，随机种子 42。预分群分辨率 1.1，最终在同一邻居图上独立运行 1.1 和 2.2，后者用于逐群审阅。UMAP 最小距离 0.32，125 次迭代|

**两轮之间逐库运行 DecontX。** 从原始液滴矩阵中选择未进入 filtered 矩阵且分子数为 10–80 的液滴作为环境 RNA 背景。[decontaminate.R](decontaminate.R) 将每库预分群、整数计数和背景交给 decontX。种子 12345，初始 delta 为 (10, 10)，允许估计 delta，最多 500 次，收敛阈值 0.001。检查每核校正后总量为正且不超过原总量，保存去除的分子比例。

记录文库顺序、特征顺序、软件版本和输入文件的校验和。

## 3　谱系和参考核

逐群比较基因均值和检出率。对标志、图谱或质量出现分歧的群，利用全体核已有表达图中的群内连边再做一次 Leiden。各核保留自己的证据。图谱大类与最高扩展标志同时支持的髓系、内皮和 T/NK 核可进入相应参考候选，具体规则见[逐核表达复核](../annotation/README.md)。

[cna.R](cna.R) 包含固定的标志基因面板和核级规则。每库调用一次。

```r
source("preprocess/cna.R")
cells <- select_references(log_cp10k, cells)
table(cells$ref)
```

* `log_cp10k` 以基因符号为行、核编号为列，取校正后的每万分子 log1p 表达。只读面板基因即可，归一化分母仍用全部基因。
* `cells` 按相同顺序提供 `cell_id`、`library`、`native`（去污染后总分子数）、`candidate`（MY 髓系、EC 内皮、TNK 淋巴中的 T 或 NK，其他用 `-`）、`review`（逻辑值，TRUE 表示排除出参考）。血管壁、成纤维细胞和成熟少突不作为参考。
* 面板至少检出两个基因才计分，检出要求校正计数 ≥ 0.5。面板分数取所有可用面板基因的平均表达。目标必须强于所有竞争面板，细胞周期基因检出少于两个，且未被标记复查。TNK 取 T、NK 两面板较高分，与髓系比较时用 MyCore 减少共享免疫标志干扰。
* 所有合格核都保留，参考类别分开使用。记录各库各类数量、参考亚群比例和更换参考后的偏移。数量少时均值更容易受个别核影响。

## 4　生成连续染色体表达谱

在 R 中先按各作者说明准备 [infercna](https://github.com/jlaffy/infercna/tree/84fb430d59bc33773f45d8713dd054b0061ef922)、[scalop](https://github.com/jlaffy/scalop/tree/d187f6ff89484425f1b8b7be22e2896b1d4869e6) 和 [GBM-CARE-WT 的 refCorrect2](https://github.com/dravishays/GBM-CARE-WT/blob/383b0a320f0993a4529167cdb591dac63e103674/R/GBM-CARE-WT_CNA_utils.R)，配置与 infercna 一致的 hg38 基因坐标。使用每库全部保留核的去污染表达，单独计算每百万分子表达，按库内平均表达选前 6,100 个基因、保持原行序。输入为基因符号 × 核的稠密数值矩阵。每个参考至少需 3 个核，不能运行时函数会指出缺少哪组。

```r
# hg38 列名为 symbol、chromosome_name、start_position。染色体编号无 chr 前缀。
signals <- profile_library(upm, cells, hg38, infercna, refCorrect2)
windows <- names(signals$n_genes)[signals$n_genes >= 3 & grepl("_", names(signals$n_genes))]
glial_profiles <- signals$MY[cells$display == "Glia", windows, drop = FALSE]
```

infercna 用前 6,000 个基因、100 基因滑窗进行平滑，取 22 条常染色体。三套参考分别运行 refCorrect2，noise=0.1、zero_inflate=FALSE。在 10 Mb 窗口和整条染色体上分别求基因均值，再扣同库该参考核的残留均值。输出的 MY、EC、TNK 均为核 × 特征矩阵。窗口如 `7_0` 表示第 7 号染色体前 1,000 万碱基，`c7` 为整条平均。相邻窗口可能共享平滑信息。只跳过平滑函数在末尾补出的至多两行数字占位符，其他无法定位的基因会触发报错。全程未做 HMM 分段，偏移的单位是相对表达，无法直接读成 DNA 拷贝数。

**进入身份审查前还需要单独分群。** `cells$display` 来自图谱和逐核表达复核。主分析仅对每库 Glia（候选胶质群，排除单列成熟少突和其他谱系）用 MY 谱聚类。选本库覆盖至少 3 个基因的窗口，免列缩放，PCA 取 25 维。每核取 30 个邻居，距离除以该核第 30 邻居距离（下限 1e−8），边权为 exp(−相对距离²)，双向取最大。igraph Leiden 使用 modularity 目标，分辨率 0.6，迭代 4 次，种子 42。每库单独编号染色体群。跨库比较取各库都通过覆盖要求的公共窗口。另行构建的 20 Mb 外部对照分数与上述 10 Mb 曲线分开保存。
