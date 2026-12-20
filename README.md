# 胶质母细胞瘤配对单核 RNA 注释

**从配对的外周和核心文库出发，给每个核保留身份、证据等级、基础亚型和待复核原因。** 每个核做一次全谱 GBM-space 标签迁移，再结合标志基因和染色体表达判断身份。全谱表示同时考虑所有参考类别，参考核采用抽样子集。

|阶段|主要问题|方法和产物|
|---|---|---|
|1　质控和联合分群|哪些核可用，哪些核的表达相似？|[逐库质控、去环境 RNA 和联合分群](preprocess/README.md)。保存每库 QC、联合 UMAP 和表达群标志。|
|2　表达身份|图谱相似性和本批数据的标志是否支持同一解释？|[准备参考](reference/README.md)后做[一次全谱迁移和标志复核](annotation/README.md)。对混合群分析一次内部结构，每个核保留自身的证据。|
|3　染色体信号|同一供者的另一部位能否支持本库观察到的信号？|按文库分别用髓系、内皮、T/NK 校正 infercna 表达谱，核查多个候选谱并引入非肿瘤脑对照。[染色体分析](preprocess/cna.R)及[证据判定](identity/README.md)。|
|4　逐核定稿|哪些身份和亚型有足够证据，哪些需要保留分歧？|[逐核合并](identity/finalize.py)，生成 `work/annotation.tsv`、各文库汇总和 SHA-256。|

## 输入与环境

所有命令从仓库根目录执行。使用去标识化的文库和供者编号。保留原始文件校验和、清单顺序以及 Python 和 R 的版本记录。脚本使用本地输入，分析时无需联网。

|路径|内容|
|---|---|
|`inputs/libraries.tsv`|每位供者恰好一份 P 和一份 T。六列依次为 `library donor region filtered_h5 raw_h5 singlets`，用制表符分隔。后三列为两个 10x RNA H5 和上游 DoubletFinder 保留条码文件的路径，相对该清单解析。[格式要求](preprocess/README.md)|
|`inputs/controls.tsv`|独立非肿瘤脑对照，覆盖星形胶质细胞与少突前体，可包括健康脑和非肿瘤损伤脑。各对照库含计数矩阵、基因表、核类型和分子数。文件夹路径相对仓库根目录解析。[字段和矩阵顺序](identity/README.md)|
|`inputs/software/`|分别放入 [infercna](https://github.com/jlaffy/infercna/tree/84fb430d59bc33773f45d8713dd054b0061ef922)、[scalop](https://github.com/jlaffy/scalop/tree/d187f6ff89484425f1b8b7be22e2896b1d4869e6)、[GBM-CARE-WT](https://github.com/dravishays/GBM-CARE-WT/tree/383b0a320f0993a4529167cdb591dac63e103674) 三个同名目录，保留各自的 `R/` 子目录和 infercna 的 hg38 坐标文件。[加载清单](preprocess/dependencies.R)|
|`inputs/GBM_LEAP_annotations_v2.18_12_24.h5ad`|[GBM-space 单核参考](https://www.gbmspace.org/)。程序按供者区段抽取约 3.6% 的参考核，并补齐未覆盖的细类。[抽样和选基因](reference/README.md)|

**运行环境**　建议使用 Python 3.11 和 R 4.5，先在独立 Python 环境运行 `python -m pip install -r requirements.txt`。在 R 中准备 Matrix、Seurat 5、caTools、matrixStats 和 Bioconductor decontX。确保 `Rscript --vanilla` 能找到这些包。原始矩阵、稠密主成分输入和逐库染色体矩阵需要充足内存，建议在计算节点运行。 decontX 的迭代记录按 1.8.0 接口检查。

## 运行

首次运行需要空的 `work/` 目录。建议逐阶段检查，发现问题时保留原目录和日志，在新工作目录复算。

```sh
python -B workflow.py expression
python -B workflow.py transfer
python -B workflow.py chromosomes
python -B workflow.py finalize
```

若尚未构建非肿瘤脑对照，先运行 expression，再按[转换说明](reference/README.md)生成并核查 `inputs/controls.tsv`，然后继续。全部输入已经准备好时，也可以在新目录一次执行 `python -B workflow.py all`。

### 各阶段检查

1. 检查基因轴、保留核数、环境 RNA 比例和双核分数。上游 DoubletFinder 条码清单由用户提供。程序再运行 Scrublet。Harmony 用于分群，标志和染色体计算使用去污染后的表达矩阵。
2. 核对 `work/annotation/atlas/atlas_qc.tsv` 中的锚点数和权重误差，查看 `cluster_review.tsv` 与 `sub_review.tsv` 里的冲突和混合群。每库需超过 30 个核并至少有 50 个迁移锚点。
3. 每库三类参考各需至少 3 个核。稀少参考的结果对单个核更敏感。配对部位须有至少一个符合条件的候选谱，群内至少 50 核、待复核比例低于 20%，且有通过筛选的事件。条件不足会停止。
4. 表中每个通过质控的 `library|barcode` 恰好出现一次。用 `work/by_library.tsv` 和 `work/by_evidence.tsv` 核查各文库的分母和未定率。保存 `annotation.sha256` 后再与外部标签比较。

## 解读结果

- `identity` 分 Malignant、Nonmalignant 和 Unresolved。图谱与综合判定需支持同一身份。恶性核中的 M_paired 具有更强的配对支持，M_supported 单列。H_lineage 和 H_glial 分别保留其他宿主和胶质宿主的证据。
- `broad` 为基础类别，`subtype` 为恶性九中类或相应宿主细类。权重接近的核可以有明确身份，同时保留未定亚型。用 `subtype_candidate`、`margin` 和 `fine_conflict` 复核。用 `umap_1` 和 `umap_2` 查看分布。
- `glial_panel_review` 标出可能因检出多项 RTK 面板基因而被留在未定的宿主胶质候选。这些基因也能在非肿瘤脑表达。报告胶质比例时建议同时给出纳入、排除该组的数值。
- 图谱相似性、标志和染色体偏移均由 RNA 推得。局限于一个部位、低表达或缺少大片段改变的恶性核可能留在未定。肿瘤 DNA 拷贝数需要独立证据。流程只定稿基础注释，表达程序发现和空间映射可在定稿后单独开展。

### 复核未定核

用下列只读命令把未定原因按文库拆开，输出到一个新文件。每个核只计一次。结果可区分仅环境 RNA 触发、同时触发其他条件、标志复核、证据不足和身份冲突。另列身份已定但亚型未定的数量。详见[判定及审查口径](identity/README.md)。

```sh
python -B -m identity.uncertainty work/annotation.tsv work/identity_reasons.tsv
```

## 测试与复现范围

```sh
python -B -m unittest discover -s tests -v
python -B -m unittest discover -s annotation/tests -v
Rscript --vanilla tests/preprocess_smoke.R
Rscript --vanilla annotation/tests/transfer.R
python -B -m annotation.tests.integration
```

测试包含合成文库的 Seurat 迁移、标志复核、参考筛选、配对判定与冲突处理。另在研究环境中，固定表达图、迁移权重和染色体中间证据后，重算标志、复核分群、证据判定和逐核合并，核编号、身份、证据等级、基础类、亚型及复核子群均与冻结版一致。该检查只覆盖这些步骤。公开版调用 decontX 的标准接口，并在 R 中归一化迁移矩阵。原始输入开始的整条公开流程仍需独立复跑，软件版本、浮点精度和计算线程可能影响邻居和分群。

原创代码采用 [MIT 许可](LICENSE)。第三方软件和图谱受各自许可约束。仓库仅包含通用代码、方法、标志表和合成测试。
