# GBM snRNA-seq | 配对核心与外周组织的单核注释

这套流程接收胶质母细胞瘤（GBM）同一供者肿瘤核心 **T** 和外周 **P** 的单核 RNA 计数，输出一张**每个核一行**的注释表。读者可以从表中追溯每个核的表达谱系、恶性身份判定依据、图谱标签和转录程序。

**先确定身份，再描述状态。** 例如，正常少突前体和恶性细胞都可能表达 OPC 标志。流程先记录这个核像哪类细胞，再看它的染色体表达偏移能否在同一供者的另一部位得到支持。进入恶性分支后才赋予肿瘤状态标签。细胞身份保留证据等级，状态允许多个程序同时活跃。

|阶段|做什么|主要产物与方法|
|---|---|---|
|1　表达分群|逐库质控、检测双核、去环境 RNA，联合降维并按供者和部位做 Harmony 校正，Leiden 分群|[质控与分群](preprocess/README.md) · `cells.tsv`、`markers.tsv`|
|2　谱系复核|按表达标志分支重聚类，记录混合群、候选参考群和判断理由|[参考核筛选](preprocess/cna.R) · `subgroups.tsv`、`subgroup_markers.tsv`|
|3　逐核身份|每库独立计算染色体表达偏移，用同一供者另一部位的多个候选谱、标志基因和非肿瘤脑对照检查|[判定规则](identity/README.md) · [逐核代码](identity/verdict.py) · `calls.tsv`|
|4　细胞状态|从 GBM-space 参考子集选 2,000 个共享特征，分别在恶性和髓系分支中迁移标签，为恶性核计算 Nomura 程序分数|[参考准备](reference/README.md) · [状态与分数](states/README.md) · `annotation.tsv`|

## 准备输入

在仓库根目录创建 `inputs/`。下面的文件由使用者按各自的许可准备。分析过程离线运行。使用去标识化的文库和供者编号，保留文件校验和、软件版本、清单行序和两张人工审阅表。

|路径|内容|
|---|---|
|`inputs/libraries.tsv`|每位供者恰好一份 P 和一份 T。六列依次为 `library donor region filtered_h5 raw_h5 singlets`，用制表符分隔。后三列为两个 10x RNA H5 和上游 DoubletFinder 保留条码文件的路径，相对该清单解析。[格式要求](preprocess/README.md)|
|`inputs/controls.tsv`|独立非肿瘤脑对照，覆盖星形胶质细胞与少突前体，可包括健康脑和非肿瘤损伤脑。各对照库含计数矩阵、基因表、核类型和分子数。文件夹路径相对仓库根目录解析。[字段和矩阵顺序](identity/README.md)|
|`inputs/software/`|分别放入 [infercna](https://github.com/jlaffy/infercna/tree/84fb430d59bc33773f45d8713dd054b0061ef922)、[scalop](https://github.com/jlaffy/scalop/tree/d187f6ff89484425f1b8b7be22e2896b1d4869e6)、[GBM-CARE-WT](https://github.com/dravishays/GBM-CARE-WT/tree/383b0a320f0993a4529167cdb591dac63e103674) 三个同名目录，保留各自的 `R/` 子目录和 infercna 的 hg38 坐标文件。[加载清单](preprocess/dependencies.R)|
|`inputs/GBM_LEAP_annotations_v2.18_12_24.h5ad`|[GBM-space 单核参考](https://www.gbmspace.org/)。程序按供者区段抽取约 3.6% 的参考核，并补齐未覆盖的细类。[抽样和选基因](reference/README.md)|
|`inputs/nomura.xlsx`|[Nomura 等的补充表 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081307/)，使用保留 TableS2 工作表的原始工作簿。[程序定义](states/README.md)|

**运行环境**　建议使用 Python 3.11 和 R 4.5，先在独立 Python 环境运行 `python -m pip install -r requirements.txt`。在 R 中准备 Matrix、Seurat 5、caTools、matrixStats 和 Bioconductor decontX。确保 `Rscript --vanilla` 能找到这些包。原始矩阵、稠密主成分输入和逐库染色体矩阵需要充足内存，建议在计算节点运行。

## 按顺序运行

从仓库根目录运行 [workflow.py](workflow.py)。首次运行要求 `work/` 为空或尚未创建。各阶段共用同一份输出目录。两次审阅都按本批数据的表达标志填写，保留模板原有的群编号和核数。

### 1　联合分群，指定复核分支

```sh
python -B workflow.py expression
```

查看 `work/markers.tsv` 的群内外表达和 `work/cells.tsv` 的文库构成。把 `work/branches.template.tsv` 另存为 `inputs/branches.tsv`，逐群填写 `branch`。可填 Myeloid、Vascular、Lymphoid、Neuron、Mixed、Review 或 Other。胶质主群和成熟少突填 Other，在下一步分别记录。

### 2　审阅亚群，指定参考候选

```sh
python -B workflow.py branches
```

将 `work/review.template.tsv` 另存为 `inputs/review.tsv`，结合 `work/subgroup_markers.tsv`、初次分群的标志表和[谱系标志](identity/panels.tsv)填写。每行对应一个 cluster 与 subgroup 组合。`not_split` 表示保留原群。

|字段|填写方法|
|---|---|
|`display`|Glia、Oligo、Neuron、Myeloid、Vascular、Lymphoid 或 Review。候选胶质群填 Glia，明确成熟少突填 Oligo。|
|`candidate`|髓系候选填 MY，内皮填 EC，T 或 NK 填 TNK，其余填 `-`。血管壁、基质和 B 细胞不进入这三类参考。每个候选核还要通过[标志竞争检查](preprocess/cna.R)。|
|`family`|星形胶质样填 AS，少突前体样填 OPC，其他填 other。|
|`status` 和 `review`|低质填 low，其余填 broad。混合或证据冲突填 1，清楚填 0。|
|`rationale`|简述支持和冲突标志，例如“多项内皮标志共同升高，缺少周细胞标志”。|

### 3　计算身份和状态，汇总逐核结果

```sh
python -B workflow.py annotate
```

每个文库的髓系、内皮和 T/NK 参考分别至少需要 3 个合格核。每库用于跨部位匹配的胶质群中，至少一群须达到 50 核、待复核比例低于 20% 且通过染色体事件筛选。标签迁移时每个非空的文库分支需至少 50 个锚点（参考与查询之间的相似核配对）。缺少这些条件时流程停止，避免把证据不足的样本直接归为正常。

## 如何读结果

打开 **`work/annotation.tsv`**，用 `cell_id` 和 `work/cells.tsv` 对齐到联合 UMAP。表中保留所有通过质控的核。

- **身份**　`tier` 的 M_support 和 M_possible 分别表示支持恶性和可能恶性，两档均进入恶性分支。Glial_host、Other_host 为宿主候选。Unresolved 单列。核查具体原因请看 `identity_reason` 和 `work/evidence/events.tsv`。
- **状态**　恶性分支以 `malignant_middle` 的九个中类为主，保留细类、四组汇总和 `program_*` 连续分数。髓系分支看 `myeloid_fine`。全谱系 `atlas_*` 供核对，不回写身份。未进入的分支留空。
- **解释范围**　染色体偏移和图谱标签均来自 RNA。配对筛选偏向两个部位共有的改变，单一部位独有或信号弱的恶性核更容易进入未定档。报告比例时注明分母，并列出各档数量。涉及 DNA 拷贝数的结论需要对应的 DNA 证据。

## 检查与许可

以下测试使用合成输入，覆盖参考筛选、配对证据、核编号对齐、图谱特征选择、标签迁移和程序打分。完整队列的端到端复跑仍待验证。

```sh
python -B -m unittest discover -s tests
Rscript --vanilla tests/preprocess_smoke.R
Rscript --vanilla tests/states.R
```

原创代码采用 [MIT 许可](LICENSE)。参考图谱、论文补表和第三方软件受各自的使用条款约束。仓库仅提供流程代码、方法说明、标志面板和合成测试。
