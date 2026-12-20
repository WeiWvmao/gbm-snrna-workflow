# 用配对部位的染色体表达谱复核单核身份

本步骤检查一个核在本地看到的信号能否在同一供者的另一部位重复。输出保留较强、可能、两类宿主候选和未定五档。加减号描述 RNA 相对参考群的偏移。

主入口完成[逐库染色体计算](../preprocess/README.md)后依次调用以下脚本。Python 需有 NumPy、pandas、SciPy、scikit-learn 和 igraph。

```sh
python identity/assemble.py profiles work/libs identity/panels.tsv work/evidence
python identity/background.py
python identity/assemble.py finalize work/evidence work/aux
python identity/verdict.py work/evidence/cells.tsv work/evidence/events.tsv work/evidence/controls.tsv work/calls.tsv
python identity/finalize.py
```

每个文库一个子目录，位于 `work/libs/` 下。`expression.npz` 为全基因 log1p(CP10K) 稀疏矩阵，轴顺序分别与 `metadata.tsv` 的核和 `genes.tsv` 的基因符号一致。每库另有 `MY.tsv`、`EC.tsv`、`TNK.tsv`、`windows.tsv` 和参与平滑的 `used.tsv`。所有表均为带表头的 UTF-8 制表符分隔文件。核编号在队列中唯一。

**外部对照需单独准备。** `inputs/controls.tsv` 每个对照库一行，列为 `source library donor condition folder`，同一来源内文库编号唯一。每个 `folder` 包含以下文件。

* `counts.npz` 为按核 × 基因排列的 SciPy 稀疏计数矩阵。
* `cells.tsv` 依矩阵行序提供 `cell_id kind umi`。核编号在库内唯一，`umi` 为该核总分子数。各库需含小胶质 MG 和内皮 EC。星形胶质 AS 与少突前体 OPC 按类型分别纳入，单库该类至少 20 核。全部对照合计需覆盖这两类。
* `genes.tsv` 依矩阵列序提供唯一的 `symbol`。查询和对照的符号使用相同命名。

**运行顺序**

1. `profiles` 从各库计算标志计数和染色体群，创建 `work/evidence/`，将核编号、文库和本地群名写入 `patterns.tsv`。该目录下的 `profiles/` 暂存中间矩阵及行列索引。
2. [background.py](background.py) 利用固定分群和外部非肿瘤对照生成 `work/aux/nuclei.tsv`、`work/aux/groups.tsv` 和 `work/aux/controls.tsv`。前两者按核编号和文库内群名分别提供辅助证据。
3. `finalize` 按键对齐核级与群级证据，并把对照表一同放入 `work/evidence/`。`verdict.py` 读取该目录的三张表，生成 `work/calls.tsv`。保留 `id`（上游 `cell_id`）、文库、表达大类、身份、原因、事件命中数、配对分数及支持事件。

## 自动生成的证据表

1. **events.tsv** 每个文库内的每个胶质样染色体群一行。`library` 是文库名，`donor` 是供者代号，`region` 为 P 或 T。每名供者每个部位一份文库。`pattern` 为本地群名，`n` 是群核数，`review_frac` 是该群需复核比例。再加下表中的群均值及辅助证据。
2. **cells.tsv** 每核一行。`id` 全局唯一，`library` 与上表一致。`display` 取 Glia、Oligo、Neuron、Myeloid、Vascular、Lymphoid 或 Review。仅 Glia 填本地 `pattern`，其余填 `.`。`family` 为 AS、OPC 或 other。`review` 为 0 或 1，包含表达标志冲突、低质量或谱系证据偏弱的核。`status` 低质填 low，其余可用 broad。`ambient` 为估计环境污染比例，`native_genes` 为校正后检出基因数。还需下表中对应的核级证据和标志计数。
3. **controls.tsv** 非肿瘤对照每核一行，含 `source donor kind y` 四列，`source` 是数据来源，`kind` 取 AS 或 OPC。供者用来源和代号联合标识。

向量字段按常染色体 1 到 22 排列，22 个数用英文逗号连写。窗口字段独立成列。

|证据|适用表|构建办法|
|---|---|---|
|`my ec tnk`|cells、events|分别用本库髓系、内皮、T/NK 作参考，对每条染色体的平滑基因取均值，再减相应参考的残留均值。群表取群内核的均值。|
|`w_染色体号_窗口号`|cells、events|髓系校正的 10 Mb 窗口。以基因起点减 1 后整除一千万编号，如 `w_1_0`。保留各库都有至少 3 个基因位置的共同窗。群表为群均值。|
|`y`|cells、controls|20 Mb 共同基因窗口按染色体取均值，算法见下文。|
|`margin`|events|20 Mb 窗内以群均值减去其截在外部供者范围内的值，超出范围才有非零偏差，再对每条染色体取窗口偏差中位数。|
|`extra`|events|未进入平滑的额外基因按染色体汇总的表达差异。|

### 如何从上游得到这些字段

* 先独立审查表达群及混合、低质情况，冻结 `display`、`family`、`review` 和参考群。参见 [参考与染色体表达](../preprocess/cna.R)。从 `profile_library` 输出的 MY、EC、TNK 提取 c1 至 c22。MY 的窗口名加前缀 `w_`。不用 Harmony 坐标计算染色体表达。
* 在各库 Glia 内取本库至少 3 个基因的 10 Mb 窗，按髓系参照曲线做 PCA（随机算法，种子 42），保留 25 维，不逐列标准化。取 30 个近邻，边权为 exp(−距离比²)，分母为该核第 30 个邻居的距离，最低取 1e−8。双向取最大值，Leiden 以 modularity 为目标，分辨率 0.6，种子 42，迭代 4 次。这个分群决定 `pattern`，其编号仅在本库有效。
* 20 Mb 辅助窗口取至少半数查询库参与平滑、hg38 唯一定位且无 HLA- 前缀的常染色体基因。先取查询与对照共同覆盖的基因，再保留至少有 12 个共同候选基因的窗口。在每个文库内，按全转录本总量归一到十万，取 log2(1+x)，逐基因减均值，截在 ±3 以内。取 2 的幂还原，窗口内平均后取 log2，再减每核的窗口中位数。逐窗减本库髓系均值，对照库用自身小胶质均值。计算 `margin` 时先在对照库内按 AS 和 OPC 分别取均值，同一来源、条件、供者、类型的多块取中位数，再用两种类型所有供者的最小值和最大值构成范围。
* 额外基因要在 hg38 唯一定位，排除在任一库参与平滑的基因，保留全库等权平均后在 Glia 或髓系参考中达到 2 CPM 的基因。按基因计算 log2[(群均 CPM + 5)/(髓系参考均 CPM + 5)]。减去全体额外基因的中位数，再按染色体取中位数。

### 标志计数

每个模块一列，列名为下表名称加 `_det`。计数是模块内校正后至少 0.5 个估计分子的基因数。模块重叠不跨列加总。带加号的模块把[标志表](panels.tsv)中同名基因组与 `check_` 补充组取并集。TNK 计数单独使用 `check_TNK`。缺失基因时脚本报告并停下。

|模块|基因|
|---|---|
|AS +|SLC1A3 ATP1A2 GLUL SLC4A4 ALDOC SOX9|
|OPC +|BCAN OLIG1 GPR17 NKAIN4 SOX10|
|MY +|LST1 INPP5D LAPTM5 CYBB PLEK ITGAM CD33 ALOX5|
|EC +|ROBO4 EGFL7 TEK EMCN RAMP2 ADGRL4 ENG ADGRF5|
|OL +|CLDN11 CNP UGT8 FA2H GPR37 ENPP2 TF|
|NEU +|SYT4 SYP STMN2 GRIN1 MAPT DLG4 ELAVL3|
|EarlyGlia|OLIG1 OLIG2 SOX10 SOX6 PDGFRA PTPRZ1|
|AC|SLC1A3 SLC4A4 RFX4 GLIS3 CLU GFAP|
|NPC|DCX SOX11 STMN2 DLL3 ASCL1 SOX4|
|MES|CD44 CHI3L1 TNC SERPINE1 ANXA1 VIM|
|React|GFAP CHI3L1 CD44 TNC VIM SERPINA3|
|Mitotic|MKI67 TOP2A CDK1 CCNB1 UBE2C BIRC5|
|Replication|MCM2 MCM4 PCNA TYMS RRM2 POLA1|
|RTK|EGFR MDM2 CDK4 SEC61G LANCL2|
|TNK|CD2 CD7 LCK BCL11B CD96 TRBC1 TRBC2 LAT IL2RB CTSW GZMH|
|CD4|CD4 IL7R CCR7 LEF1 TCF7 LTB|
|CD8|CD8A CD8B CCL5 GZMK GZMA|
|GP、Cycle、Peri、SMC、Fib、T、B、NK|使用参考面板同名基因|

## 判定顺序

1. 群均髓系偏移绝对值至少 0.15，内皮、T/NK、`margin`、`extra` 全部同向才保留该事件。群至少 50 核、需复核比例低于 20% 且有保留事件才能供另一部位匹配。这一数量限制只针对外推模板。
2. 对每个核，髓系偏移绝对值至少 0.10，至少一半共同窗同向，且内皮或 T/NK 至少一方同向才计命中。偏移为零的窗口不支持增加或降低。
3. 逐个对侧模板，按其事件正负对 `y` 求有向和，每项限幅 ±0.5，除以事件数平方根。对每个外部核取最高模板分，再按来源和供者等权分别计算 AS、OPC 的第 95 百分位，取较高的作为阈值。它用于定尺度。达到该阈值且 10 Mb 曲线相关系数为正，模板才通过分数检查。
4. 触发复核、低质量、环境污染比例至少 20%、校正后检出基因少于 300 或胶质样核同时检出至少 4 个髓系或至少 4 个内皮标志，优先保留未定。表达相容的胶质样核在本群与**同一个**通过分数检查的对侧模板间共享至少两项命中，归为 `M_support`。较弱组合进入 `M_possible`。同型标志充足且本群无事件、配对得分低、无周期及 RTK 冲突的星形或 OPC 样核可进入 `Glial_host`。其余谱系标志充足且无配对多事件冲突者进入 `Other_host`。其余保留 `Unresolved`。完整分支见 [decide](verdict.py)。

配对要求会降低单项事件、部位独有改变及表达初筛漏掉的非典型细胞进入较强档的机会。临床部位差异的解释要考虑这种筛选偏向。

## 逐核合并

[finalize.py](finalize.py) 按核、文库和谱系对齐前面的证据，再检查配对方向。仅当图谱恶性和 M_support 或 M_possible 一致时给出恶性，分别记录为 M_paired 与 M_supported。图谱指向宿主且判为 Other_host 时记录 H_lineage。Glial_host 还要与图谱的星形胶质或 OPC 类别相符才记录 H_glial。其余保留未定。三个部分的证据都来自同一核 RNA，可能有共同偏差。

对恶性保留九中类，对宿主保留对应细类。第一和第二权重差小于 0.10、未获得明确候选、血管壁与内皮标志冲突时，保留候选并将亚型列为未定。恶性中类权重差与宿主细类权重差对应不同层级，二者不可直接比较。

### 需要单列的宿主胶质候选

EGFR、MDM2、CDK4、SEC61G、LANCL2 在代码里沿用面板名 RTK。检出至少两项会阻止进入 H_glial。正常脑中也会出现这种组合，尤其是测得较深的核。为保留这批核，`glial_panel_review` 单独标出同时满足下列条件的未定核。

- 图谱与标志均指向宿主星形胶质或 OPC，同类标志检出至少 3 项。
- 本群无保留事件、未通过配对多事件、最高配对分数低于背景阈值。
- 三组周期面板各自检出少于两项，其余质量和冲突检查通过。
- RTK 组合是惟一未过的宿主条件。保留 `middle` 作为候选类别及原始未定原因，统计组成时并列给出含、未含这批候选的结果。

这些门槛是研究用的操作定义。训练映射模型时，记录每类纳入的核数、未定比例以及对上述候选的处理。
## 按文库查清未定原因

在项目根目录运行 `python -B -m identity.uncertainty work/annotation.tsv work/identity_reasons.tsv`。程序核对唯一核编号、原始审查标志和最后身份，按先前实际触发的理由统计，不改标签，不重新评分。

|reason|统计条件|
|---|---|
|ambient_only|环境 RNA 估计比例至少 20%，且未触发下列其他复核条件。后面的判定尚未通过检验，不能直接分派身份。|
|ambient_plus_other|环境 RNA 至少 20%，同时触发其他复核条件。|
|other_review|环境 RNA 低于 20%，触发其他复核条件。包括校正后检出基因少于 300、图谱大类待定、标志冲突或标志过弱。|
|其他 U_ 开头的行|保留每个核原有的第一项未定原因，可分别查看配对证据冲突、身份冲突、混合谱系、信号稀少和其余证据不足。|
|M_ 和 H_ 开头的行|身份已经确定。若具体亚型尚未判定，在 unresolved_subtype_only 单列计数。|

同一文库所有行的 `nuclei` 相加等于 `library_total`。各行的 `fraction_of_library` 使用这个总数作分母。`glial_review` 和 `unresolved_subtype_only` 都是行内子集，不再追加到总数。20% 是工作流程的筛查门槛，环境 RNA 比例是模型估计值。若改门槛，应分开记录身份转变与误判证据。
