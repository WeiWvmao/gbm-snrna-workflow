# 从图谱迁移到逐核表达复核

先完成 [预处理](../preprocess/README.md) 和 [图谱准备](../reference/README.md)，再在仓库根目录运行。

```sh
python -B annotation/run.py
```

输入包括 `work/cells.tsv`、`work/graph.h5ad`、`work/query.rds`、`work/query_genes.tsv`、`work/libs/` 以及 `work/ref/` 下的参考计数、标签和特征。计数矩阵的行是 Ensembl ID，列是唯一核编号。脚本核对原始顺序和对应关系。每个文库需有超过 30 个查询核，并在迁移时得到至少 50 个锚点。现有输出会触发停止，复算请使用新的工作目录。

## 每个核得到哪些证据

1. [transfer.R](transfer.R) 对所有参考核拟合一次主成分投影。参考和查询均用各核全基因总量归一化到一万，取 log1p 后使用参考选定的 2,000 个共同基因。按文库分别运行一次 Seurat 全谱标签迁移。默认使用 30 个主成分、5 个候选邻居、30 个评分邻居和 50 个加权锚点。选择参考子集和层级的依据见 [GBM-space 数据准备说明](../reference/README.md)。全谱指参考保留所有标签类别。
2. 先分别累加恶性和微环境细类权重，再在获胜一侧累加各中类权重，最后只在获胜的中类中选择细类。各层均保留第一名、第二名、原始权重和差值。差值不超过 1e-10 时不填获胜标签。恶性九中类和合并的四大类均保留。迁移分值描述表达相似性，最终良恶判定还需要后面的染色体证据。
3. [audit.py](audit.py) 用逐核 99 个原始权重重新验算层级、总和与差值，并核对条码、标签和锚点记录。这个检查验证计算过程，无法测量分类准确率。
4. [markers.py](markers.py) 按 [固定标志表](../identity/panels.tsv) 合并同名核心及补充标志。校正后至少 0.5 UMI 算检出。计算每个面板的分数时，未检出的基因记零，去掉表达最高的一个基因，对余下基因取平均。谱系依据 6 个大类下的候选标志确定。反应性、间质样及细胞周期等面板单列，不参与谱系排名。缺失标志会打印并停止。
5. [run.py](run.py) 在每个表达群中检查标志、图谱来源、质量和身份组成。至少 100 核的群满足下列任一条件时，在原有表达图的群内连边上再做一次 Leiden（分辨率 0.45）。第二个主要谱系至少占 10%，恶性与微环境各至少占 10%，跨谱系混合标志比例至少 25%，标志与图谱大类符合率低于 60%，质量标记比例至少 10%，或校正后检出基因中位数低于 900。小于 25 核的子群仅在同一父群内合并展示。这个步骤提供复核线索，不用多数票给成员改标签。
6. 单个核出现强跨谱系冲突、非胶质宿主候选缺乏相应标志且与标志谱系不符、环境 RNA 扣减至少 20%、校正后检出基因少于 300 或图谱大类无法映射时，保留复核标记。图谱提示的髓系、血管、淋巴候选还须与扩展标志首选的髓系、内皮、T/NK 一致，才进入对应参考候选名单。后续由 [染色体分析](../preprocess/cna.R) 再核对核心标志、竞争谱系和细胞周期。

## 先看哪些输出

|文件|内容|
|---|---|
|`work/annotation/atlas/atlas_qc.tsv`|每库锚点、类别数、权重误差和层级校验|
|`work/annotation/atlas/*.scores.tsv.gz`|每核原始细类权重|
|`work/annotation/cluster_review.tsv`、`sub_review.tsv`|各群的主要来源、谱系、质量、标志和复分原因|
|`work/annotation/cluster_genes.tsv`、`sub_genes.tsv`|各群和其余全部核的平均表达、检出比例及描述性排序。未做患者层面显著性检验|
|`work/annotation/expression_audit.tsv`|复核数、标志分歧及各库参考候选数|
|`work/review.tsv`|输入染色体分析的逐核候选和复核列|
|`work/preliminary.tsv.gz`|按原始核顺序保留图谱、标志、亚群和复核证据|

## 合成测试

```sh
python -B -m unittest discover -s annotation/tests -v
Rscript --vanilla annotation/tests/transfer.R
python -B -m annotation.tests.integration
```

测试覆盖跨谱系冲突、混合群细分、参考候选约束、先累加后判类以及并列处理。最后一项用随机合成的参考和两个查询文库实际运行 Seurat，并校验逐核输出顺序。
