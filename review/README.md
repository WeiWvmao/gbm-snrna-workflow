# 连续谱复核的输入、运行和检查

从仓库根目录运行，使用 Python 3.11 与 [依赖清单](../requirements.txt)，绘图另需 matplotlib。R 端依赖与输入文件见[前处理](../preprocess/README.md)、[参考图谱](../reference/README.md)、[表达注释](../annotation/README.md)。请勿使用 Python 的 -O 模式，它会禁用输入检查。

```bash
python workflow.py expression
python workflow.py transfer
python workflow.py chromosomes
# 在此冻结事件与外部对照
python workflow.py review
```

## 需要研究者提供的两个输入

1. `inputs/events.tsv` 为制表符表，列名为 library、pattern、event。每行一个人工接受事件，例为 L1、C01、-10，升高写正整数，降低写负整数。模式编号须取自本次 `work/patterns.tsv`。无入选事件的文库不写入。记录证据时同时保存文献、异常方向、窗口范围、参考敏感性和负对照重叠。事件的取舍需要研究者审查，仓库未提供队列清单。改变参考后需要重新审查。
2. `inputs/controls.tsv.gz` 每行一个对照核。列为 kind（AS 或 OPC）、sam（全局唯一的样本编码）、don（全局唯一的供者编码）、MY1 到 MY22、EC1 到 EC22。依次为同样 infercna 流程在各对照样本内相对髓系、内皮的连续常染色体均值。不能输入方向编码、阈值命中或离散 HMM 调用。真实资料来自健康脑和多发性硬化相关组织。对照按大谱系汇总，未专门拟合反应性亚型。

## 如何审查计算

- [prepare.py](prepare.py) 从原始迁移分数重新汇总身份，Undefined 弃权。生成初始双池、邻居缓存、样本特异染色体维度和对照矩阵。64 近邻缓存只用于加速。每轮选 18 个同池近邻，不足时重新搜索。
- [review.py](review.py) 读取锁定输入，循环调整标签。第一轮分池形成的簇用于第一次比较。之后每轮重新构图，符合条件的文库内子群整体转移。局部细分仅在父层指向另一侧时发生。历史 C99 字段兼容旧缓存，pair、single、none 都有资格参与。阳性计数 k 不参与距离计算，新输入中 k 可为空。
- 核验 `work/quant/tables/stop.txt` 和 `work/median/tables/stop.txt`。fixed 表示本轮没有改变，cycle 与 cap 应暂停采用该输出。rounds.tsv 为逐轮总数，by_library_round.tsv 为逐库变化，decisions.tsv 为父群与局部距离。分轮 before、after、group 和 child 数组对应排除平票后的 latent 核顺序。若复用同一批输入，须核对 ID、顺序、文件哈希和软件版本。
- [export.py](export.py) 以 quant 为临时主结果，median 作敏感性分析。输出 work/hd57.tsv.gz 和 work/counts.tsv。试映射按 cell_id 一对一连接，用 hd_class 作大类。Host_untyped 和 Unresolved 不能作为独立谱系训练。subtype 在改判或平票时为 Unassigned。tested 为假表示没有参加双向复核。Stable 不是纳入标准。

## 绘图

```bash
python review/before.py
cp work/quant/tables/{decisions,rounds}.tsv work/
python review/figure.py work
```

另提供 `work/coords41.npz`，含图谱原始二维坐标 X_umap、零起始中类编码 annotation_coarse 及其字符串索引 annotation_coarse_key。展示脚本按本队列的九位匿名供者、固定标签和颜色设计，新队列应调整图例。只输出聚合展示图，原始坐标与逐核表需留在受控环境。

## 复核范围及局限

预处理模块是可移植实现。本文展示的队列从冻结的表达分群、连续谱和事件清单重放双向步骤；未从 FASTQ 重跑整条公开实现。人工事件选择、依赖版本、邻居近似与输入顺序均可能影响结果。多模板取最小距离会受到模板数和群规模影响。两侧来自同一 RNA 数据，收敛、版本一致性和图谱相似性不能替代独立的 DNA 验证。外周反应性宿主与恶性胶质仍需做敏感性分析。
