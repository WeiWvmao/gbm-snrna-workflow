# 输入清单

1. 准备 UTF-8 制表符文件 `inputs/libraries.tsv`，含 `library donor region filtered_h5 raw_h5 singlets` 六列。每位供者有一个 P 外周和一个 T 核心文库。文库名使用唯一的字母、数字、下划线、点和连字符组合，以字母或数字开头。三个路径相对该清单解析，也可用绝对路径。前两个指向同一文库的 10x filtered、raw RNA H5，基因轴应为相同顺序的 Ensembl ID，名称为基因符号。最后一列指向 DoubletFinder 保留的原始条码，每行一条、无表头，可 gzip 压缩。
