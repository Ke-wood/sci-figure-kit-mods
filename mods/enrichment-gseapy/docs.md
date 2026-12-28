# enrichment-gseapy

显式给出背景 ID 列表且入选列表是背景真子集时，另存 counts.csv，可直接导入工作台 Enrichment 表。保留与背景相交后非空且不覆盖全部背景的集合，含零命中项。工作台按导入的全部集合重新做 BH，检验集合不同时与原 enrichment.tsv 的校正值可能不同。

在离线 ORA 命令中增加 `--intervals` 并提供背景 ID 文件。查询集须为背景的真子集。对与背景有非空交集且不覆盖整个背景的每个集合，按入选与否、集合成员与否构建 2×2 表。intervals.csv 提供条件优势比与逐项 95% 精确区间，可用 sci-figure 的 interval_plot.py 绘制。条件估计与富集表内其他算法的优势比可能不同。无穷上限原样保留，显著性仍看原表校正后的 p 值。

本地富集分析：把一列基因（或一张排序表）变成富集结果表 + 统计量 + 摘要。
`gseapy` 1.3.1 已随 figkit 装好，**这个 mod 不需要安装任何东西**，装的是方法与模板。

## 什么时候用它

- 已经有一列差异基因（或任意感兴趣的基因），想问「它们富集在哪些通路/功能上」；
- 想按 log2FC 排序做 GSEA，而不是先切一个阈值（切阈值会引入选择偏倚）；
- 不想依赖联网的 Enrichr API，也不想装 R 注释库。

## 两种模式

| 模式 | 函数 | 输入 | 什么时候用 |
|---|---|---|---|
| **ORA** | `gseapy.enrich` | 基因列表 + 背景大小 | 已有明确阈值筛出的基因 |
| **GSEA** | `gseapy.prerank` | 全基因排序表（`gene`,`score`） | 不想切阈值 / 要看整体趋势 |

`gseapy.enrichr` 是联网版（走 Enrichr 网站），**离线环境别用**。

## 调用块（实测，gseapy 1.3.1）

```python
import gseapy as gp

gene_sets = gp.read_gmt("h.all.v2023.2.Hs.symbols.gmt")   # 本地 GMT
res = gp.enrich(
    gene_list=genes,             # list[str]
    gene_sets=gene_sets,         # dict 或 GMT 路径
    background=20000,            # 背景基因数，或背景基因 list
    outdir=None,                 # 不落盘，自己接管输出
)
df = res.results                 # 列见下
```

输出列：`Gene_set` / `Term` / `Overlap` / `P-value` / `Adjusted P-value` / `Odds Ratio` / `Combined Score` / `Genes`。

## 三个必须注意的点

1. **背景一定要显式给**。不给就默认用基因集大小当背景，p 值会系统性偏小，
   这是富集分析里最常见的假显著来源。
2. **基因 ID 必须与基因集同一种**。GMT 是 symbol 就用 symbol，是 Ensembl 就先转，
   混用会得到「零富集」而不是报错 —— 静默错误最难查。
3. **FDR 不是 p 值**。报告里写 `Adjusted P-value`，并且说清用的是哪个阈值。

## 模板：`templates/ora.py`

```bash
{root}/envs/figkit/Scripts/python.exe templates/ora.py \
  --genes sig_genes.txt \
  --sets h.all.v2023.2.Hs.symbols.gmt \
  --background 20000 \
  --out results
```

产出（结果契约三件套）：`results/enrichment.tsv`、`results/stats.json`、`results/analysis.md`。

## 已验证

`gp.enrich` 离线跑通（1.3.1），返回上述 8 列；模板在同一环境实跑通过。
未验证：`prerank` 的 GSEA 曲线（需要真实排序表，逻辑同上，先读结果表再谈图）。

## P1 输出约定

校正 P 值缺失或无效时停止生成 FDR 结论。记录输入、集合文件和背景文件摘要，复算命令保留原背景文件、列名与阈值。
