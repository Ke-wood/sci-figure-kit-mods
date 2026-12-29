# network-tox

网络毒理：把"毒物打到的靶点"变成可解释的网络 —— 取 PPI、算拓扑、排 hub、接富集。

## 典型流程

```
靶点预测（SwissTargetPrediction / STITCH / CTD）
        ↓ 与疾病靶点取交集（UpSet / Venn）
PPI 网络（STRING，本 mod）
        ↓ 拓扑：degree / betweenness / clustering
hub 基因（本 mod）
        ↓ 富集（clusterProfiler / gseapy）
通路机制 → 毒物-靶点-通路网络图
```

## 调用

```powershell
{root}/envs/figkit/Scripts/python.exe "<skill>/mods/network-tox/templates/ppi_network.py" `
    --genes targets.txt --species 9606 --score 400 --out results
```

- `--genes`：每行一个基因符号（人用 `TP53`，鼠用 `Tp53`，斑马鱼小写）；
- `--species`：9606 人 / 10090 鼠 / 7955 斑马鱼 / 7227 果蝇；
- `--score`：在线 STRING 置信度，400 中、700 高、150 低；
- `--edges`：本地 `node1,node2,score` CSV，`score` 为 0..1，可离线运行；
- `--sensitivity`：输出阈值敏感性 `intervals.csv`，可附更严格阈值（按 1 封顶）。

产物：`edges.csv`、`nodes.csv`（含三个拓扑指标）、`hub_genes.csv`、
`network.graphml`（Cytoscape 直接打开）、`stats.json`；启用 `--sensitivity`
时另有 `intervals.csv`。

### 本地离线边表

```powershell
{root}/envs/figkit/Scripts/python.exe "<skill>/mods/network-tox/templates/ppi_network.py" `
    --edges local_edges.csv --genes targets.txt --score 0.5 --sensitivity 0.8 --out results
```

- 本地 `score` 必须在 0..1；`--score` 默认 0.4；
- 自环会删除，同一无向边的正向/反向重复只保留最高分；
- `--genes` 可省略；其基因以及边表中的全部节点都保留，阈值过滤后无边的节点记为孤立节点；
- `--sensitivity 0.8` 同时计算当前阈值与更严格阈值（最高 1，不填时为 1）下的 degree；
  `intervals.csv` 列名固定为 `label,estimate,low,high,interval`，其中 `estimate/high`
  是当前阈值 degree、`low` 是更严格阈值 degree；`interval` 写
  `Degree threshold range <当前阈值>-<更严格阈值>`，表示确定性阈值范围，不是置信区间。

## 独立离线有权网络画像

`templates/network_profile.py` 是不依赖旧 PPI 模板的独立入口，执行
`run(source: Path, out: Path)`。它读取 `source,target,weight` 三列 CSV，计算无向有权网络的
节点 degree、节点 strength、连通分量和阈值敏感性，并输出出版图与数值结果。

```python
import runpy
from pathlib import Path

profile = runpy.run_path(
    "<skill>/mods/network-tox/templates/network_profile.py"
)["run"]
result = profile(
    Path("<skill>/mods/network-tox/templates/network_profile_sample.csv"),
    Path("network_profile_out"),
)
```

也可以在 figkit 环境直接运行命令行入口：

```powershell
{root}/envs/figkit/Scripts/python.exe "<skill>/mods/network-tox/templates/network_profile.py" `
    --source "<skill>/mods/network-tox/templates/network_profile_sample.csv" `
    --out network_profile_out
```

输入规则：

- CSV 使用 UTF-8，必须含 `source,target,weight`，可另有其他列，其他列不参与分析；
- `weight` 必须是有限正数；
- 自环忽略；
- 无向平行边合并，权重相加；
- 边表本身无法表示完全不出现的孤立节点，但阈值过滤后失去全部边的已有节点会以孤立节点保留。

核心定义：

| 指标 | 定义 |
|---|---|
| **degree** | 合并平行边后直接相邻的不同节点数 |
| **strength** | 所有关联边权重之和，也称加权度 |
| **连通分量** | 无向连通分量，包含阈值过滤后产生的孤立节点 |
| **阈值敏感性** | 在 `weight >= threshold` 下重算边数、分量数、最大分量占比和强度摘要 |

阈值扫描优先使用所有不同的观测权重。不同权重超过 12 个时，按去重后的权重秩次确定 12 个
等距层级，并始终包含最小值和最大值。`threshold_sensitivity.csv` 明确记录每个阈值，不把
不同阈值下的结果混成置信区间。

输出文件：

| 文件 | 内容 |
|---|---|
| `figure.png` / `figure.pdf` / `figure.svg` | 三联出版图：加权网络、degree-strength 散点、阈值敏感性 |
| `nodes.csv` | `node,component_id,degree,strength` |
| `components.csv` | `component_id,size,edges,total_weight,is_largest` |
| `threshold_sensitivity.csv` | 每个阈值的边保留率、分量结构、degree 与 strength 摘要 |
| `stats.json` | 输入哈希、规范化记录、基线摘要、定义和输出清单 |

出版图使用 183 mm 期刊双栏宽、300 DPI PNG、TrueType 嵌入 PDF 和保留文本对象的 SVG。
数值测试位于 `scripts/check_network_ecology.py`，使用手算网络独立核对基线 degree/strength、
连通分量与各阈值数值，不调用被测分析函数生成期望值。

## 实测（2026-10-24，10 个靶点）

```
节点 10 / 边 16 / 孤立节点 1 / 密度 0.356
hub：TP53 > NQO1 > SOD1 > CYP1A1 > ESR1
```

STRING API v12.5，不需要 key。

## 拓扑指标怎么读

| 指标 | 含义 | 用途 |
|---|---|---|
| **degree** | 直接互作数 | 最常用的 hub 判据，但大蛋白（TP53、AKT1）天然连接多 |
| **betweenness** | 位于多少最短路径上 | 找"桥梁"节点，比 degree 更能反映调控地位 |
| **clustering** | 邻居之间互相连的比例 | 高 = 处于紧密模块内；低 = 跨模块连接子 |

**只看 degree 会把"研究得多的蛋白"当成"关键毒理靶点"。** 至少 degree + betweenness 一起看，
并在讨论里说明该偏差（文献偏倚）。

## 坑

| 坑 | 现象 | 正解 |
|---|---|---|
| 基因符号物种不匹配 | STRING 返回空或很少 | 确认物种码，人全大写、鼠首字母大写 |
| 阈值太低 | 网络成毛球，hub 无意义 | 400 起；要更严用 700 |
| 丢掉孤立节点 | 漏掉"没已知互作"的新靶点 | 本模板保留孤立节点（`n_isolated` 记在 stats） |
| 把 PPI 当因果 | 互作 ≠ 调控方向 | 结论写"关联/共表达"，别写"调控" |
| 交集用错背景 | 靶点预测阈值不同，交集大小不可比 | 固定预测阈值并写进方法 |

## 和其他 mod / 后端的配合

- 交集图：`cnsplots` 的 UpSet，或 `matplotlib-venn`；
- 富集：`clusterProfiler`（R，需注释库）或 `gseapy`（Python，离线）；
- 网络图：`networkx` 画分层（毒物-靶点-通路），或把 `network.graphml` 拖进 Cytoscape 排版。
