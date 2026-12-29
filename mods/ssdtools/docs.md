# ssdtools

物种敏感度分布（Species Sensitivity Distribution, SSD）：用一组物种的毒性值拟合分布，
取第 5 百分位 **HC5**，除以评估因子得到 **PNEC**。生态风险评估的标准交付物。

## 什么时候用它

- 有 ≥ 5 个物种的急性/慢性毒性值（LC50 / EC50 / NOEC），要给"保护 95% 物种"的浓度；
- 写风险评估章节，需要 HC5 的置信区间；
- 要一张 SSD 曲线图（物种累积概率 vs 浓度）。

输入是**同一物质、同一终点、同一单位**的毒性值。混急性与慢性、混 mg/L 与 μg/L 是最常见的错。

## 调用

```r
library(ssdtools)

d <- read.csv("toxicity.csv")          # 必须有 Conc 列（大写 C）
fit <- ssd_fit_dists(d, dists = c("lnorm", "llogis", "gamma", "burrIII3"))
hc  <- ssd_hc(fit, proportion = 0.05, ci = TRUE, nboot = 1000)
```

`dists` 用多个分布时 `ssd_hc` 给的是 **AIC 加权平均**（`dist = "average"`），
这也是推荐做法；只给一个分布就是单模型估计。

## 模板：`templates/ssd_hc5.R`

```powershell
& '{root}/R/bin/Rscript.exe' "<skill>/mods/ssdtools/templates/ssd_hc5.R" `
    --data toxicity.csv --out results --af 10
```

产物：`hc5.csv`（各分布 + 加权）、`pnec.csv`、`ssd.png`、`stats.json`。

## 实测（2026-10-24）

8 个物种、4 个分布加权：

```
HC5  = 0.5237 mg/L  (95% CI 0.1724 – 1.3619)
PNEC = 0.0524 mg/L  (AF = 10)
```

## 坑

| 坑 | 现象 | 正解 |
|---|---|---|
| 列名写成 `conc` | `names(data) must include 'Conc'` | 第一列必须是 `Conc` |
| 直接把 `ssd_hc()` 结果 `write.csv` | `unimplemented type 'list'` | 结果是 tibble，含 `dists` / `samples` 两个 list 列，先剔除 |
| 物种太少 | HC5 的 CI 极宽甚至算不出 | ≥ 5 个物种仅能作探索；正式评估建议 ≥ 10 |
| 单位不统一 | HC5 差 1000 倍 | 全部换算成 mg/L 再进模型 |
| 评估因子乱取 | PNEC 不可比 | 根据适用方法与研究设计说明所选值及依据 |

## 与别的 mod 的分工

- 单个物种的 LC50/EC50 与置信区间 → `drc` 或 `spss`（probit）；
- 多物种分布 → 本 mod；
- 混合物毒性（CA/IA）→ 用 `drc` 拟合各组后自己算 TU 和（见 docs 的说明）。

## P1 输出约定

--seed 默认 0，--unit 默认 mg/L，仅用于标识，不做换算。stats.json 保存输入 SHA-256、抽样次数、种子和估计来源。需要 digest。评估因子必须有限且为正。

## 群落多样性：`templates/ecology_diversity.py`

这个独立 Python 模板用于生态群落 alpha 多样性，不依赖 `ssdtools` 的 R
环境，也不改变原有 `templates/ssd_hc5.R` 的 SSD / HC5 / PNEC 流程。
每个样本作为一个独立群落分析，不跨样本合并计数，也不假设样本配对。

### 输入与调用

```powershell
{root}/envs/figkit/Scripts/python.exe `
    "<skill>/mods/ssdtools/templates/ecology_diversity.py" `
    --data community.csv --out results
```

输入 CSV 必须包含 `sample,taxon,count` 三列，允许额外列：

| 列 | 约定 |
|---|---|
| `sample` | 非空样本名；保持首次出现顺序 |
| `taxon` | 非空分类单元名 |
| `count` | 有限的非负整数；零计数行允许但不计入丰富度 |

同一个 `sample,taxon` 组合不能重复。每个样本的总计数必须大于零；缺列、
重复组合、负数、非整数、NaN / Inf、空样本名或空物种名都会报错，且在输入
校验通过前不创建输出目录。

### 指标与区间

- **丰富度**：`count > 0` 的物种数。
- **Shannon 指数**：`H' = -sum(p * ln(p))`，使用自然对数。
- **Simpson 指数**：采用 Gini-Simpson 多样性 `1 - sum(p^2)`；值越高越多样。
  它不是优势度 `sum(p^2)`。
- **bootstrap 区间**：固定各样本的总计数，按个体计数有放回重采样
  （等价于按观测比例做多项抽样），每个样本独立进行。默认 2000 次、
  种子 42，报告 95% 百分位 bootstrap 区间。种子按样本名派生，重采样前
  固定丰度排序，因此改变输入行顺序不会改变该样本的区间。

也可在 Python 中直接调用：

```python
from pathlib import Path
from ecology_diversity import run

summary = run(Path("community.csv"), Path("results"))
```

`run()` 返回与 `stats.json` 相同的统计字典，包含输入哈希、样本与物种数、
重采样参数和输出文件映射。

命令行可选参数为 `--boot`、`--seed` 和 `--confidence`，用于调整重采样
次数、随机种子和置信水平。

### 产物

```text
results/results.csv
results/figure.png
results/figure.pdf
results/figure.svg
results/stats.json
```

`results.csv` 每个样本一行，列为：

```text
sample,total_count,richness,richness_ci_low,richness_ci_high,
shannon,shannon_ci_low,shannon_ci_high,
simpson,simpson_ci_low,simpson_ci_high
```

出版图为三联图，依次显示丰富度、Shannon 和 Simpson，点表示观测值，
水平须线表示 bootstrap 区间；PNG 为 300 dpi，PDF 为矢量输出，SVG 保留
可编辑文字。`stats.json` 记录输入 SHA-256、行数、样本数、物种数、重采样
参数和指标定义。

### 验证

```powershell
{root}/envs/figkit/Scripts/python.exe scripts/check_ecology_diversity.py
```

验证脚本覆盖手算指标、确定性重采样、样本顺序无关性、零计数与 BOM、
PNG/PDF/SVG 完整性、输入错误处理、CLI 参数，以及旧 `ssd_hc5.R` 文件仍存在。

### 边界与解读

| 注意点 | 说明 |
|---|---|
| 读数极低的样本 | 丰富度和 Shannon 的 bootstrap 区间会明显变宽，不能把点估计当精确真值 |
| 未观测物种 | bootstrap 只能重采样已观测类群，丰富度区间不能替代 Chao1 等未观测物种估计 |
| 零计数行 | 可保留稀疏长表结构，但不增加总计数或丰富度 |
| 计数单位 | 同一次分析中各样本应来自可比的采样单元；本模板不做抽平或标准化 |
| Simpson 方向 | 本模板报告 Gini-Simpson 多样性；若上游已报告优势度，需要先做 `1 - D` 转换 |
