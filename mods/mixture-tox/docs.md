# mixture-tox

联合暴露的毒性预测：**浓度加和（CA）** 与 **独立作用（IA）**，外加 TU / MDR 判读。

## 什么时候用它

- 两种以上污染物同时暴露，要回答"混合物比各自单独作用更强还是更弱"；
- 只有单组分的剂量-反应曲线，想知道等比例（或任意比例）混合后的 EC50；
- 要判断协同 / 拮抗，但不想靠"看起来更低"这种主观判断。

## 两个模型怎么选

| 模型 | 假设 | 预测式 |
|---|---|---|
| **CA** 浓度加和 | 各组分作用位点相同、只是效力不同 | `Σ fi / ECxi(E) = 1 / C` |
| **IA** 独立作用 | 各组分作用机制独立、效应可相乘 | `E = 1 − Π(1 − Ei(fi C))` |

各组分采用相同浓度单位，fi 为浓度分数。以拟合对照为基准，抑制率 Ei(c) = 1 − Ri(c)/Ri(0)。
params.csv 中 ec50 是 4PL 上下渐近线的中点浓度。曲线、混合 EC50 和 TU 使用相对对照的抑制率，目标不可达时返回 NA。
旧版 IA 忽略比例且混淆剩余响应和抑制率，旧输出需复算。

## 调用

```powershell
{root}/envs/figkit/Scripts/python.exe "<skill>/mods/mixture-tox/templates/mixture_ca_ia.py" `
    --singles singles.csv --mixtures mixtures.csv --out results `
    [--observed obs.csv] [--replicates replicates.csv]
```

```
singles.csv    compound, conc, response      剩余响应 0–1，随浓度下降
mixtures.csv   mixture, compound, fraction   每个混合物的比例，和为 1
obs.csv        mixture, ec50_observed        可选，用来算 MDR 与 TU
replicates.csv mixture, id, ec50_observed    可选，独立重复；每个混合物至少 2 个不同 id
```

产物：`ec50.csv`（CA/IA 预测、MDR、TU）、`curves.csv`（两条预测曲线）、
`params.csv`（单组分 4PL 参数）、`stats.json`；提供 `replicates.csv` 时另有
`intervals.csv`。

`intervals.csv` 的列固定为 `label,estimate,low,high,interval`。每个混合物按独立
`id` 计算实测 EC50 的几何均值及 95% log t CI，`label` 内含样本量 `n`，
`interval` 标注为 `Geometric mean EC50, 95% t CI (log scale)`。这是实测 EC50 的
描述性区间，用于绘图误差线，不是 CA/IA 模型预测的置信带。输入须有有限的
正 EC50、非空且不重复的混合物/ID，并且每个混合物至少含 2 个独立单位。

## 判读与解析对照

MDR 为实测与模型预测 EC50 的比值。TU 为各组分实测暴露浓度除以各自 EC50 后求和。
两者均需结合误差和模型假设解读。两个模型之间的范围没有置信区间的含义，单凭点估计不能判定交互。

对照曲线 R(c)=1/(1+c/K)，K 分别取 1 和 4。等比例混合时 CA 为 1.6，
IA 满足 (1+C/2)(1+C/8)=2，得 C=√41−5，约 1.403124。

## 坑

| 坑 | 现象 | 正解 |
|---|---|---|
| 比例和不为 1 | 预测整体偏移 | 模板会直接报错；先归一化 |
| 单组分曲线外推 | EC50 落在实测浓度范围外 | 拟合区间要覆盖 EC50；否则标"外推" |
| 用不同终点/单位混合 | 预测无意义 | 同一终点（死亡率/抑制率）、同一单位 |
| 机制不同却只用 CA | 高估或低估 | 两个模型都算，看实测落在哪 |
| 低剂量 hormesis | 4PL 拟不上 | 单组分先用 `drc` 的 BC.5，或截掉刺激段 |

## 与其他 mod 的关系

- 单组分曲线拟合（尤其 hormesis）→ `drc`；
- 单物种多化合物 → 本 mod；
- 多物种分布（同一化合物）→ `ssdtools`。
