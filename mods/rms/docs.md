# rms（临床预测模型：nomogram + 校准曲线）

> 临床预测模型可视化 mod。封装 CRAN `rms`（8.2-1，`GPL (>= 2)`）。

## 用途

把多因素回归模型变成临床可用的工具与评估图：

- **nomogram（列线图）**：各变量打分 → 总分 → 预测概率/生存率（临床评分表的图形化）
- **校准曲线（calibration）**：观测 vs 预测，判断模型准不准、有没有过拟合
- **系数 / HR（OR）表**：`cph`（Cox）/ `lrm`（logistic）的规范系数与置信区间

## 实测调用（rms 8.2-1，2026-11-23 本机 R 4.6.1 实跑）

```r
library(rms); library(survival)
dd <- datadist(mydata); options(datadist = "dd")          # 必须先设 datadist
f  <- cph(Surv(time, status) ~ age + sex + ph.ecog + wt.loss,
          data = mydata, x = TRUE, y = TRUE, surv = TRUE, time.inc = 180)

sf  <- Survival(f)                                        # 线性预测子 -> 生存概率
nom <- nomogram(f, fun = list(function(x) sf(180, x)),     # 含"180 天生存率"刻度
                fun.at = c(.95,.9,.8,.7,.5,.3,.1,.05),
                funlabel = "180 天生存率")
plot(nom)

cal <- calibrate(f, u = 180, method = "boot", B = 200)     # 校准曲线
plot(cal)
```

> 两个必踩的坑（实测）：
> 1. 不先 `datadist()` + `options(datadist="dd")`，`nomogram`/`calibrate` 直接报错。
> 2. 生存概率刻度要用 `Survival(f)` 映射：`fun=list(function(x) sf(u, x))`；
>    随便写 lambda 会报 `'x' and 'y' lengths differ`。`calibrate` 要显式给 `u=`。

## 本机实测输出（survival::lung 演示，n=213）

- cph 拟合 n=213
- 列线图含 age/sex/ph.ecog/wt.loss 刻度 + Total Points + 线性预测子 + "180 天生存率"概率刻度
- 校准曲线：`Mean |error| = 0.038`（越接近 0 越准）
- 系数示例：age HR 1.013（每增 1 岁风险 +1.3%）

产物：`nomogram.pdf` / `nomogram.png` / `calibration.pdf` / `calibration.png` / `coef_table.csv`。

## 模板

`templates/nomogram.R`：CSV（time/status/协变量）→ cph → nomogram + calibration + 系数表。

```bash
Rscript templates/nomogram.R --demo --out results
Rscript templates/nomogram.R --data cox.csv --time time --status status \
        --covars age,sex,ph.ecog --u 180 --out results
```

## 注意事项

- **status 约定**：0=删失，1=事件/死亡（survival 也接受 1=删失/2=死亡 的 1/2 编码）。
- 中文标签在默认 `pdf()` 设备上会 `mbcsToSbcs` 转码失败；模板检测 `capabilities("cairo")`，
  有 cairo 就用 `cairo_pdf()` + `png(type="cairo")`，中文正常。
- 纯 R + CRAN 二进制，Windows 无需编译器。
- 校准的 `B`（bootstrap 次数）越大越稳，正式出图建议 ≥200。

## 回退

- 系数表：`survival::coxph` + `broom`。
- 校准：分箱后手算观测 vs 预测。
- KM 曲线美化（风险表）：`survminer`（本机未装，可按需另装）。

## P1 输出约定

--seed 固定重抽样随机数种子，默认 0。run.csv 记录种子、样本量、时间点与版本，calibration.csv 保存绘图所用校准表。

## 独立外部验证（prediction_audit）

`templates/prediction_audit.py` 对**外部验证集上已经固定的二分类预测概率**做独立评估，不重新拟合模型，不把训练集或交叉验证内预测混入外部验证。输入 CSV 必须有 `outcome`（0/1，且两类均存在）与 `probability`（有限数值，范围 `[0, 1]`）；可保留其他列，模板只读取这两列。

```python
from pathlib import Path
import runpy

audit = runpy.run_path("templates/prediction_audit.py")
result = audit["run"](
    Path("external_validation.csv"),
    Path("audit_output"),
)
```

也可直接运行命令行：

```bash
python templates/prediction_audit.py external_validation.csv audit_output
```

输出目录包含：

- `figure.png`、`figure.pdf`、`figure.svg`：183 × 86 mm、300 dpi 的三面板出版图（PDF 使用 Type 42 字体，SVG 保留可编辑文本）。
- `results.json`：样本量、事件数、患病率、Brier、校准表、决策曲线网格及 Bootstrap 设置；所有数均为有限 JSON 数值。

统计口径：

- **Bootstrap**：默认 500 次、随机种子 42，按 `outcome` 分层并固定预测概率重抽样；区间为 2.5%–97.5% 百分位区间。区间只反映当前外部验证样本的抽样不确定性，不包含模型开发、变量选择或阈值选择的不确定性。
- **Brier**：`mean((probability - outcome)^2)`，同时报告点估计与 Bootstrap 95% CI。
- **校准图**：按等宽概率箱 `[0,0.1)` 至 `[0.9,1]` 分组，空箱省略；横轴为箱内平均预测概率，纵轴为实际事件比例，点和竖向区间表示观测事件比例及其 Bootstrap 95% CI。样本很少的箱区间会很宽，应结合箱内例数解释。
- **决策曲线**：阈值概率为 0.01–0.99、步长 0.01。模型净获益为 `TP/n - FP/n × p/(1-p)`，阴影带为模型净获益的 Bootstrap 95% CI；同时绘制“全部干预”与“均不干预”参照线。纵轴只展示常规临床有用区间，区间外数值仍在 `results.json` 中完整保留。

校准和决策曲线用于描述外部样本中的预测表现，不替代预设的临床效用目标、样本量论证或独立多中心验证；不要依据同一外部验证集反复调整阈值后仍把结果称为完全独立验证。
