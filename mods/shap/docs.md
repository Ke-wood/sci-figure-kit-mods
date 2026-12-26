# SHAP

> 模型可解释性 mod。封装 PyPI `shap`（0.54.1，MIT）。

## 用途

解释任意黑盒模型的预测（不限于线性模型）：

- **全局特征重要性**：`beeswarm`（蜂群，含方向与分布）/ `bar`（平均 |SHAP|）
- **单样本归因**：`waterfall`（把预测从基准值逐特征推到结果）/ `force`
- **特征依赖 / 交互**：`scatter`（非线性与交互效应）

## 实测调用（shap 0.54.1，2026-11-23 本机 figkit py3.14 实跑）

真实 API：

```python
import shap
explainer = shap.TreeExplainer(model)   # 树模型用 TreeExplainer（快）；其他模型用 shap.Explainer(model, X)
expl = explainer(X)                     # 返回 Explanation 对象，.values 形状 n × features
shap.plots.beeswarm(expl)               # 蜂群
shap.plots.bar(expl)                    # 平均 |SHAP|
shap.plots.waterfall(expl[0])           # 第 0 个样本的归因瀑布
shap.plots.scatter(expl[:, "feat"])     # 单特征依赖
```

## 模板任务与数据划分

模板在数值特征上训练随机森林。用 --task regression 或 --task classification 明确任务。
auto 沿用旧的少量整数类启发式，低基数连续量请显式指定回归。
分类用 --class-label 指定原标签，多分类必须提供。二分类省略时使用排序后第二类。
--holdout 0.2 --seed 7 表示先划出 20% 解释样本，只在剩余行训练。分类分层抽样。
默认 --holdout 0 沿用训练集解释，不能当成交叉验证或样本外性能。
同一对象的重复测量与时序数据不宜用随机行切分。

stats.json 记录特征、任务、类别、零基行号、版本和解释加和误差。
shap_predictions.csv 对照模型输出与重构值。分类对照选中类的概率。
图同时导出 PNG、PDF、SVG。上游 API 的示例仅适用于维度匹配的解释对象。

## 本机实测输出（sklearn diabetes 演示，442 样本 × 10 特征）

Top-5 特征（平均 |SHAP|）：

| 特征 | mean_abs_shap |
|---|---|
| s5 | 27.52 |
| bmi | 26.36 |
| bp | 8.24 |
| s6 | 4.82 |
| s3 | 4.38 |

方向与临床常识一致（bmi、bp 是糖尿病强预测因子）。**这是 sklearn 自带数据集的演示数值，非实验结论。**

产物：`shap_beeswarm.png` / `shap_bar.png` / `shap_waterfall.png` /
`shap_dependence_<top特征>.png` / `shap_importance.csv`。

## 模板

`templates/shap_explain.py`：CSV（特征列 + 目标列）→ 训练随机森林 → SHAP 四图 + 重要性表。

```bash
python templates/shap_explain.py --demo --out shap_out
python templates/shap_explain.py --data data.csv --target y --out shap_out
```

## 注意事项

- 本机依赖已齐（numpy 2.4.6 / scipy 1.18.1 / scikit-learn 1.9.1 / pandas），装它**只新增 shap + slicer 两个纯 Python 包**，不顶动核心依赖。
- SHAP 只吃**数值特征**；类别特征请先 one-hot / 编码。
- 本 mod 是分析库，也可只导出 SHAP 值 CSV 交给下游绘图。

## 回退

`sklearn.inspection.permutation_importance`，或线性/GLM 模型的标准化系数大小。
