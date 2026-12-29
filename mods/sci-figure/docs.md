# sci-figure（模板库）

## 差异热图和样本质量

在已有表达分析上切换 `evidence_plot.plot(result, view="ma")` 查看 MA 图。纵轴保留原模型的 log2FC 与逐项 95% 区间。edgeR QL 未提供相应标准误，图脚注明原因。

`expression_qc_stats.analyze(rows,samples,engine,top,direction)` 接收每行 [ID,log2FC,q,status,各样本原始值…] 及保持原顺序的 [Sample,Group,Factor]。热图按 q < 0.05、|log2FC| ≥ 1 和方向筛选非常量行，按 q 升序、|log2FC| 降序、ID 升序取前 2–150 项，按行样本标准差计算 z 分数。行列采用欧氏距离、平均连接和最优叶序。样本分组和可选批次仅作注释，不参加计算。

- DESeq2 采用 log2(count / sizeFactor + 1)。直接 limma 使用已标准化 log2 输入。limma-voom 和 edgeR 以过滤后的列和乘 TMM 因子为有效文库大小 L，分别使用 log2((count+0.5)×10⁶/(L+1)) 和 log2(1+count×10⁶/L)。
- 样本 Pearson 相关与 PCA 使用全部非常量、status 为 tested 的行，不截取差异基因。PCA 按特征中心化，不缩放标准差。样本分布展示全部 tested 行的中位数、四分位数和极值。相关和 PCA 均作探索性描述。
- `matrix_plot.plot` 视图为 de_heat、sample_corr、distribution 和 sample_pca。可附加与样本顺序一致的 batch 标签数组。请勿把筛选后的热图组间分离解释为独立的显著性检验。

## SampleInfo 与多组表达对比

在 `expression_stats.analyze` 中提供可选 design 字典。samples 是按矩阵列顺序排列的 [样本 ID,组别] 列表，weights 以组名为键，必须覆盖全部 2–8 组且正负权重之和为零。每组至少两个样本。工作台负责将独立的 SampleInfo 按 ID 匹配。无 design 时保留原有两组入口。

每次分析生成一个命名对比，全组共同拟合，权重为零的组仍进入模型。Control 为 −1，Low 和 High 各为 0.5 表示两个处理组的平均对数表达与对照的差。权重不会自动缩放。DESeq2 和 edgeR 使用数值对比，limma 通过 contrastAsCoef 直接拟合对比系数，以保留观测权重下的标准误。结果 model 记录设计矩阵与实际权重。BH 校正在每个 Contrast 内进行，不涵盖多次对比。

### 设计调整

可在 design 字典的 adjust 中提供按样本对齐的列。Subject、Batch 是分类控制项，首次出现的水平作参考。每个 Subject 在每组恰有一个观测。其他列按连续协变量处理，使用样本均值和样本标准差转为 z 值。设计矩阵包括组别指示列、控制项虚拟变量和标准化的数值列，控制项 Contrast 权重为零。检测缺失、混杂、共线及剩余自由度。控制项均为加性固定效应，不能替代随机效应、交互模型或缺失配对分析。

limma-voom 和 edgeR 在多组模式按 Group 做 filterByExpr，联合设计用于后续估计和检验。DESeq2 用完整设计矩阵估计离散度及效应。模型只读取数值设计，原始字段名和水平名不参与 R 代码构造。返回 model.adjust、model.encoding 与实际模型矩阵以便复核。表达质控和 PCA 始终显示未扣除控制项的归一化表达值。

执行 scripts/check_multigroup.py 与 scripts/check_adjusted.py 可验证正反向对比、独立 OLS 对照及错误设计。

## 原始表达矩阵

`templates/expression_stats.py` 的 `analyze(method, headers, rows, rscript=...)` 调用同目录的 expression.R。首列特征 ID 唯一，之后按 `Control:C1, Control:C2, Treated:T1, Treated:T2` 编写列名。组按首次出现排序，第二组相对第一组，每组至少两个独立生物学重复。此简化入口无配对、批次或协变量。输入完整矩阵，勿预先按差异筛选。

- `deseq2` 使用原始非负整数 counts，median ratio 归一化，Wald 检验和逐项正态区间。保留 DESeq2 的 Cook 距离检查与独立过滤（alpha 0.05），禁用异常值自动替换。abundance 为 baseMean，statistic 为 Wald 统计量。
- `limma` 与 `edger` 均对原始 counts 使用 filterByExpr 和 TMM。前者用 voom、lmFit、eBayes 和后验方差的 moderated t 区间，后者用 estimateDisp、glmQLFit、glmQLFTest。abundance 分别为平均 logCPM 和 edgeR logCPM，statistic 为 t 或 F。QL F 检验未直接返回系数 SE，因此区间留空。
- `limma_log` 仅接收已标准化的 log2 表达值，直接 lmFit 和 eBayes。abundance 是输入行均值。无需再取对数。
- 输出全部行。status 为 tested 的行进入火山图，按模型给出的 BH q < 0.05 且 |log2FC| ≥ 1 标色。all_zero、low_expression、independent_filter、not_tested 分别表示全零、低表达、独立过滤或未获得有效检验。未在绘图时重新校正。Samples 中记录 size factor、TMM 缩放因子或已归一化输入的 1。

使用 R 4.6.1、Bioconductor 3.23 的 DESeq2 1.52.0、edgeR 4.10.7、limma 3.68.5 验证。独立运行时令 STUDIO_RSCRIPT 指向 Rscript，R_LIBS 指向本地包目录。可用 `BiocManager::install(c("DESeq2","edgeR","limma"), update=FALSE, ask=FALSE)` 准备环境。用科学 Python 执行 scripts/check_expression.py 进行回归。绘图调用 evidence_plot.py 的 plot(result)。超过 2000 个有效特征时将密集点和区间栅格化，保留矢量文字与坐标轴。

## 独立汇总表分析

科学 Python 在 templates 下调用 evidence_stats.analyze(method, headers, rows)，把返回值传给 evidence_plot.plot(result, theme="color", view="original")。只需 NumPy、SciPy 和 Matplotlib。名称列唯一。

- volcano 使用 Feature、log2FC、p、SE，支持 Gene 或 ID、log2FoldChange 或 logFC、pvalue 或 P.Value、lfcSE。需输入完整检验族，按原始 p 做 BH。q < 0.05 且绝对 log2FC ≥ 1 时着色。SE 应为同一效应尺度的标准误，缺失则不画该点区间。原始 p 为零的显示位置封顶，结果值不变。plain 隐藏顶部标签。
- forest 输入 Study、Effect、SE，研究相互独立，效应尺度及方向一致。比值先取自然对数并使用对数尺度的 SE。固定效应使用逆方差，随机效应采用 DerSimonian–Laird，τ² 下限为零，双侧正态近似区间。默认随机效应，fixed 显示固定效应。研究很少时区间可能偏窄。
- enrich 输入 Term、Hits、Selected、SetSize、Background，所有计数使用同一背景。支持 GeneRatio 和 BgRatio 两个分数字段，或 Overlap 配合 Selected、Background。包含零命中的完整检验族，单侧超几何概率，BH 校正，命中比例为 Hits / Selected。Wilson 区间描述该比例，不能解释为富集倍数区间。bars 添加条形底图。

## Matrix 独立分析

直接在 templates 目录使用科学 Python，依赖 NumPy、SciPy 1.16+、Matplotlib，不启动商业应用。首列是唯一字符串样本 ID，后续 2–24 列为数值变量。要求 4–2000 行独立样本，聚类限 150 行。不自动填补缺测，也不静默丢弃样本。

```python
import csv
from matrix_stats import analyze
from matrix_plot import plot

with open("measurements.csv", encoding="utf-8-sig", newline="") as f:
    headers, *rows = csv.reader(f)
result = analyze("pca", headers, rows)
plot(result, view="scree").savefig("scree.pdf")
```

- pearson 与 spearman 计算所有唯一变量对，双侧检验。p、q 分别是原始检验和 Benjamini–Hochberg 校正。Pearson 使用 Fisher z 逐对区间。Spearman 采用平均秩，每次按整行重采样并重新排名，百分位区间不作同时校正。少于 500 行时优先用 9999 次随机置换的 p_perm、q_perm，统计绝对相关不小于原值的次数，加一校正。星号以该列 q_perm 为准。其余情况 Spearman 使用渐近检验。完美相关可能产生退化区间。
- cluster 按列使用样本标准差做 z 标准化，两轴欧氏距离、平均连接、最优叶序。变量树用整行重采样后相同叶集的复现比例，根不计入，不解释为置信水平。结果保存两棵树和从零开始的排列索引。
- pca 对相同标准化矩阵做薄 SVD。方向绝对值最大项取正，scores 为投影，loadings 为单位方向。view 可用 scores、score_points、biplot、loadings、scree。碎石图显示按降序排列的解释方差比例和逐项百分位区间，不对单个观测画误差线。
- PCA 和 cluster 可传 `analyze(method, headers, rows, grouped=True)`。首两列为样本 ID 和组名，后续为 2–24 个变量。组别仅用于展示，按首次出现顺序分配颜色，热图注释随样本重排。支持 1–8 组，`plot(result, colors={"Control":"#124666"})` 可指定组色。
- 分组 scores 图的加号为组均值。将已拟合的 PC1、PC2 视为固定坐标，在独立、组内近似二元正态的前提下画逐组 Hotelling 95% 均值置信椭圆。半轴为样本协方差特征值乘 2(n−1)F₀.₉₅(2,n−2)/(n(n−2)) 后开平方。未计入主轴估计误差，不表示个体覆盖范围，不能据重叠判断组间显著性。少于 3 个样本或协方差奇异时仅保留散点，原因见 ellipses。score_points 可隐藏椭圆。
- Biplot 保留原始得分，单位方向在前两轴的投影按同一倍率放大，倍率见图脚。最多画投影长度最大的 10 个非零方向。全部系数见 loadings。
- 重采样 1000 次，种子 27319。PCA 和聚类在每次重采样重新标准化。遇常量跳过该次，Spearman 按变量对记录有效次数。有效率不足 90% 不报告相应区间或支持率。小样本、强并列和近重特征值应谨慎解释。

## 独立设计分析和区间图

本地扩展 templates/design_stats.py 的 analyze(method, rows) 只用 NumPy、SciPy 和 statsmodels。templates/design_plot.py 的 plot(stats) 只读取返回结果。各项比较均为双侧，方向 second − first，同一分析内所有对比一起做 Holm 校正。图中均值及比较表差值是逐项 95% CI，没有作同时区间校正。样本量按独立实验单位计算，技术重复应先汇总。

- rm 输入每行 [条件名, 数值, 受试者编号]，完整配对。检查残差与异常值，球形性存疑时使用 p_GG。轨迹对应独立受试者，图示各条件边际 t 区间，差值用配对 t 检验。
- mixed 同上，可省略缺测条目。条件作分类固定效应，受试者作随机截距，同质独立正态残差。REML 拟合，Wald 渐近推断，假设给定已观测信息后随机缺测。小样本、随机斜率或额外时间相关性需要进一步建模。
- two_post 每行 [A, B, 数值]，three 每行 [A, B, C, 数值]，各格平衡且独立，近似正态和同方差。报告全部主效应与交互，F 检验各自未校正。其余因素固定比较一个因素，使用合并残差。交互明显时优先解释简单效应。

scripts/check_design_spss.py 接受 SPSS 自带 Python 的路径，只发送固定合成数据，核对 F、Greenhouse–Geisser 校正 p、混合模型估计均值及方差分量。SPSS 的有限自由度检验与本模板渐近推断不可互换。

## 五个本地 Mod 的共用区间图

运行 `python templates/interval_plot.py intervals.csv figure`，可用 `--reference 0` 添加零差值线。统一列名为 label,estimate,low,high,interval，每份表限一种区间定义且各行标签唯一。按原始顺序每 16 行一页，生成 PNG、PDF、SVG 和输入摘要。不重新计算统计结果。条件优势比默认参考线为 1，无穷上限以箭头表示。网络图中的范围仅代表阈值敏感性。

## P2.5 自有分析模板

在本 Mod 目录内运行。使用 figkit 的 Python、NumPy、Matplotlib 和 SciPy 1.16 以上。输入为 UTF-8 CSV，输出使用新目录。示例均为合成数据。

```sh
python templates/group_effects.py examples/groups.csv welch
python templates/group_effects.py examples/groups.csv pooled --equal-var
python templates/group_effects.py examples/distributions.csv rain --view raincloud --theme muted
python templates/paired_effect.py examples/pairs.csv paired
```

- [独立组样图](examples/groups.png) 左侧展示原始点和各组均值的 95% t CI，右侧为后组减前组的多重比较区间。严格使用 group,value 两列，按首次出现排序。每组至少两个独立单位且方差为正，技术重复先按实验单位汇总。每页支持 2 至 6 组。用 --ylabel 指定测量名称和单位。
- --view 可选 points、[box](examples/box.png)、[violin](examples/violin.png)、[raincloud](examples/raincloud.png)。--theme 可选 color、muted、mono。空心菱形为均值。箱体为四分位区间，中线为中位数，须线到 1.5 倍 IQR 范围内最远观测。散点包含离群点。小提琴和雨云的核密度按组归一化，用 Scott 带宽并限于实测范围。工作台和脚本对 n < 5 的组都省略密度，仅作展示上的保守选择。样本量仍以 n 标注为准。
- 默认 Welch’s ANOVA 与 Games–Howell。预先有共同方差假设时使用 --equal-var 调用 One-way ANOVA 与 Tukey HSD，样本数不等时使用 Tukey–Kramer。需评估独立性、分布和异常值，小样本时解释区间需谨慎。所有组对均输出，stats.json 中 p_adjusted 已计入同族比较。
- [配对样图](examples/paired.png) 要求 id,before,after，独立实验单位各占一行。差值为 after 减 before，双侧 Paired t-test 假定差值近似正态。相同数值的点横向分开。不可把重复测量的多时间点拆成多次未校正检验。

两套脚本导出 PNG、PDF、SVG 以及 stats.json。配对还输出逐行差值。原有柱图与回归模板仍可单独使用。

一套 SCI / Elsevier 风格的绘图脚本模板与参考文档（MIT）。

来源：https://github.com/xiao-yuling/sci-figure

## 什么时候用它

- 想**照着一个完整可跑的脚本改**，而不是从零写
- 需要一份「投稿前该检查什么」的清单

## 里面有什么

- `examples/python/` —— 8 个图型的完整脚本：bar / errorbar / heatmap /
  histogram / line / multipanel / scatter / violin_box
- `references/` —— `style-guide.md`（期刊 rcParams 配方）、
  `chart-patterns.md`、`backend-selection.md`、`qa-checklist.md`
- `examples/gallery/` —— 对应的成品预览 PNG

**这些是模板，不是库** —— 读它、抄它、按本项目数据改写，不要 import。
读之前先看下面的实测文件清单确认路径。注意 `examples/gallery/*.png`
在稀疏拉取时被跳过了（省流量），需要预览图就 `--full-fetch` 重装。

## 注意

这个仓库原本是一个 Claude skill。本 mod 只取它的 `examples/` 与
`references/` 当模板用，不装载它自带的 skill。

## 实测 API

**代码在位（实测列目录，相对 vendor/src）**（2026-10-06T00:20:37+08:00 由 `mod.py verify --write-docs` 实测写入，非凭记忆）

```
LICENSE
README.md
examples/python/bar_example.py
examples/python/errorbar_example.py
examples/python/heatmap_example.py
examples/python/histogram_example.py
examples/python/line_example.py
examples/python/multipanel_example.py
examples/python/scatter_example.py
examples/python/violin_box_example.py
references/backend-selection.md
references/chart-patterns.md
references/qa-checklist.md
references/style-guide.md
```

## 误差标注

本地柱图要求每行对应独立单位，绘制原始点和均值 ± SEM，逐组列 n。单点组只画观测值与柱高，说明误差不可估。分组散点图按独立同方差正态残差的线性模型绘制均值的逐点 95% t 区间。少于三点或横坐标无变化时仅画原始点，残差近零时标明原因。技术重复、配对观测及汇总数据请先按设计处理，不直接套入独立重复模板。

### Batch contrasts 与联合比较

在 Counts 或 LogExpression 的「来源与关联」打开 Contrast 管理器，选择批量创建，先配置 SampleInfo、模型及实验单位。第二步生成全部两两比较或相对参照组的比较，亦可逐行编辑权重。每批 1–28 项，逐项独立运行。停止后保留已运行项。可勾选失效项重跑。

勾选 2–8 个同表同模型、同控制项和软件版本的独立结果，复用快照。共同有效检验背景内逐对比使用 BH q < 0.05 且 |log2FC| ≥ 1，无跨对比校正。Both 允许方向相反，Up / Down 只统计对应方向。热图以命中数降序、最小 q 升序筛选，显示原始 log2FC。森林图按指定 Feature ID 或默认首位展示逐项估计和原模型 95% CI，菱形代表命中。共享样本不合并效应，edgeR 缺少区间时仅绘点并提示。更改任一来源需重新生成联合结果。

### UpSet、Venn 与交集提取

在联合比较窗口，第一列选择参与比较的 Contrast，最后一列选择交集必含项。默认允许其他所选对比命中，勾选「仅限」可获得互斥区域。例如同时比较 C1、C2、C3 并要求 C1 和 C2 时，包含模式合计 110 与 111，精确模式只取 110。

图形属性可切换 UpSet 或 Venn。UpSet 画最大的 15 个非空互斥区域，括号内是集合总数。Venn 仅支持 2–3 项，面积为示意。图中区域计数基于全部共同有效检验，与热图 Top N 无关。结果包 contrasts/Regions.csv 列出全部非空区域，Intersection.csv 给出筛选特征和每项效应、q、检验状态，Features.csv 可追溯未检验特征。Membership 按 C1 至 Cn 顺序读取，导入电子表格时请设为文本以保留前导零。

「提取交集为独立表达表」按原矩阵行序复制命中特征，生成静态副本。后续来源变动应在联合结果中重新提取。差异检验与多重校正应在原始完整检验范围内完成。

### Partial correlation 与 Regression

Matrix 首列为唯一观测 ID，在 Analyze 中选择方法，点击 Model variables 指定结局、主变量和可选数值协变量。按列名保存角色，选中的列须完整，最多 2000 个独立样本、12 个预测变量。回归的分类预测变量可在 Model options 指定参照组。偏 Pearson 相关以线性残差计算，Fisher z 区间为近似区间。

Multiple linear regression 的预测图同时给出均值 95% CI 和新观测 95% PI。Binary logistic regression 以 1 表示事件，给出概率逐点置信带及 OR 的 Wald 区间。两者均固定其他变量于样本均值，区间不做同时覆盖保证。图形属性可切换系数图、残差图、Cook 距离和线性模型 Q–Q 图。Diagnostics 保留样本 ID 与杠杆值，4/n 只作排查参考。完全共线、完全或准完全分离等情况应调整设计。

### Survival 与 ROC

沿用 Matrix → Analyze → Model variables。每行一位独立受试者，首列为 ID。Kaplan–Meier 和 Cox proportional hazards 均要求正随访时间、事件编码 1、右删失编码 0，假定独立删失。时间起点应一致，不含延迟入组、竞争风险或时间变化协变量。

- Kaplan–Meier 支持不分组或一个数值列分组（最多 6 组）。显示删失标记、时刻之前的风险人数、Greenwood log–log 逐点 95% CI 和整体 Log-rank。生存率为 0 或 1 时区间不可用，中位时间取首次达到或低于 0.5 的时刻，未达到则留空。
- Cox PH 选择一个或多个预测变量。森林图给出每单位变化 HR 与 Wald 95% CI。Efron 处理并列事件，比例风险检验见 PH test，并需结合数据评估。
- ROC 的 Truth 选择 0/1 标签，1 为阳性。选择 1–8 个同一批样本上的预测分数，分数越大越阳性。建议使用独立验证集。AUC 计并列 0.5，区间采用 DeLong 正态近似。多分数成对 DeLong 检验使用 Holm 校正。零方差、样本不足时相应区间或检验留空。Youden 在观测阈值中取最大值，分数大于或等于阈值判阳性。该阈值只供探索，需要外部验证。

### Model options 与诊断

Matrix → Analyze → Model variables 后，OLS、Logistic 和 Cox 可用 Model options 配置预测变量。文本类别自动取排序首项为参照，数字类别可手动选取参照。2–12 个水平，使用 k−1 个指示变量。二阶交互保留对应主效应，展开后最多 32 项。预测固定其他连续变量于样本均值、分类变量于参照水平，交互按这些条件重算。Encoding 记录编码，VIF 为逐展开列的方差膨胀因子。

OLS 报告 Koenker–Breusch–Pagan 检验，可开启 HC3 稳健标准误。开启后只报告均值区间。Logistic 可选 HC0。Cox PH test 在 Efron 并列事件的部分似然下，对系数与 log(time) 的交互做全局和逐项得分检验，逐项 p 未做多重校正。该检验对其他类型的时间趋势可能不敏感。

### Logistic → ROC 与 Calibration

Binary logistic regression 在 Model options 中配置 ROC / Calibration。默认 In-sample 标记为拟合样本，可能高估效果。可选 2–10 折分层交叉验证，设置随机种子与 200–5000 次 Bootstrap。每一类样本数至少等于折数。每折独立估计系数，训练集缺水平、共线或分离时终止并提示。编码、参照水平和交互结构由分析计划指定。变量筛选需独立于验证数据。

- 同一结果可在图形属性切换 ROC 和 Calibration，不必重跑模型。旧版 Logistic 快照需重跑一次才有验证数据。
- Scores 保留 ID、真值、评价用概率、折号及完整拟合概率。折外模式下 ROC 和校准均使用每个样本所在验证折的预测。各折训练集有重叠，仍需外部验证。
- Validation 报告 AUC、Brier 和 Log loss。95% 百分位区间按真值分层，对固定的真值与预测分数对重采样。Bootstrap 种子为分折种子加一。区间不包含重新训练、变量选择和重新分折的不确定性。AUC 表另列条件 DeLong 近似。Youden 阈值仅用于探索。
- Calibration 显示 10 个等宽概率箱中的非空箱，横轴为平均预测概率，纵轴为实际事件比例，误差线为 Wilson 95% 区间。

### 出版主题与误差

图形 → 精细编辑 → 出版主题与误差。Nature、Science 和 Cell 为独立设计的风格参考，不代表期刊官方模板或合规认证。主题可收藏和迁移，优先保留手动组色、字体和线宽。按需启用刻度旋转、显著性括号避让和图例自动定位。手动移动标注或固定 Y 轴范围时尊重原设置。

描述图及独立组 Welch、One-way ANOVA、Welch’s ANOVA 支持按图选择 SD、SEM、95% t CI 或 95% Bootstrap CI。后者按组对原始观测重采样 2000 次，固定种子 42 并按组名派生，取均值的百分位区间。选择误差表达只改变图示，不改原统计表与校正检验，不随样式复制。模型、配对及秩分析保留各自的区间定义。

### 主题对比和 Layout 实时样式

在图形的「精细编辑 → 出版主题与误差」中并排预览当前数据的三套主题。选择后可撤销，直接关闭不改变项目。在「出版设置」中可勾选实时应用尺寸与字体。独立组检验图若覆盖了图示误差，图形与统计结果包中的 display_intervals.csv 记录实际绘制的均值与上下界。

在 Layout → 统一样式中可选择整页出版主题、勾选实时应用，并选择按组名锁定颜色、共享图例和同量纲 Y 轴。预览逐张更新，所有覆盖仅对当前页有效。组色锁定按完整组名排序分配，期刊主题最多 8 组，基础色板最多 6 组。支持描述图和独立组均值图（Welch、One-way ANOVA、Welch’s ANOVA），其余图形保留各自图例和语义颜色。共享 Y 轴要求整页均为上述支持的均值或描述图，由用户确认量纲一致。勾选共享图例后页面底部保留 12 mm 供组色说明使用，请避开独立标注。
