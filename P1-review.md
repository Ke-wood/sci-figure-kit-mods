# P1 扩展评估与决策

2026-12-26，基线为 core 0689284 与 mods 3988c47。覆盖全部 23 份清单。按独有能力、可替代性、验证深度、依赖成本和维护风险决定推荐位置。未收集用户频率，专业用途少不能据此淘汰。表中 MiB 为本机包目录或本地模板目录逻辑大小，未计依赖、外部软件与服务。版本箭头表示可调查的升级，未自动安装。包许可按对应安装元数据记录，图形素材与第三方色板的再分发范围仍需另核。

|扩展与来源|本机 → 上游 / 维护信号|MiB|实际验证、价值与决策|
|---|---|---:|---|
|[colorcet](https://pypi.org/project/colorcet/)|3.2.1 同版，CC-BY-4.0|1.97|fire 与 batlow、viridis 各采 32 色，编码 RGB 加权亮度逆序均为 0，不能据此证明感知均匀。保留连续和大类别色板，默认整合。|
|[palettable](https://github.com/jiffyclub/palettable)|3.3.3 同版，2023 发布，MIT 主体|1.07|Set2 八色与 paletteer 一致。清单旧仓库 404。保留 Python 访问和专属色板，折叠重复项。|
|[paletteer](https://github.com/EmilHvitfeldt/paletteer)|1.7.0 → 1.7.1，2026-12，GPL-3|0.51|R 色板聚合器。保留搜索和特定来源，升级先比色值，不能改变旧图。清单 MIT 与包不符。|
|[khroma](https://github.com/tesselle/khroma)|1.17.0 同版，2025-09，GPL≥3|4.73|bright 六色实取，适合分类。保留 Tol 方案，色觉模拟可复用 colorspace。|
|[ggpubfigs](https://github.com/JLSteenwyk/ggpubfigs)|1.1.4 同标签，2026-12 有推送，MIT + file|0.04|wong_eight 末色黑，与工作台末色灰不同。保留主题和准确来源，不按名称硬合并。|
|[icarus-figures](https://github.com/TAO-QKV/Icarus-Figures)|paperfig 0.6.0，0bcaa40 与 HEAD 一致，MIT|0.15|旧 raincloud 三位置参数报错，分组字典实绘成功。保留特色图型，普通图不切换 omicverse。禁止用 PyPI 同名包替代。|
|[sci-figure](https://github.com/xiao-yuling/sci-figure)|a44fbca 与 HEAD 一致，MIT|0.01|P0 两模板编辑和撤销哈希通过。保留输入回执与矢量导出，本地改良模板不能被上游覆盖。|
|[drc](https://cran.r-project.org/package=drc)|4.0-0 同版，2026-09，GPL-2|0.93|合成曲线中点设 3，回算 2.99895。专业保留。现有输出丢弃 ED 水平和参数行名，缺承诺的 PDF 与哈希，优先修。|
|[growthcurver](https://github.com/sprouffske/growthcurver)|0.3.1 同版，2020 发布、2021 最后推送，GPL≥2|0.44|P0 两模型参数回收通过。保留 logistic 与独立 minpack.lm 回退路径，冻结已测版本。|
|[ssdtools](https://github.com/bcgov/ssdtools)|2.7.0 同版，2026-08，Apache-2.0|15.39|18 行模拟数据成功生成区间和图。保留专用分布拟合，补随机种子、单位、输入摘要与非法参数校验。|
|[mixture-tox](mods/mixture-tox/docs.md)|本地 5004772，MIT|0.013|P0 解析解与比例测试通过。与单曲线模型不同，保留。不可达目标需标记，旧版结论需复算。|
|[rms](https://github.com/harrelfe/rms)|8.2-1 → 8.3-0，2026-12，GPL≥2|3.25|内置演示 213 行完成拟合及校准，需固定自助抽样种子。不能用 SHAP 替代校准。先在隔离副本比系数和预测。|
|[shap](https://github.com/shap/shap)|0.54.1 同版，MIT|3.19|P0 演示 442 行成功。模板静默选第二类且使用训练集。优先增加显式类别和独立留出集，保留旧回归入口。|
|[pydeseq2](https://pypi.org/project/pydeseq2/)|0.5.4 → 0.7.0，MIT|0.33|仅导入。本机 Python 3.13 满足新版 ≥3.12。跨版本先做隔离依赖解析及结果契约测试，避免改变共享环境。|
|[limma](https://bioconductor.org/packages/limma/)|3.68.5 → 4.0.1，GPL≥2|3.32|合成线性矩阵斜率 4。与 PyDESeq2 的模型前提不同，保留。跨主版需独立迁移。|
|[clusterprofiler](https://bioconductor.org/packages/clusterProfiler/)|4.20.3 → 4.22.1，Artistic-2.0|1.17|命名空间 75 个导出，未验证分析结果。保留 R 专业接口，修正许可。|
|[enrichment-gseapy](https://github.com/zqfang/GSEApy)|本地模板，GSEApy 1.3.1 → 1.3.2，BSD-3-Clause|0.009|离线抽象集合两行成功。保留离线路径。原始 P 不能标记为 FDR，需记录背景与集合文件摘要。|
|[maftools](https://bioconductor.org/packages/maftools/)|2.28.0 → 2.30.0，MIT + file|25.78|命名空间 95 个导出，未验真实数据。与 ComplexHeatmap 共享部分视觉能力，保留格式解析和统计。|
|[wgcna](https://cran.r-project.org/package=WGCNA)|1.74 同版，2026-01，GPL≥2|3.91|合成矩阵返回 6×6。与 NetworkX 解析边表有别，保持领域可选。|
|[network-tox](mods/network-tox/docs.md)|本地桥，NetworkX 3.7 同版，BSD-3-Clause 依赖|0.009|只核代码与依赖，未外发数据。外部查询有可复现性成本，保留手选。|
|[prism](mods/prism/docs.md)|本地，商业软件|0.03|合成 JSON 保留层级、数值及空值。解析与执行分开，运行需本地授权。|
|[spss](mods/spss/docs.md)|本地，商业软件|0.058|合成 OXML 读取 1.23456 而非显示的 1.23。保留解析器，未启动生产作业。|
|[grobid-bridge](https://github.com/grobidOrg/grobid-client-python)|未装 → 0.2.2，Apache-2.0|—|合成 TEI 标题提取通过。服务和客户端未验证，偏离绘图主线，实验区手选。|

## 维护与替代调研

版本来源为 [PyPI JSON](https://pypi.org/pypi/pydeseq2/json)、[CRAN DESCRIPTION 镜像](https://github.com/cran/paletteer/blob/master/DESCRIPTION)、GitHub tags 和 commits。Bioconductor 三项箭头仅表示 [3.23](https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/3.23/bioc/src/contrib/PACKAGES) 到 [3.24](https://mirrors.tuna.tsinghua.edu.cn/bioconductor/packages/3.24/bioc/src/contrib/PACKAGES) 两个快照。本机 BiocVersion 3.23.1，三个包均与该系列一致。应按本机系列检查，不能跨系列逐包更新。推送日期只代表仓库有活动。

|候选项目|决策与成本|
|---|---|
|[adjustText](https://github.com/Phlya/adjustText) 1.4.0 MIT / [ggrepel](https://github.com/slowkow/ggrepel) 0.9.8 GPL-3|已安装。8 个密集标签的 Python 基准从 28 对相交降为 0，R 图层构造成功。接入自动避让，仍需记录最终重叠数。|
|[colorspace](https://github.com/cran/colorspace) 2.1-3 / [viscm](https://github.com/matplotlib/viscm) MIT|colorspace 已装，deutan 转换实测可用。优先作为色觉校验后端。viscm 更适合人工检查连续色图，暂不增加交互依赖。|
|[ggdist](https://github.com/mjskay/ggdist) 3.3.3 GPL≥3 / [patchwork](https://github.com/thomasp85/patchwork) 1.3.2 MIT|已装，半眼图层和双图组合对象均可创建。补 R 分布和组合能力，不为此替换 Python marsilea。|
|[statannotations](https://github.com/trevismd/statannotations) 0.7.2 / [statsmodels](https://github.com/statsmodels/statsmodels) 0.15.0|已装，标注与推断应分离，优先传入已校正结果，避免在绘图层再检验。|
|[scikit-learn](https://github.com/scikit-learn/scikit-learn) BSD-3-Clause|沿用现有依赖做留出划分和模型预测复核。置换重要性可补全局审查，不能替代单样本归因。|
|[plotnine](https://github.com/has2k1/plotnine) / [seaborn](https://github.com/mwaskom/seaborn)|通用绘图与现有环境重合。优先复用已装 seaborn，暂不引入第二套图形语法。|
|[MarkItDown](https://github.com/microsoft/markitdown)|通用文档转换与 TEI 结构化目的不同。两者均留在绘图默认入口之外。|

先整合入口与证据，再升级底层依赖。安装新版本要使用隔离副本比对行为和结果。不按星数淘汰专业包，未跑过的服务、安装增量和专用结果不作可靠性承诺。
