# Ozkirli 等（2025）MATLAB 脚本逻辑与逐文件审阅

## 1. 审阅范围与结论摘要

本报告审阅用户指定的 12 个 MATLAB 文件，并参考以下三份文档：论文正文、Peer Review File、Supplementary Information。审阅方式为静态代码审查和论文—代码交叉核对；本次没有在 MATLAB 中实际重跑分析，因此“与论文结果数值完全一致”尚未得到运行级验证。

这套代码的核心研究问题是：当当前刺激与上一试次刺激相似时，序列依赖是否会降低反应误差的离散程度（error scatter），从而产生所谓 superiority effect。论文的经验结论是：iso（|Δ|=0°）与 ortho（|Δ|=90°）的误差离散程度相近，而 mid（|Δ|=45°）更高，形成倒 U 形；这与 cue-integration 和 Bayesian 参考模型所预测的 iso 优于 ortho 不一致。

代码主干完整地实现了论文所述流程：

1. 合并 22 项研究的标准化 CSV，并把实验和条件拆成 49 个 dataset grouping。
2. 在被试×实验×条件层级进行异常值剔除、刺激特异性偏差残差化，并生成序列依赖控制变量。
3. 对每个 grouping 的 error scatter–|Δ| 关系分别拟合二次和三次加权多项式，以 BIC 选模。
4. 从最佳模型提取 iso、mid、ortho 三点的预测误差离散程度。
5. 用最大随机效应结构的线性混合模型检验三个水平，并比较完整模型和“iso=ortho”的降阶模型。
6. 生成主文 Figure 2–4、Supplementary Figure S1–S7 和 Table 1 对应输出。

当前代码包并非完全可直接运行：`figureS1.m` 存在明确的过期变量名/未定义变量问题；另有若干路径、输出目录、分组顺序和字段命名上的稳健性问题，详见第 6 节。

## 2. 研究变量和分析单位

- `theta`：当前试次刺激方向/朝向。
- `resp`：被试调整反应。
- `error`：反应误差。
- `delta`：上一试次刺激减当前试次刺激的角度差 Δ。
- `iso`：|Δ|=0°；主分析取多项式在 0° 的预测值，控制分析用 0–10° 分箱。
- `mid`：|Δ|=45°；控制分析用 40–50° 分箱。
- `ortho`：|Δ|=90°；控制分析用 80–90° 分箱。
- `error scatter`：给定 |Δ| 时折叠后误差的标准差，是精度的反向指标。
- `obs`：原数据集内部被试编号。
- `obsid`：跨数据集重新编码后的全局被试编号。
- `codenum`：实验×条件层级的数据集编号，对应论文中的 49 个 datasets。
- `studynum`：原始研究 CSV 的编号，对应 22 项研究。
- grouping level：论文所说的 experiment–participant–condition 层级；代码最终约有 1,000 个 grouping，剔除不合理拟合后保留 997 个。

## 3. 总体调用链与数据产物

```text
data/*.csv
   |
   v
preprocess_create_master_table.m
   -> results/SD_ma_master_table.csv
   |
   +--> table1.m
   |      -> results/tables/summary_studies.csv
   |
   +--> estimate_polynomial_mvav.m
          -> results/sd_estimates.mat
               |
               +--> figure2.m
               +--> figure3B_S7.m
               +--> figure4.m
               +--> figureS6.m
               +--> linear_mixed_models.m
                       -> results/tables/LME.txt

SD_ma_master_table.csv
   +--> figure2.m
   +--> figure4.m
   +--> figureS1.m
   +--> figureS2to5.m

model/SD_ma_model_bayesian.m
   +--> figure3A.m
   +--> figure4.m
```

`main.m` 按上述依赖顺序串行运行全部步骤。`utils/` 中的 `computeHedges_g`、`plot_violin`、`plot_mean_ci`、`hline`、`linspecer`、`blue2pink` 等负责效应量、统计汇总和绘图；`model/SD_ma_model_bayesian.m` 提供 Bayesian 参考模型模拟。

## 4. 逐文件介绍

### 4.1 `main.m`：总控入口

作用：把预处理、估计、汇总、绘图和 LMM 依次执行，是复现整篇论文的入口脚本。

执行顺序：

1. 加载 `utils`。
2. 调用 `preprocess_create_master_table` 创建统一主表。
3. 调用 `estimate_polynomial_mvav` 产生多项式和模型自由估计。
4. 调用 `table1` 汇总研究、被试和试次数。
5. 依次生成 Figure 2、3A、3B/S7、4、S1、S2–S5、S6。
6. 最后调用 `linear_mixed_models` 输出推断统计。

注意：所有相对路径均假定 MATLAB 当前工作目录是 `code/`；如果从其他目录直接调用，若干 `../data`、`../results` 和 `model` 路径会失效。

### 4.2 `preprocess_create_master_table.m`：主数据表构建与清洗

输入：`../data/*.csv`。

输出：以分号分隔的 `../results/SD_ma_master_table.csv`。

核心逻辑：

- 读取所有研究 CSV，保留统一字段；缺失的 `cond`、`block`、`rt` 分别补 1、1、9。
- 根据文件顺序建立 `studynum`，根据实验×条件建立文本 `code` 和数值 `codenum`。
- 修复研究内部不连续的 `obs`，并建立跨研究全局 `obsid`。
- 在每个研究×实验×条件×被试层级独立清洗。
- 建立 model-free 三个分箱：iso 0–10°、mid 40–50°、ortho 80–90°。
- 先将 |error|>90°、IQR 异常值和 RT>10 秒试次置为 NaN；另保留 3SD 清洗版本用于比较。
- 用 1–6 阶正弦/余弦基函数拟合 `error ~ theta`，得到刺激特异性偏差残差 `error_ori_deb`。
- 再用相同谐波思想拟合 `error_ori_deb ~ delta`，得到同时移除序列依赖偏差的 `error_ori_deb_sd_deb`，主要供 model-free 控制分析使用。
- 生成 z-score 版本以及 model-free 的刺激特异性偏差、序列依赖偏差指标。

与论文对应：正文 Methods 的 Data preprocessing、Removal of outliers、Removal of stimulus-specific biases；补充材料 Figure S1–S5 的清洗和混淆分析。

### 4.3 `estimate_polynomial_mvav.m`：主要误差离散估计器

输入：`SD_ma_master_table.csv`。

输出：`sd_estimates.mat`，包含 `tbl_scatter`、`best_fit_all`、移动平均曲线、刺激类型和获胜多项式阶数。

核心逻辑：

- 主分析使用 `error_ori_deb`，即已去除刺激特异性偏差但保留序列依赖偏差的误差。
- 把负 Δ 对应误差翻转符号，实现论文 Figure 1C 所示 folding。
- 对每个 grouping、每个 |Δ| 计算误差均值（bias）、标准差（scatter）和试次数。
- 对 scatter 分别拟合二次、三次多项式，权重为该 |Δ| 试次数相对于最大试次数的比例。
- 依据 BIC 选择阶数；若二次模型的 BIC 不比最优模型差 2 以上，则优先二次模型。
- 在 0:90° 上预测，并提取第 1、46、91 个点，即 iso、mid、ortho。
- 若三处任何预测值非正或 NaN，则跳过该 grouping。
- 同时保存 11° 加权滑动平均的 bias/scatter 曲线，以及三分箱的 model-free scatter。

与论文对应：正文 Modelling the error scatter；Figure 3B、Figure 4；补充材料 Control analysis 和 Figure S6。

### 4.4 `table1.m`：研究级样本汇总

输入：主表 CSV。

输出：`results/tables/summary_studies.csv`。

按 `studynum` 汇总每项研究的名称、刺激类型、包含的数据集数、唯一被试数、总试次数和清洗后且 |Δ|≤90° 的试次数，最后追加总计行。理论上对应正文 Table 1 中的 22 studies、49 datasets、733 participants、619,848 trials 和 473,264 clean trials。

### 4.5 `figure2.m`：49 个数据集的偏差与总体离散程度

输入：主表 CSV 和 `sd_estimates.mat`。

输出：`main_bias_scatter.pdf/.fig`。

- 左图：每位被试在 |Δ|=1–45° 范围的折叠平均误差，表示 attractive serial-dependence bias。
- 右图：每位被试去除刺激和序列偏差后误差的总体标准差。
- 每个 dataset 用 violin+box/dots 表示，并以圆点大小编码 Hedges' g；末尾给出跨数据集的中位分布。

与正文 Figure 2 对应。该图主要描述“序列依赖普遍存在”和“不同数据集基线 scatter 差异很大”，不直接完成 superiority 的关键推断。

### 4.6 `figure3A.m`：规范模型预测

输入：`model/SD_ma_model_bayesian.m` 及随机模拟刺激。

输出：`main_model_predictions.pdf/.fig`。

分别模拟 cue-integration 公式和 Bayesian 模型，在 baseline scatter 5–20° 下画出：

- bias 随 |Δ| 的变化；
- 归一化 error scatter 随 |Δ| 的变化。

两类模型都预测：刺激越相似，iso scatter 越低；ortho 接近无整合基线。因此只要经验数据显示 iso≈ortho，就与这两类 superiority 预测不一致。

随机性注意：`datasample` 未固定随机种子，因此每次运行图线可能有轻微差异。

### 4.7 `figure3B_S7.m`：经验曲线、多项式拟合与刺激类型拆分

输入：`sd_estimates.mat`。

输出：`Figure3B.pdf/.fig` 和 `Figure3B_ori_vs_motion.pdf/.fig`。

第一幅图把全部 grouping 的 11° 加权移动平均 bias/scatter 与最佳多项式预测叠加，展示倒 U 形 scatter。第二幅图按 Orientation 与 Motion 拆分，同样画 bias、原始移动平均 scatter 和拟合 scatter，对应补充材料 Figure S7。

论文特别指出：三次以内的多项式在 motion 数据 iso 处略低估 scatter，可能夸大 iso–ortho 差异，但总体仍不支持 superiority。

### 4.8 `figure4.m`：关键三组比较及模型—数据对照

输入：主表、`sd_estimates.mat`、Bayesian 模型函数。

输出：`main_comparisons.pdf/.fig`。

分别计算 Iso–Mid、Iso–Ortho、Ortho–Mid 三组被试内差值。每个 dataset 显示差值分布和 Hedges' g；末尾同时展示 Bayesian、optimal integration 和经验数据的跨数据集分布。脚本还对各 dataset 中位差做单样本 t 检验并打印结果。

这张图是论文的直观核心：经验数据的 iso–ortho 接近 0，而两个参考模型均预测 iso scatter 更低。

### 4.9 `figureS1.m`：数据清洗步骤检查（当前版本不可直接运行）

设计意图：比较 raw、仅去异常值、再去刺激特异性偏差、再去序列依赖偏差四条标准化曲线；A 面板按 θ 展示 stimulus-specific bias，B 面板按 Δ 展示 serial-dependence bias。

与 Supplementary Figure S1 完全对应。但当前代码第 10 行把已读入的 `tbl` 覆盖为未定义的 `master`，随后使用 `thetaB`、`delta2`，而预处理输出主表使用的是 `theta`、`delta`。因此从 `main.m` 运行到此处会中断。合理修复方向是继续使用筛选后的 `tbl`/`tmp`，并把旧字段映射到当前字段；修复前需核实 `thetaB`、`delta2` 是否曾代表特殊的周期展开变量，不能仅机械改名。

### 4.10 `figureS2to5.m`：刺激特异性偏差混淆的系列验证

输入：主表 CSV。

输出：

- `SI_allDatasetsScatter.pdf/.fig`：Figure S2。
- `SI_confound_ with_oriBias.pdf/.fig`：Figure S3。
- `SI_confound_ without_oriBias.pdf/.fig`：Figure S4。
- `SI_oriBias_scatter_dataset.pdf/.fig`：Figure S5。

分三段：

1. S2：对全部 49 datasets 比较只去异常值与进一步去刺激特异性偏差后的 scatter–|Δ| 曲线，说明一些表面 superiority 在残差化后消失。
2. S3/S4：按 θ 上刺激特异性偏差效应量把方向分为 10 档；比较按 θ 和 Δ 计算的 bias/scatter，并分析刺激偏差、序列依赖峰值、superiority 三者的相关。在去除刺激偏差前，stimulus-specific bias 与 superiority 强正相关；去除后关系消失。
3. S5：在 49 datasets 层级检验平均 stimulus-specific bias 与 superiority 的关系，以及 iso–ortho 刺激偏差差异与 serial-dependence bias 的关系。

该文件解释了为什么论文坚持在主分析前移除 stimulus-specific bias，也是审稿往返中最重要的控制论证之一。

### 4.11 `figureS6.m`：多项式估计的模型自由验证

输入：`sd_estimates.mat`。

输出：`SI_polyBinCorrelations.pdf/.fig`。

在 iso、mid、ortho 三个水平分别比较：

- 多项式在 0/45/90° 的预测 scatter；
- 去除序列依赖偏差后，0–10/40–50/80–90° 分箱的直接标准差。

脚本计算 Pearson 相关并画回归线。补充材料报告三者均 r>0.95，支持多项式估计的可靠性。

### 4.12 `linear_mixed_models.m`：主要与控制推断统计

输入：`tbl_scatter`。

输出：`results/tables/LME.txt`。

主模型：

```text
ES ~ SI + (1+SI|obsid) + (1+SI|codenum) + (1+SI|codenum:obsid)
```

其中 `SI={iso,mid,ortho}`。脚本再把 iso 和 ortho 编为同一类、mid 为另一类，拟合降阶模型，比较 BIC，并按 `1/exp(ΔBIC/2)` 近似 Bayes factor。若降阶模型 BIC 更低且 BF 很大，说明“iso 与 ortho 可合并”比保留三水平更受支持。

之后以 `bin_scatter` 重复同一分析，作为 model-free 控制。嵌套函数还从随机效应方差和残差 MSE 计算 I²，评估被试与 dataset 层级的基线和斜率异质性。

与论文对应：主文 LMM 和模型比较；补充材料 Figure S6 后的控制 LMM，以及 Assessing heterogeneity in LMM results。

## 5. Peer Review File 对代码演化的解释

审稿文件显示，这项工作从早期更接近 study-level meta-analysis 的表述，转向了当前 trial-level mega-analysis 与多层 LMM。审稿人的关键质疑和当前代码中的回应包括：

- 为什么不直接使用 participant-level multilevel model：最终代码采用 `fitlme`，同时建模 `obsid`、`codenum` 和 `codenum:obsid`。
- 刺激特异性/基数偏差是否人为制造 scatter 结构：`figureS2to5.m` 系统展示去偏前后的混淆与消失过程。
- 多项式端点预测是否稳健：`figureS6.m` 用传统分箱与多项式估计进行高相关验证，`linear_mixed_models.m` 又对分箱结果重复 LMM。
- 研究间效应是否异质：`assess_categorical_heterogeneity` 用 I² 区分基线 scatter 的高异质性和 SI 相对效应的低异质性。
- iso 是否可被合理视作与 ortho 相同：完整模型与合并 iso/ortho 的降阶模型通过 BIC/BF 正式比较。

因此，Peer Review File 不只是背景材料，它解释了为何最终代码包含较多看似重复的补充控制。

## 6. 静态审阅发现的问题与风险

### 高优先级

1. `figureS1.m` 无法按当前主流程运行：未定义 `master`，且 `thetaB`、`delta2` 不在当前预处理输出字段中。它会使 `main.m` 在生成 S1 时终止，后续 S2–S6 和 LMM 也不会继续。
2. 所有主要脚本高度依赖 MATLAB 当前工作目录。`preprocess_create_master_table` 内部能找到自身目录，但先用相对路径 `cd('../data')`，仍不是相对 `currentDir` 构造绝对路径。建议所有路径基于 `fileparts(mfilename('fullpath'))`。
3. `estimate_polynomial_mvav.m` 假定 `grpstats(..., bin, ...)` 对每个 grouping 恰好返回 iso/mid/ortho 三行且顺序正确。若某被试缺少某一 bin，`tmp.bin_scatter = ...` 可能维度不匹配，或发生标签错配。应按 bin 值显式 join 到三行 `SI`。

### 中优先级

4. `preprocess_create_master_table.m` 只在 `results/` 不存在时创建 `figures/` 与 `tables/`。如果 `results/` 已存在而子目录缺失，后续写文件失败。
5. `estimate_polynomial_mvav.m` 中 `tmp.ntrials = length(counts)` 实际记录的是有效 |Δ| 水平数，不是 trial 数；字段名易误导。论文的 BIC 中 `n` 本来也指有效 |Δ| 数，但输出字段应命名为 `n_delta_levels`。
6. `figure3A.m` 和 `figure4.m` 使用随机模拟但没有 `rng(seed)`，难以做到图形逐点重现。
7. `linear_mixed_models.m` 在写 diary 前直接 `delete(LME.txt)`；文件不存在时通常只警告，但更稳妥的方式是先检查 `isfile`。函数计算了 polynomial LMM 的异质性，却未把 model-free LMM 的异质性结果保存/打印为同等结构。
8. 多处动态扩展数组/表（如 `tbl_scatter=[tbl_scatter;tmp]`）影响速度，也使异常 grouping 更难追踪。论文数据规模较大，建议预分配或使用 cell 后一次拼接。

### 解释与报告层面的注意事项

9. `figure4.m` 中跨 dataset 中位数的单样本 t 检验是绘图辅助统计，而论文主要推断来自 trial/grouping-level LMM；两者不应混为同一证据层级。
10. `figureS2to5.m` 的若干相关是在 10 个按效应量排序的 θ bins 上进行，不是独立被试层级样本；应按补充材料的描述解释为诊断性聚合分析。
11. `fitlme` 的最大随机效应结构可能出现收敛、奇异协方差或边界估计。脚本未显式记录收敛诊断、优化器设置或 warning；复跑时应把这些信息纳入日志。
12. BIC 转 Bayes factor 是近似换算，适合模型证据摘要，但不等同于对参数的完整 Bayesian 分层建模。

## 7. 建议的实际复现顺序

由于 `main.m` 当前会在 S1 中断，建议先分段运行：

1. 在 `code/` 目录启动 MATLAB R2023b 或兼容版本，确认 Statistics and Machine Learning Toolbox、Curve Fitting Toolbox 可用。
2. 运行 `preprocess_create_master_table`，核对主表是否为 22 studies、49 datasets、733 participants、619,848 raw trials、473,264 clean trials。
3. 运行 `estimate_polynomial_mvav`，核对约 1,000 个 grouping、主要为二次模型（论文为 953/1000）、剔除 3 个不合理拟合。
4. 运行 `table1` 并与论文 Table 1 逐行核对。
5. 暂时跳过 `figureS1`，运行其他 figure 脚本；或先根据旧版仓库确认 `thetaB/delta2` 的真实含义后修复。
6. 运行 `linear_mixed_models`，核对主分析 iso–mid 显著、iso–ortho 不显著，以及降阶模型 ΔBIC≈-67.84；再核对分箱控制 ΔBIC≈-50.26。
7. 检查 `LME.txt` 中的收敛警告、随机效应协方差和自由度，而不只核对最终 p 值。

## 8. 一句话理解每个文件

| 文件 | 一句话定位 |
|---|---|
| `main.m` | 整篇分析的串行总控入口。 |
| `preprocess_create_master_table.m` | 合并数据、重编码被试、清洗异常值并去除刺激特异性偏差。 |
| `estimate_polynomial_mvav.m` | 在每个 grouping 上拟合 scatter–|Δ| 多项式并提取 iso/mid/ortho。 |
| `table1.m` | 生成 22 项研究的样本量与试次数汇总。 |
| `figure2.m` | 展示 49 个数据集的序列依赖偏差和总体误差离散程度。 |
| `figure3A.m` | 展示 cue-integration 与 Bayesian 模型的 superiority 预测。 |
| `figure3B_S7.m` | 展示经验倒 U 曲线、多项式拟合及 orientation/motion 拆分。 |
| `figure4.m` | 直观比较 iso/mid/ortho 差值，并把数据与模型预测并列。 |
| `figureS1.m` | 检查四步清洗效果，但当前版本有未定义/过期变量。 |
| `figureS2to5.m` | 证明未去除刺激特异性偏差会制造伪 superiority effect。 |
| `figureS6.m` | 用传统分箱验证多项式 scatter 估计。 |
| `linear_mixed_models.m` | 用多层 LMM、BIC/BF 和 I²完成主推断与稳健性检验。 |
