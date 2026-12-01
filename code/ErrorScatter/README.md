# Trial A error scatter

输入为项目的 results/tables/SD_ma_master_table_BA_261108.csv。两张图均使用 errorA_ori_deb_sd_deb（单位为度），即现有 BA 预处理去除了以初始 Gabor 方向拟合的方向偏差，以及以 delta4 拟合的平均序列依赖偏差后的 Trial A 误差。该指标沿用 Ozkirli Fig. 2 的整体残差 SD 口径。本分析按旋转 cue 划分条件，没有做按角距离的 error folding。

整体 SD 直接在每位被试的全部有效 Trial A 残差上计算。条件 SD 在同一位被试的 −30°、0°、+30° 条件内分别计算。使用样本标准差（分母 n−1）。CSV 同时记录每个 SD 对应的有效试次数；不足两条时记为 NaN。

在 MATLAB 中打开本文件夹并运行 analyze_error_scatter，即可重新输出 CSV 和两张 PNG。随附的图和 CSV 使用 Python 按相同计算规则生成。
