# Benchmark 复现

默认的 `python3 reproduce.py` 会重新运行当前论文正文图 2 的**全部 15 个 BAFQMC/参考计算**，
处理新的测量数据，并绘制 `figures/benchmark_combined.pdf`。
请参阅 [RESOURCES.md](./benchmarks-paper-resources.md)，了解 11–20 小时的生产预算、
内存、临时存储以及续跑命令。可选的 `--mode plot` 可用已存储的小型数据集重新绘图。
来自 arXiv v1 的 7 个吸引 `U2 < 0` 算例已从当前论文移除，仅在显式传入 `--scope historical` 时用于历史溯源。

## 数据与参考约定

| 图/行 | 变化参数 | 固定参数 | 参考 |
|---|---|---|---|
| 正文图 2(a–d) | U = 0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2 | Delta = 0, mu = -3.5, beta = 4 | 粒子壳层 ED；U = 0 时的解析自由玻色子参考值 |
| 正文图 2(e–h) | Delta = 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3 | U = 1, mu = -5, beta = 4 | 稠密 ED，nmax = 3，ncut = 4 |
| 历史 arXiv v1 扫描（仅手动选取） | U2 = -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0 | U1 = 1, mu = -7, beta = 1 | U2 < 0 时的低密度有限占据窗口参考值 |

在求解器输入文件（`paramC_sets.txt`）和 ED JSON 记录中，论文的相互作用强度 `U` 对应 `U1 = U` 与 `U2 = 0`。
根据修订版论文的定理 1，正系数平方通道（`g_gamma > 0`，此处即 `U >= 0` 且 `U2 = 0`）是所有辅助场构型下玻色求迹收敛的充要条件。
当前论文的 15 个绘图点均满足 `mu < -3*t - abs(Delta)` 且 `U2 = 0`，同时满足定理 1（全局求迹收敛）与定理 2（在共同的反幺正 TRS `Theta = exp(-i*theta)*sigma_x*K` 保护下权重严格为正）。
相反，`U2 < 0` 违反定理 1（大辅助场下连续 HS 求迹发散），因此 7 个 `U2 < 0` 点已从当前论文中移除，仅作为历史档案保留。

`--scope main` 为默认选项，选取正文图 2 的 15 个点；`--scope historical` 选取 7 个历史 arXiv v1 的 `U2 < 0` 溯源点；`--scope all` 包含全部 22 个存档点。范围选择和求解器选择相互独立：

| 选择 | 点数 | 扫描 |
|---|---|---|
| `--scope main`（默认） | 15 | U 和 Delta（正文图 2） |
| `--scope main --model number_conserving` | 8 | U（图 2a–d） |
| `--scope main --model pairing` | 7 | Delta（图 2e–h） |
| `--scope historical` | 7 | 历史 arXiv v1 的 U2 |
| `--scope all` | 22 | 正文图 2 + 历史 U2 |

配对求解器写出实数配对项时系数为正，而手稿写作 `-Delta (b^+ c^+ + b c)`。
相位约定 `c_code = -c_paper` 在同一正扫描值下将两者联系起来。
密度、总物理能量和两个绘制的结构因子在该变换下不变。
求解器的反常配对振幅 `pair_equal` 以手稿算符表示时符号相反；
详见[配对约定](https://github.com/YinkaiYu/BAFQMC/blob/main/docs/solvers/pairing/physics.md)。

所有点的参数：t = 1，周期边界 3×3 三角晶格，Delta tau = 0.01，
100000 个测量 bin，1 个 MPI 进程。误差棒为 10 个连续分块（每块 10000 个 bin）的标准误差。
预热和稳定化设置、提议宽度以及精确初始种子均在各 `inputs/<case>/` 目录中。
配对求解器的 `seeds.txt` 包含每进程种子列表；论文使用其第一个条目，
而不是某个随机数流的多字状态。

四个测量文件为 `density_total`、`energy_density`、`sf_K` 和 `dw_K`。
结构因子文件存储实部和虚部。图像使用其实部，
并以 -E = -9e 的形式展示物理总能量，能量标准误差乘以 9。
能量中不含化学势项。复现过程中不设统计接受准则来移除数据点。

相互作用扫描中的 `U = 0` 参考值由解析自由玻色分布直接计算，不启动截断 ED；
其余正文参考值均从已跟踪的 ED 结果中读取。历史负 `U2` 溯源记录保留其原始六壳层低密度占据窗口参考（`low_density_cutoff_accepted`）。

## 目录结构

```text
data/index.json                  存档算例、参数、绘图值和元数据
data/observables.csv             紧凑型处理后均值、SEM 和 ED 值
data/block_means.csv             每个算例和可观测量的十个分块均值
data/<model>/manifest.json       可执行的论文计算方案
data/<model>/inputs/<case>/      精确的初始输入文件和 ED 参数
data/<model>/ed/<case>.json      紧凑型 ED 参考结果
data/<model>/raw/<case>.tar.gz   可选的本地原始链（Git 忽略）
analysis.py                      原始数据统计、参考值、表格、绘图调度
plot_manuscript.py               正文图 2（U/Delta 网格）及可选历史 U2 图
plot_number.py                   2×4 粒子数守恒布局辅助模块
plot_pairing.py                  1×4 配对布局辅助模块
plot_style.py                    共享图像样式
```

已跟踪的数据包约 250 kB。大型原始测量文件由 BAFQMC 生成，不进入 Git。
小型 ED JSON 文件包含参考期望值和截断元数据。存储的分块均值允许
在不传输完整蒙特卡洛链的情况下独立重建绘图均值和标准误差。
`--mode check` 无需生成图像即可检查有限记录、ED 参数以及均值和 SEM 的重建。
`--mode raw` 在可选的本地原始链存在时从中重建统计量。

默认输出（`--scope main`）为 `figures/benchmark_combined.pdf`（两行，面板 a–d 为 `U` 扫描，e–h 为 `Delta` 扫描），旁边附有 PNG 预览。
单独的求解器行写作 `figures/benchmark_combined_number_conserving.pdf` 或
`figures/benchmark_combined_pairing.pdf`，分别保留面板标签（a–d）或（e–h）。
显式选择 `--scope historical` 或 `--scope all` 时额外绘制 `figures/benchmark_historical_u2.pdf`（一行）。

生成的表格包含 `benchmark`、`section`、`figure`、`figure_row`、`panels`、`scan_parameter` 与 `solver_parameter`，
用于定位每个数据点并将论文符号（`U`、`Delta`）对应到求解器输入（`U1`、`Delta`）。
JSON 记录在 `manuscript` 字段下汇总这些内容。
算例 ID 保留原始输入标识（`U1`/`U2` 键）；`row` 标识存档 benchmark 家族，`figure_row` 标识当前图像排列。

## 重新运行计算

`--mode full`（默认）编译每个求解器，执行论文计算方案（默认 `--scope main`，15 个点），运行 ED，
对新测量结果进行分块，并从新结果生成 `figures/benchmark_combined.pdf`。已跟踪的处理后数据保留在 `data/` 中。
输出写入 `--output` 指定的目录，并包含与 ED 的数值差异。

新生成的蒙特卡洛轨迹可能因编译器和数值库而异；
仓库中的处理后数据可直接重建论文曲线。
PDF 元数据和字体库版本也可能改变 PDF 字节哈希，
即使绘图数据和布局完全相同。

独立阶段：`--mode dqmc` 和 `--mode ed` 写入 `output/runs/`。
两个阶段完成后，`--mode analyze` 对输出分块并绘制图像。
每个阶段以及 `--resume` 请使用相同的 `--scope` 和 `--model`。
各求解器的 `run_paper.py --help` 还提供算例选择或方案配置以及分析入口点。
创建新模型方案时不要覆盖已跟踪的输入文件；请将其复制到自己的配置目录中。
复现所需的源文件、计算方案输入、处理后数据和参考实现均包含在本仓库中。
生产计算直接从包含的输入文件生成新的原始测量数据。
