# 按数据域独立调参并重跑 Benchmark 1 和 2

两种方法分别从同一组 1,331 个 `(r, s1, s2)` 候选中选择平均每 MSA AUROC 最高的参数。逐列 RVNE 按最终逐列分数选参，SCAW-RVNE 按最终上下文分数选参。SCAW 的窗口半径为 3，中心权重为 0.5，分段惩罚系数为 1。A–D 消融版本共用 SCAW-RVNE 选出的参数。`column_shared` 和 `rvne_shared` 是使用同一套底层参数的逐列对照。并列时按 12 位小数比较 AUROC，再选与 published setting 曼哈顿距离最近的候选。

| 调参数据 | 有效 MSA | RVNE 参数 | 验证 AUROC | SCAW-RVNE 参数 | 验证 AUROC |
| --- | ---: | --- | ---: | --- | ---: |
| 独立模拟 INDELible MSA | 18/24 | (0.1, 0.7, 0.5) | 0.9364 | (0.1, 0.5, 0.4) | 0.9786 |
| CSA 催化位点与 HSSP MSA | 24/24 | (0.3, 0.9, 0.2) | 0.9204 | (0.3, 0.9, 0.3) | 0.9188 |

模拟调参使用已有种子组 201–203。6 个 MSA 在 30% 缺口过滤后只有一类标签，因此 AUROC 由其余 18 个计算。Benchmark 1 的 96 个 MSA 只负责为各子实验和方法拟合 Youden J 分类阈值，192 个测试 MSA 用于最终评分。Benchmark 2 使用打分排序，计算评价指标时只比较过滤后的参考列。真实表格以 30% 缺口阈值为主，明细同时提供 50% 的重跑结果。

真实调参使用 Capra 和 Singh 公开的 CSA/HSSP 催化位点子集。按固定种子从作者的 95% 聚类取样，每个聚类和 PDB 最多一个参考，参考序列保留在 MSA 首行。从原 Benchmark 2 提取四条参考蛋白和五个 Pfam 区段作比较，排除同 PDB 聚类、与 full-MSA 共享序列标识符的候选，以及与测试参考或已选参考有接近匹配的候选。序列筛查使用局部比对，排除身份一致率至少 40%，且覆盖至少 70% 查询序列或配对至少 100 个残基的匹配。24 个选中 MSA 有 68 个合格催化位点和 8,020 个未注释参考列。旧档案的 MSA 来自 HSSP，测试 MSA 来自 Pfam。筛查覆盖可见标识符和参考序列，尚缺完整的 Pfam clan 注释，远缘同源关系仍有不确定性。后续若扩大真实验证集，可用 M-CSA 手工注释配合同样的 Pfam full-MSA 构建流程，并按 clan 和参考蛋白预留盲测。 [论文](https://doi.org/10.1093/bioinformatics/btm270) · [公开数据](https://compbio.cs.princeton.edu/conservation/) · [M-CSA 手工注释说明](https://www.ebi.ac.uk/thornton-srv/m-csa/download/)

## Benchmark 1 主实验

表格按 12 个测试家族等权平均，每个家族有两次重复。两套参数均重跑了主实验 24 个、短基序 72 个、缺口 72 个和突变率 24 个测试 MSA。

| 方法 | 参数来源 | AUROC | AUPRC | Spearman |
| --- | --- | ---: | ---: | ---: |
| Published RVNE | 原论文设置 | 0.9010 | 0.8532 | 0.7598 |
| RVNE | 模拟 | 0.9334 | 0.9027 | 0.8077 |
| RVNE | 真实 | 0.8853 | 0.8197 | 0.7305 |
| SCAW-RVNE | 模拟 | 0.9848 | 0.9816 | 0.8925 |
| SCAW-RVNE | 真实 | 0.9639 | 0.9431 | 0.8650 |

模拟调参的完整 SCAW-RVNE 比独立调参的逐列 RVNE 高 0.0790 AUPRC。在共享底层参数的消融中，均匀窗口 A 的 AUPRC 为 0.9929，完整 D 为 0.9816。全体子实验、阈值、配对区间与逐重复结果见对应目录。 [模拟参数结果](synthetic_on_benchmark1/summary.tsv) · [真实参数结果](real_on_benchmark1/summary.tsv)

## Benchmark 2 的四个原 full-MSA 家族

四个 Pfam MSA 对应三个独立参考蛋白，在主过滤阈值下保留 18 个注释催化位点和 689 个未注释背景列。表格对四个 MSA 等权，未注释背景列可能包含未发现的功能位点。

| 方法 | 参数来源 | AUROC | AUPRC | Top 10% 召回 |
| --- | --- | ---: | ---: | ---: |
| Published RVNE | 原论文设置 | 0.7169 | 0.2566 | 44.0% |
| RVNE | 历史流程，沿用模拟 SCAW 参数 | 0.6944 | 0.2031 | 36.9% |
| RVNE | 模拟 | 0.6975 | 0.2069 | 36.9% |
| RVNE | 真实 | 0.7058 | 0.2059 | 40.5% |
| SCAW-RVNE | 模拟 | 0.6337 | 0.2076 | 27.1% |
| SCAW-RVNE | 真实 | 0.6523 | 0.2140 | 27.1% |

- 拆开选参后，模拟调参的逐列 RVNE 在真实测试上的 AUPRC 从 0.2031 增至 0.2069。与原论文参数的剩余差距主要来自 PF00450，该家族的 AUPRC 从 0.7552 降至 0.5208，其余三个家族都有小幅提升。
- 将选参域从模拟换到真实，逐列 RVNE 的测试 AUROC 和 Top 10% 召回有所回升，AUPRC 从 0.2069 变为 0.2059。四个家族中，PF00394 的 AUROC 从 0.5162 升到 0.6637，PF02525 从 0.5899 降到 0.4444。
- SCAW-RVNE 的测试 AUPRC 从 0.2076 升到 0.2140，Top 10% 召回为 27.1%。用真实调参的同一套底层参数对照，逐列对照的 AUROC、AUPRC 和 Top 10% 召回为 0.7073、0.2123 和 40.5%。平滑后 AUPRC 微升，另外两项下降。这里只有三个参考蛋白分块，按蛋白分块 bootstrap 的 95% 区间覆盖两种选参域的 AUROC 和 AUPRC 差值 0。
- 网格按验证 AUROC 优化。真实验证上的逐列 RVNE 平均 AUROC 从 published 参数的 0.9129 提升到 0.9204，SCAW-RVNE 从 0.9128 提升到 0.9188。测试泛化、稀疏催化位点的前排排序以及 SCAW 上下文的效果是三个不同问题。如果最终目标是提高优先筛选命中率，应在独立真实验证集上预先指定 AUPRC 或 Top 10% 召回作下一轮选择标准。

[模拟参数逐家族结果](synthetic_on_benchmark2/verified_followup/metrics_by_family.tsv) · [真实参数逐家族结果](real_on_benchmark2/verified_followup/metrics_by_family.tsv) · [真实参数配对比较](real_on_benchmark2/verified_followup/pairwise_comparison.tsv)

## PF01177 seed MSA 试点

30% 阈值下有 5 个催化位点和 185 个背景列。结果单列，避免与采用 full MSA 的家族混合平均。

| 方法 | 参数来源 | AUROC | AUPRC | Top 10% 召回 |
| --- | --- | ---: | ---: | ---: |
| Published RVNE | 原论文设置 | 0.8724 | 0.4160 | 60% |
| RVNE | 模拟 | 0.8476 | 0.2895 | 40% |
| RVNE | 真实 | 0.8627 | 0.3867 | 40% |
| SCAW-RVNE | 模拟 | 0.8335 | 0.2224 | 40% |
| SCAW-RVNE | 真实 | 0.8822 | 0.2771 | 60% |

[模拟参数试点结果](synthetic_on_benchmark2/pilot_pf01177/pilot_metrics_by_method.tsv) · [真实参数试点结果](real_on_benchmark2/pilot_pf01177/pilot_metrics_by_method.tsv)

## 复现

两个测试重跑读取了原 Benchmark 1 的同一清单和输入指纹。Benchmark 2 的逐家族覆盖表、映射坐标和 Published RVNE 分数与归档基准一致。参数、验证集 SHA-256 和完整网格在 [模拟参数](synthetic_parameters/parameters.json) 与 [真实参数](real_parameters/parameters.json) 的同级目录。运行命令见 [调参 README](../../../parameter_retuning/README.md)。
