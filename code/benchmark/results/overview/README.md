# BMI3 Benchmark 流程与结果

## 流程

```mermaid
flowchart TD
    T["调参集 · 24 个模拟 MSA"] --> G["网格搜索 · 1,331 组参数"]
    G --> F["冻结 RVNE 参数 (0.1, 0.5, 0.4)"]
    S["INDELible · 逐列模拟真值"] --> V["6 个校准家族 · 锁定分类阈值"]
    F --> V
    S --> X["Benchmark 1 · 12 个测试家族"]
    V --> X
    P["M-CSA 功能注释 · Pfam MSA"] --> M["PDB/SIFTS 与 UniProt · 坐标核验"]
    M --> Y["Benchmark 2 · 催化位点排序"]
    F --> Y
    X --> A["家族宏平均 · 配对比较 · 消融"]
    Y --> B["家族宏平均 · 参考蛋白分块"]
```

调参使用 SCAW 输出在模拟验证集上的平均 AUROC，其中 18 个 MSA 同时含两类可评估列。冻结参数在调参实验自己的留出集上达到平均 AUROC 0.9793。Benchmark 1 使用独立的一组种子，包含 96 个阈值校准 MSA 和 192 个测试 MSA。家族在两个集合之间完全分开，每个条件每家族两个重复。Youden J 阈值只用于 Benchmark 1 的分类指标。Benchmark 2 用冻结参数在真实 MSA 上做排序评估。两个 benchmark 的 AUPRC 分别基于模拟真值和实验注释，背景定义与正例比例各异。 [调参流程](../../../parameter_retuning/README.md) · [Benchmark 1 方法](../../README.md#family-paired-scaw-benchmark) · [Benchmark 2 方法](../../real_world/README.md)

## Benchmark 1 · 合成真值与消融

![Benchmark 1 的主实验、配对消融、短基序和插缺结果](benchmark1_synthetic.png)

| 主实验方法 | AUPRC | Spearman |
| --- | ---: | ---: |
| Published RVNE | 0.8532 | 0.7598 |
| Retuned RVNE | 0.9025 | 0.8064 |
| A · 均匀窗口 | **0.9929** | **0.9087** |
| B · 分段截断窗口 | 0.9914 | 0.9057 |
| C · 中心加权 | 0.9836 | 0.8952 |
| D · 完整 SCAW-RVNE | 0.9816 | 0.8925 |

- **主要收益来自上下文平滑。** 完整 SCAW-RVNE 相对重调参逐列 RVNE 的 AUPRC 增加 0.0791，家族 bootstrap 95% 区间为 [0.0628, 0.0965]。12 个测试家族的配对差值均为正。均匀窗口 A 在主实验上得分更高，完整方法 D 的 AUPRC 比 A 低 0.0112，95% 区间为 [−0.0145, −0.0079]。
- **完整方法的优势集中在短基序定位。** 3 残基基序的 IoU 从均匀窗口 A 的 0.258 提高到 D 的 0.690，配对增量 0.432。5 和 8 残基基序的 IoU 也有改善。3 残基基序上，D 的召回率为 0.806，重调参逐列 RVNE 为 0.889，说明区段重叠精度提高时仍会漏掉部分真值位点。
- **插缺和速率实验延续了平滑带来的排序增益。** 平均 MSA 缺口比例从 1.4% 升至 25.3% 时，D 的 AUPRC 从 0.952 降至 0.907，可评分列比例从 98.5% 降至 72.5%。D 在高缺口条件下仍高于逐列 RVNE 的 0.772，均匀窗口 A 为 0.932。三档突变率实验中，D 的速率 Spearman 为 0.911，逐列 RVNE 为 0.795，A 为 0.934。 [完整指标](../scaw_expansion_v1/summary.tsv) · [配对差值与区间](../scaw_expansion_v1/paired_summary.tsv) · [突变率区分图](../scaw_expansion_v1/mutation_rates.svg)

## Benchmark 2 · 真实催化位点排序

![Benchmark 2 的方法排名、参考蛋白分块区间和逐家族结果](benchmark2_real.png)

4 个 full-MSA 家族对应 3 个参考蛋白。主分析用 30% 列缺口阈值，包含 18 个实验标注催化位点和 689 个未标注背景列。PF01177 是 seed MSA，按单家族展示在图 D。图 A、B、C 的虚线分别表示家族平均正例比例、AUROC 0.5 和随机排序的 Top 10% 期望召回率。分块区间保留同一参考蛋白上的两个 Pfam 域。

| 方法 | AUROC | AUPRC | Top 10% 召回率 |
| --- | ---: | ---: | ---: |
| Published RVNE | 0.717 | **0.257** | **44.0%** |
| Retuned RVNE | 0.694 | 0.203 | 36.9% |
| SCAW-RVNE | 0.634 | 0.208 | 27.1% |
| KL divergence | **0.721** | 0.222 | **44.0%** |

- **合成数据的增益在这批真实家族上没有普遍出现。** 相对重调参逐列 RVNE，SCAW-RVNE 的宏平均 AUPRC 只增加 0.0045，95% 参考蛋白分块区间跨过 0。其 AUROC 和 Top 10% 召回率点估计均较低。家族间差异明显，PF07732 的 AUPRC 从 0.216 升至 0.263，PF02525 从 0.054 降至 0.025。
- **放宽缺口阈值会改变参与评估的列。** 50% 阈值下加入 1 个已标注位点和 105 个背景列，SCAW-RVNE 的 Top 10% 召回率从 27.1% 升至 32.1%。两档阈值的结果各自对应自己的可评分列集合。当前样本仅有 3 个参考蛋白，图中的区间和排名用于描述这批家族。 [11 种方法汇总](../real_world_v1/verified_followup/method_summary.tsv) · [两档覆盖率](../real_world_v1/verified_followup/family_coverage.tsv) · [PF01177 试点](../real_world_v1/README.md)

## 复现

在 `code/` 下运行 `Rscript benchmark/plot_benchmark_overview.R`。两张图直接从现有结果表生成。新检出的仓库如果缺少 `scaw_expansion_v1` 表格，可用 [合成 benchmark 命令](../../README.md#family-paired-scaw-benchmark) 生成。历史 `scaw_revision` 使用另一套参数和数据配置，项目保留其 [原始报告](../scaw_revision/README.md)。
