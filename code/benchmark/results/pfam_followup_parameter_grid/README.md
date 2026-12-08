# 扩充后的 Benchmark 2 调参与测试

加入 PF08240 调参和 PF00171 测试。调参集有 5 个家族、4 个参考蛋白和 22 个正例列。独立测试集有 5 个家族、5 个参考蛋白和 24 个正例列。两侧采取相同的标注、坐标验证和缺口过滤。指标以家族 MSA 等权平均，PR 指标使用 average precision，未标注列作为背景。见[数据说明](../../../data/real_world/mcsa_pfam/expanded_v3/README.md)。

分别给 RVNE 和 SCAW-RVNE 扫描 1,331 组 `(r, s1, s2)`。测试前按调参集平均 AUPRC 冻结主分析参数，并另行冻结按平均 AUROC 选出的对照参数。SCAW 的上下文惩罚系数固定为 1。下表使用 30% 缺口阈值。

| 方法 | 调参目标 | `(r, s1, s2)` | 调参 AUROC | 调参 AUPRC | 测试 AUROC | 测试 AUPRC |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Published RVNE | 论文参数 | (0.8, 0.8, 0.8) | 0.7407 | 0.2137 | **0.8319** | **0.3293** |
| RVNE | AUPRC 主分析 | (0.5, 1.0, 0.3) | 0.7547 | 0.3768 | 0.7872 | 0.2132 |
| SCAW-RVNE | AUPRC 主分析 | (0.8, 1.0, 0.3) | 0.7576 | 0.4086 | 0.7340 | 0.1459 |
| RVNE | AUROC 对照 | (1.0, 0.9, 0.2) | 0.7837 | 0.2914 | 0.8192 | 0.2476 |
| SCAW-RVNE | AUROC 对照 | (0.9, 0.9, 0.3) | 0.7870 | 0.3113 | 0.7766 | 0.2216 |

加入 PF08240 后，两个方法按 AUPRC 选出的最优组合都从原调参集的 `(0, 1, 0.1)` 改变。扩大后的测试中，论文参数的 RVNE 仍有最高的平均 AUROC 和 AUPRC。AUPRC 调参版 RVNE 相对论文参数的测试 AUPRC 差值为 −0.1161，按参考蛋白配对自助采样的 95% 区间为 [−0.3151, 0.0696]。5 个独立参考蛋白仍使估计区间较宽。30% 和 50% 两个缺口阈值下，论文参数在表中两种调参对照的 RVNE 上均保持较高的平均 AUPRC。

[AUPRC 散点图](auprc_scatter.png) · [AUROC 散点图](auroc_scatter.png) · [全网格](grid.tsv) · [扫描记录](run.json)

[主分析参数](parameters_by_auprc.json) · [主分析测试汇总](test_by_auprc/method_summary.tsv) · [主分析逐家族](test_by_auprc/metrics_by_family.tsv)

[对照参数](parameters_by_auroc.json) · [对照测试汇总](test_by_auroc/method_summary.tsv) · [对照逐家族](test_by_auroc/metrics_by_family.tsv)

## 复现

从 `code/` 运行，使用一个新的输出目录。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$cohort = 'data/real_world/mcsa_pfam/expanded_v3'
$split = "$cohort/benchmark2_split.json"
$out = 'local_runs/pfam_followup_parameter_grid'
python -m parameter_retuning.inspect_real_grid --pfam-root $cohort --pfam-split $split --output $out --workers 4 --freeze-by auprc --freeze-by auroc
python -m benchmark.real_world.replay_followup --data $cohort --split $split --parameters "$out/parameters_by_auprc.json" --output "$out/test_by_auprc"
python -m benchmark.real_world.replay_followup --data $cohort --split $split --parameters "$out/parameters_by_auroc.json" --output "$out/test_by_auroc"
Rscript benchmark/plot_real_parameter_grid.R $out 'M-CSA/Pfam calibration MSAs (four reference proteins)'
```
