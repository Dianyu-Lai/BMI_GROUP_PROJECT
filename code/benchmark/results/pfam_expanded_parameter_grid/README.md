# 扩充后的真实调参扫描

在 8 个 M-CSA/Pfam full-MSA 家族中，4 个域、3 条参考蛋白进入调参网格，另外 4 个域、4 条参考蛋白留作测试。调参侧含 17 个可评分催化位点，测试侧有 20 个。两侧使用相同的标签、坐标映射和评分列筛选。 [数据说明](../../../data/real_world/mcsa_pfam/expanded_v2/README.md) · [逐家族覆盖](../../../data/real_world/mcsa_pfam/expanded_v2/cohort_coverage.tsv)

两种方法分别评分全部 1,331 个候选。AUROC 和 AUPRC 均为四个调参 MSA 的等权平均，已按参考蛋白和已知 clan 隔离两侧。SCAW 上下文设置沿用原值。候选分数均为扩充后的调参分数。

| 方法 | 候选 | `(r, s1, s2)` | AUROC | AUPRC |
| --- | --- | --- | ---: | ---: |
| RVNE | AUROC 最高 | (0.9, 0.8, 0.3) | **0.7726** | 0.2485 |
| RVNE | AUPRC 最高 | (0, 1, 0.1) | 0.6968 | **0.3694** |
| RVNE | 论文参数 | (0.8, 0.8, 0.8) | 0.7423 | 0.2305 |
| SCAW-RVNE | AUROC 最高 | (0.8, 0.8, 0.3) | **0.7827** | 0.3031 |
| SCAW-RVNE | AUPRC 最高 | (0, 1, 0.1) | 0.6993 | **0.4269** |
| SCAW-RVNE | 论文参数对照 | (0.8, 0.8, 0.8) | 0.7484 | 0.2808 |

原调参集上两个指标都选中 `(0, 1, 0.1)`，加入两条参考蛋白后，这组参数仍在两种方法的 AUPRC 排名中第一，在 AUROC 中分别排到第 1,300 和 1,309 名。扩充后依然只有 3 条参考蛋白参与选参。最终参数留待确定，本轮只扫描调参侧。

[AUROC 散点图](auroc_scatter.png) · [AUPRC 散点图](auprc_scatter.png) · [完整网格](grid.tsv) · [运行指纹](run.json)

## 复现

在 `code/` 下运行。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$cohort = 'data/real_world/mcsa_pfam/expanded_v2'
$split = "$cohort/benchmark2_split.json"
$out = 'local_runs/pfam_expanded_parameter_grid'
python -m parameter_retuning.inspect_real_grid --pfam-root $cohort --pfam-split $split --output $out --workers 4
Rscript benchmark/plot_real_parameter_grid.R $out 'M-CSA/Pfam calibration domains (three reference proteins)'
```

参数锁定后，用扩充版清单和显式冻结参数文件评估测试侧。

```powershell
python -m benchmark.real_world.replay_followup --data $cohort --split $split --parameters local_runs/selected_parameters.json --output local_runs/pfam_expanded_test
```
