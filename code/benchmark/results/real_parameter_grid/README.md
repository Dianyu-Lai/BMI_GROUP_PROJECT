# 真实验证集参数扫描

对 24 个 CSA/HSSP 真实验证 MSA，逐列 RVNE 和 SCAW-RVNE 各计算了 1,331 组 `(r, s1, s2)` 的 AUROC 和 AUPRC。每个 MSA 先独立计算两项指标，再对 24 个 MSA 等权平均。按 30% 缺口阈值筛选后，24 个 MSA 的参考列合计有 68 个已标注催化位点和 8,020 个未标注背景列。窗口半径、中心权重和分段惩罚仍为 3、0.5 和 1。数据来源和筛查方法见[原真实数据调参报告](../domain_retuning/README.md)。

原先按平均 AUROC 排名。将数值保留到 12 位小数后若并列，选与 published 参数 `(0.8, 0.8, 0.8)` 曼哈顿距离最近的一组，仍并列时按 `(r, s1, s2)` 顺序取第一组。本次复算核对了两种方法的全部 AUROC 分数和排名，与原网格一致。AUPRC 使用同样的并列规则。两项都是排序指标，真实验证集中仅有约 0.84% 的参考列带正标签，逐位点分类准确率容易被占多数的未注释列主导。

![AUROC 参数散点图](auroc_scatter.png)

![AUPRC 参数散点图](auprc_scatter.png)

每个点代表一个完整的参数三元组。三列横轴依次显示 `r`、`s1` 和 `s2`，同一参数取值的点在横向轻微错开。菱形为当前图所示指标的最高点，空心方块和虚线对应同一方法使用 published 参数时的分数。SCAW-RVNE 使用 published 参数的行是底层参数对照。

| 方法 | 候选 | `(r, s1, s2)` | AUROC | AUPRC |
| --- | --- | --- | ---: | ---: |
| RVNE | Published 参数 | (0.8, 0.8, 0.8) | 0.9129 | 0.2141 |
| RVNE | AUROC 最高 | (0.3, 0.9, 0.2) | **0.9204** | 0.2068 |
| RVNE | AUPRC 最高 | (0.2, 0.8, 0.6) | 0.9143 | **0.2781** |
| SCAW-RVNE | Published 参数对照 | (0.8, 0.8, 0.8) | 0.9128 | 0.2687 |
| SCAW-RVNE | AUROC 最高 | (0.3, 0.9, 0.3) | **0.9188** | 0.2271 |
| SCAW-RVNE | AUPRC 最高 | (0.5, 0.7, 0.7) | 0.9130 | **0.3080** |

从各自的最高 AUROC 改选最高 AUPRC，RVNE 的验证 AUROC 下降 0.0061，AUPRC 提升 0.0713。SCAW-RVNE 的 AUROC 下降 0.0058，AUPRC 提升 0.0809。实际取舍由用户决定，图表的数值均来自真实验证集。待参数确定后，可在原 Benchmark 2 上评估其迁移表现。

[完整参数与双指标排名](grid.tsv) · [验证数据和程序指纹](run.json)

从 `code/` 复现到新目录。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
python -m parameter_retuning.inspect_real_grid --output local_runs/real_parameter_grid
Rscript benchmark/plot_real_parameter_grid.R local_runs/real_parameter_grid
```
