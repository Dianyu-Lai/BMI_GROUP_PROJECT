# Benchmark 2 同源流程调参

两侧共用 M-CSA 催化位点标注、PDB/SIFTS 到 UniProt 的映射、Pfam full MSA 及参考域列过滤。按 UniProt 参考蛋白和 Pfam clan 拆分。P25006 是原 full-MSA 队列中唯一有两个结构域的参考，两个域一并用于调参，余下两条参考蛋白留作测试。拆分规则依据结构域数量和参考蛋白归属。表中位点数使用 30% 缺口阈值。

| 用途 | Pfam 家族 | UniProt | Pfam clan | 已标注催化位点 | 未标注参考列 |
| --- | --- | --- | --- | ---: | ---: |
| 调参 | PF00394、PF07732 | P25006 | CL0026 | 10 | 203 |
| 测试 | PF00450、PF02525 | P08819、P15559 | CL0028、CL0042 | 8 | 486 |

测试入口的 `--split` 模式只评分清单中的测试家族。PF01177 使用 seed MSA，继续作为单独的试点。原四家族结果是历史探索结果，拆分后的测试蛋白已在那些结果中出现过。此次只计算了调参侧的结果，保留参数选择供下一步测试。

## 网格结果

两种方法各自扫描同一套 1,331 组 `(r, s1, s2)`，AUROC 和 AUPRC 都先按 MSA 计算，再对两个域等权平均。两项指标在这个调参子集上选中了同一个组合 `(0, 1, 0.1)`。

| 方法 | `(r, s1, s2)` | AUROC | AUPRC |
| --- | --- | ---: | ---: |
| RVNE | (0.8, 0.8, 0.8) | 0.6025 | 0.1136 |
| RVNE | (0, 1, 0.1) | 0.7994 | 0.4050 |
| SCAW-RVNE | (0.8, 0.8, 0.8) | 0.5852 | 0.1592 |
| SCAW-RVNE | (0, 1, 0.1) | 0.8024 | 0.4060 |

提升主要来自 PF00394。例如，换用 `(0, 1, 0.1)` 后，RVNE 在 PF00394 的 AUROC 从 0.4956 提升到 0.9115，在 PF07732 则从 0.7095 降至 0.6873。两个校准域来自同一个参考蛋白，因此这组参数适合作为候选，其跨蛋白迁移表现仍待检验。

[AUROC 散点图](auroc_scatter.png) · [AUPRC 散点图](auprc_scatter.png) · [完整网格](grid.tsv) · [运行指纹](run.json) · [数据拆分](../../../data/real_world/mcsa_pfam/benchmark2_split.json)

## 复现

从 `code/` 运行，实验产物写入新目录。

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$split = 'data/real_world/mcsa_pfam/benchmark2_split.json'
$out = 'local_runs/pfam_parameter_grid'
python -m parameter_retuning.inspect_real_grid --pfam-split $split --output $out --workers 2
Rscript benchmark/plot_real_parameter_grid.R $out 'M-CSA/Pfam calibration domains (one reference protein)'
```

参数确定后，将所选 RVNE 参数写入设置文件的 `column_rvne`，SCAW-RVNE 参数写入 `rvne`。可沿用 [以前的冻结参数文件结构](../domain_retuning/real_parameters/parameters.json)，同时更新选参元数据。使用独立输出路径运行测试。

```powershell
python -m benchmark.real_world.replay_followup --split $split --parameters local_runs/selected_parameters.json --output local_runs/pfam_held_out
```
