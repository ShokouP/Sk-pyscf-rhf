# Benchmark figure and table · 图表与数据

[Home](../README.md) · [中文](../README.zh-CN.md) · [Index](../INDEX.md) · [Full report](../RESULTS.md)

[![Seven single-point speedups ranging from 1.15× to 10.04×](benchmark.svg)](benchmark.svg)

- [benchmark.svg](benchmark.svg) is the vector chart. Bar length is proportional to native wall time divided by full wall time. Each bar starts at zero. A value above one means the full arm was faster.
- [benchmark.csv](benchmark.csv) is the seven-row timing summary. It comes from the completed rounds in [main.json](../results/main.json), with the [documented exclusions](../TIMING-HISTORY.md). Downloadable files are also available with the [release](https://github.com/ShokouP/Sk-pyscf-rhf/releases).

| CSV field | Meaning |
|---|---|
| `input`, `basis` | Key in [series.json](../series.json) and the spherical orbital basis |
| `paired_rounds`, `full_wins` | Number of matched rounds and count with lower `full` wall time than `native` |
| `native_rhf_ms`, `full_rhf_ms` | Median RHF stage including molecular setup, in milliseconds |
| `native_total_ms`, `canonical_total_ms` | End-to-end medians with direct PySCF MP2, using original and new RHF respectively |
| `old_total_ms`, `full_total_ms` | End-to-end medians with the adaptive correlation dispatcher, using original and new RHF respectively |
| `native_over_full` | Ratio of the two total-time medians |
| `paired_low`, `paired_high` | Minimum and maximum ratios within matched rounds |

七例整体加速比为原生整程列求和后除以完整方案整程列之和。每个输入有八轮，水和甲烷每个位置取三次独立调用的中位数。图表用于展示这些输入的观察值。请保留单线程、指定算例和同一精度条件，引用时见[出处与许可](../NOTICE.md)。
