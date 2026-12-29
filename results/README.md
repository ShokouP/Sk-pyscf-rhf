# Measurement archive · 数据索引

[Home](../README.md) · [中文](../README.zh-CN.md) · [Index](../INDEX.md) · [Seven-case CSV](../assets/benchmark.csv)

| Record | Contents | How to use it |
|---|---|---|
| [validation.json](validation.json) | Ten molecular checks and operator controls | Numerical evidence. See [thresholds and errors](../VALIDATION.md). Warm-up and validation times are excluded. |
| [main.json](main.json) | Four methods on ten inputs, 448 original timed calls | Use the first seven inputs for timing. They contain 352 calls in 56 paired rounds. See [the final comparison](../RESULTS.md). |
| [s66.json](s66.json) | First five frozen-monomer comparisons | Excluded from timing claims. This file is the output. [The input](../s66.json) is one directory higher. |

**Do not pool every record.** Unrelated work overlapped 20 rounds on the ethane inputs. All three ethane timing cases and the original S66 timings were excluded. Interrupted blocks are kept separately for provenance. See the [time history](../TIMING-HISTORY.md) and [source editions](../editions/README.md).

For the main archive, select a geometry under `cases`, then use `rounds` → `rows` → `method`. The fields `wall`, `hf_time` and `post_time` are in seconds. Energy fields are in Hartree. The separate `warm` and `interrupted` records are outside the comparison. [audit.py](../audit.py) reads these records from the repository root.

主计时只采用 `water`、`methane`、`square`、`ethylene`、`benzene`、`rotated_benzene` 和 `distorted_benzene`。十例精度记录仍有效。乙烷三例和五组 S66 的原始计时均保留，不能用于宣传加速比。
