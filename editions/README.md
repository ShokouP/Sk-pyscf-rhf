# Archived sources · 历史版本索引

[Home](../README.md) · [中文](../README.zh-CN.md) · [Index](../INDEX.md) · [Timing history](../TIMING-HISTORY.md)

These copies identify the measurement code used for the [archived records](../results/README.md) before the host-occupancy guard was tightened. Each folder name is the SHA-256 digest of that source after normalizing line endings. The root [audit reader](../audit.py) can resolve historical source references through this directory.

| Archived source | Contents | Current source |
|---|---|---|
| [shared.py · 59e78f36f01d](59e78f36f01d0b93986440630d98d499dab73efaed3eb699daf88ab06ca7860a/shared.py) | Resource checks and recording | [shared.py](../shared.py) |
| [bench.py · d5f0f03c24d9](d5f0f03c24d9127d8621b9b0ffc8cf405cd84bff14d2d2c86567b74ba9a22266/bench.py) | Balanced single-point timing | [bench.py](../bench.py) |
| [interactions.py · 5862b712a05a](5862b712a05a7334b502bf7a348c1c6fb1e1f5fe8744947cb0c97bd971adbfdb/interactions.py) | Frozen-monomer protocol | [interactions.py](../interactions.py) |

历史文件用于定位原数据所对应的版本。当前运行说明统一见[仓库根目录的复算指南](../REPRODUCE.md)。保留旧版本不会改变已排除的时间记录。
