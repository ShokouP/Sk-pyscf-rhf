# Sk-pyscf-rhf · 在 CPU 上加速 PySCF 闭壳层计算

[English](README.md) · **[完整目录索引](INDEX.md)** · [七例数据表](assets/benchmark.csv) · [结果与归属](RESULTS.md) · [数学推导](METHOD.md) · [版本下载](https://github.com/ShokouP/Sk-pyscf-rhf/releases) · [CC BY 4.0](NOTICE.md)

**为什么同样是苯，挪动一个氢，加速比会从 10.04 倍降到 1.56 倍？**

理想苯中，很多位置能通过旋转或反射彼此对应。程序用这些关系把 692,076 个独立壳层四元组压缩到 61,000 次积分调用。把一个氢移开后，程序无法再利用整分子的这组对称性，积分调用恢复为 692,076 次。此时仍能提速的一项原因是，程序在自洽迭代开始前就把库仑项和交换项合并成一张表，后面每轮用新密度查询同一张表。

[![同一台机器、一个 CPU 线程，七个有效输入的整程中位时间合计从 10.386 秒降至 2.985 秒。只替换 RHF 时加速 3.13 倍。](assets/benchmark.svg)](RESULTS.md)

## 目录导航

| 想做什么 | 入口 |
|---|---|
| 从分子坐标求能量 | [安装与运行](REPRODUCE.md) · [命令行入口](point.py) · [几何输入](series.json) |
| 核对实测 | [图表与列名](assets/README.md) · [原始数据索引](results/README.md) · [数值核验](VALIDATION.md) |
| 对比同类优化 | [CPU、对称性、GPU、积分近似分别能到什么水平](COMPARISONS.md) |
| 读实现 | [RHF 流程](workflow.py) · [四中心内核](quartets.c) · [MP2 代码索引](post/README.md) |
| 查边界 | [排除记录](TIMING-HISTORY.md) · [历史版本](editions/README.md) · [实验分支与证明编号](INDEX.md) |

## 先看与你的计算最接近的对照

| 要比较的步骤 | 参考用时 | 更新后用时 | 加速 |
|---|---:|---:|---:|
| 从坐标到 RHF + DF-MP2 总能 | 10.3857 秒 | 2.9845 秒 | **3.48×** |
| 固定 PySCF 的直接 DF-MP2 实现，只改 RHF，仍计整程 | 10.3857 秒 | 3.3175 秒 | **3.13×** |
| 已使用本项目早期 MP2 选择器，只替换 RHF，仍计整程 | 10.0614 秒 | 2.9845 秒 | **3.37×** |
| 单看 RHF 分段，含分子与算子准备 | 9.7380 秒 | 2.6877 秒 | **3.62×** |

以上为七个输入各自计时中位数的总和。每例八轮同机配对，硬件为 Intel Core Ultra 9 275HX，固定逻辑 CPU 4，单线程、双精度。RHF 保留四中心积分，只有 MP2 使用密度拟合。十个构型的数值核验中，五项能量分量的最大绝对差为 $2.28\times10^{-11}$ Hartree。三种乙烷构象有计时轮次与其他作业重叠，整组排除。七个有效输入包含三个苯相关构型，不能直接外推到一般分子。

## 复现苯与偏移氢的差别

使用独立的 CPython 3.12 环境，确认平台可安装相应 PySCF 版本。将 Zig 加入 PATH，或用 `CC` 指定兼容 GCC 或 Clang 的 C 编译器。环境约束见[构建指南](REPRODUCE.md)。

```sh
git clone https://github.com/ShokouP/Sk-pyscf-rhf.git
cd Sk-pyscf-rhf
python -m pip install --prefer-binary -r requirements.txt
python -B build.py
python -B point.py --example benzene --check
python -B point.py --example distorted_benzene --check
```

查输出的 `independent_check.ok` 判断与 PySCF 的数值对照是否通过。`--check` 另做原坐标核验，测速应使用[配对计时脚本](REPRODUCE.md#repeat-the-comparisons)。仅查看已存记录可直接打开[七行 CSV](assets/benchmark.csv)和[原始 JSON](results/main.json)。

| 需求 | 命令 |
|---|---|
| 只求 RHF | `python -B point.py --example water --rhf-only --check` |
| 自备闭壳层 XYZ，坐标单位为 Å | `python -B point.py --xyz molecule.xyz --basis cc-pvdz --check` |
| 固定 PySCF 的直接 MP2 步骤 | `python -B point.py --example benzene --method canonical --check` |

## 贡献与边界

张量算术几何提供了比较候选群的投影代价。对于本轮嵌套候选群，最大群也最小化这个代价。七个有效输入中，评分选出的符号子群都具有候选中的最大阶。**没有可单独归给评分的实测加速比。** [R5–R6](METHOD.md)给出假设和证明。

当前面向小型、实数、闭壳层且有正轨道能隙的分子。低对称性下，存表量最坏仍随基函数数目四次方增长。[局部匹配](FRAGMENTS.md)、[直接生成小表](FUSED.md)、[固定原子扫描](PREFIX.md)仍为实验路径，均未计入上表。完整的核验范围见[精度记录](VALIDATION.md)和[计时排除记录](TIMING-HISTORY.md)。

欢迎通过 [Issues](https://github.com/ShokouP/Sk-pyscf-rhf/issues/new) 分享可公开复现的结果。请注明算例、基组、CPU、线程数、软件版本、精度差异和配对耗时，避免附上私有分子数据。
