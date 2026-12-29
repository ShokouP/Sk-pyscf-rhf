# DF-MP2 after RHF · 相关能模块

[Home](../README.md) · [中文](../README.zh-CN.md) · [Index](../INDEX.md) · [Method comparison](../PROTOCOL.md)

[workflow.py](../workflow.py) passes a converged canonical closed-shell RHF solution to [energy.py](energy.py). The reference and `canonical` arms use direct PySCF DF-MP2. The `old` and `full` arms use the same adaptive dispatcher. Its selected path may change after a rigid reorientation. The goal is the correlation energy and its two spin components.

| Source | Role |
|---|---|
| [energy.py](energy.py) | Read XYZ, dispatch the energy calculation and report the selected method |
| [sector.py](sector.py) | Direct PySCF reference, signed symmetry sectors, fitted factors and energy summation |
| [rotations.py](rotations.py) | Identify geometric matches, rotate spherical functions and construct representative three-center blocks |
| [frame.py](frame.py) | Recover a parity frame and check projection residuals |
| [hybrid.py](hybrid.py) | Combine geometric representatives with optional parity sectors |
| [kinetic.py](kinetic.py) | Screen projection effects with overlap and kinetic integrals |
| [packed.py](packed.py) · [fold.c](fold.c) | Sum opposite- and same-spin contributions over packed blocks without storing all amplitudes |

Use [build.py](../build.py) at the repository root to compile the two standard libraries. For an end-to-end example start with [point.py](../point.py). The [reproduction guide](../REPRODUCE.md) specifies the environment.

本目录是 RHF 收敛后的相关能步骤。主对照用相同的直接 MP2 夹住 RHF 改动，以区分两阶段对总耗时的影响。密度拟合只用于 MP2。项目自研部分的许可与依赖边界见[来源说明](../NOTICE.md)。
