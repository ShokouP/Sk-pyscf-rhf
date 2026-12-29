# What do other RHF accelerations measure? · 同类优化实测

[Home](README.md) · [中文](README.zh-CN.md) · [Index](INDEX.md) · [Our measurements](RESULTS.md)

**Complete CPU RHF runs show factors of a few in the examples below. Individual Fock builds can show much larger ratios.** No comparison found in this search matches the same seven geometries, single CPU thread, four-center RHF, direct DF-MP2 control and numerical acceptance tests together. The comparisons are context, not a ranking.

2026-12-29 · 只读文献调查。下列数值来自论文和手册。倍数取原作者报告值或表中两列时间相除，未在本机运行任何外部软件进行比较。表中各行的分母、硬件和计时范围不同。

## 1. From molecular input to a converged RHF solution · CPU 完整自洽

[ForSCF v2, Tables 1–2 and 5–6](https://arxiv.org/pdf/2611.36062v2#page=35) is a preprint. Its CPU experiments used one AMD Ryzen Threadripper PRO 7975WX node. Both PySCF 2.14.0 and the CPU ForSCF code used 64 OpenMP threads. Each SCF iteration rebuilt the Fock matrix. The eight rows of Table 5 were selected by the largest system native NWChem finished in each series. The ratio of the PySCF and ForSCF CPU times spans **2.33–9.07×**.

| Table 5 example | Basis | PySCF CPU | ForSCF CPU | Ratio |
|---|---|---:|---:|---:|
| 100 waters | cc-pVDZ | 540 s | 232 s | 2.33× |
| 140 waters | 6-31G* | 750 s | 204 s | 3.68× |
| 50-residue polyglycine | 6-31G* | 2786 s | 307 s | 9.07× |

A closer control keeps the NWChem solver and replaces its Fock build. [Table 6](https://arxiv.org/pdf/2611.36062v2#page=37) reports **3.2–8.3×** for the CPU versions. The parallel layout also changed from 64 MPI ranks to one rank and 64 OpenMP threads. The [convergence and screening settings](https://arxiv.org/pdf/2611.36062v2#page=23) differ from this repository. For example, the PySCF energy parameter was $10^{-6}$ Hartree and screening was calibrated against a separate fixed-density target of $10^{-5}$ Hartree per build. These times stop at SCF convergence.

**如何读。** 我们七例 RHF 分段为 3.62 倍，与这些多线程大体系算例同属数倍量级。两边的体系规模、硬件和精度条件不同。这组论文数据未计入 MP2，不能直接评价我们的整程 3.48 倍。

## 2. Same molecule, different clocks · 苯的三个计时范围

| Work | What was timed | Observed ratio |
|---|---|---|
| [MolSym, `IV.C, Table III](https://www.osti.gov/pages/servlets/purl/2401642#page=13) · [DOI](https://doi.org/10.1063/5.0216738) | Benzene, cc-pVDZ. Average Fock construction in the authors' Python/NumPy implementation, from no symmetry to D₂h or D₆h. | **30.9×** or **91.9×** |
| [GANSU, `9.5, Table 8](https://www.mdpi.com/2673-4117/7/5/205#sec9dot5-eng-07-00205) | Benzene, 120 basis functions, stored integrals. SCF plus MP2. PySCF CPU 5.00 s, GPU4PySCF 3.19 s, GANSU 0.25 s. | **20.0×** vs CPU PySCF, **12.76×** vs GPU4PySCF |
| [This repository](RESULTS.md) | Benzene, 114 spherical cc-pVDZ functions. One CPU thread. Setup, four-center RHF and DF-MP2. Native 2.122 s, new RHF with direct MP2 0.333 s, full 0.211 s. | **6.37×** with direct MP2 fixed, **10.04×** with both changes |

MolSym excludes the atomic-to-symmetry-orbital integral transformation. The paper warns that including this step could reverse the speedup in its demonstrator. GANSU reports a single NVIDIA H200 against a dual Xeon Platinum 8592+ host with 128 cores in [`9.1](https://www.mdpi.com/2673-4117/7/5/205). Its Table 8 gives the basis count, so we do not assign the 102-function benzene setup in its SCF table to the 120-function MP2 row. A matching five-component MP2 accuracy check is unavailable there.

**如何读。** 91.9 倍只覆盖每轮的一步。20 倍覆盖 SCF 和 MP2，但更换了设备与积分处理路线。即使两个程序都标注“苯”，也不能把 0.211 秒和 0.25 秒直接拿来判定 CPU 与 GPU 谁快。

## 3. Reuse and approximation · 复用存储与改变计算模型

- [LMU, Zipse group, first table](https://zipse.cup.uni-muenchen.de/teaching/computational-chemistry-1/topics/performance-in-hartree-fock-calculations/). On acetonitrile at HF/6-311+G(d,p), direct SCF took 14.3 s, disk storage 6.5 s and in-core storage 5.3 s. The in-core gain is 2.70× over direct and 1.23× over disk on this historical Pentium 4 example. Our PySCF baseline already stores the four-center integrals in memory.
- [GAMESS manual, Direct SCF example](https://www.lct.jussieu.fr/pagesperso/reinh/labo/manuals/gamess/REFS.DOC.pdf#page=14). In a 13-cycle RHF case on a DECstation 3100, changing an ordinary integral file to a P supermatrix reduced SCF CPU time from 1472 to 1289 s. Whole-job wall time increased from 3200 to 3468 s. Disk I/O and initial preparation matter.
- [ORCA 6.1 manual, `2.8.6, Table 2.43](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/RI.html#speed-comparison-of-rijcosx-and-ri-jk). For eight glycines with def2-TZVPP, full SCF took 82,774 s for the default route, 16,586 s with RI-JK and 8,558 s with RIJCOSX. That gives **4.99×** and **9.67×** after changing the integral approximation. With def2-SVP, RI-JK instead took 3431 s versus 3317 s. The table does not give a matching thread count or componentwise error budget.

**如何读。** 预存积分、合并交换项、对称性、换近似和换硬件能获得的收益部分重叠。把这些倍率相乘没有依据。想分离本项目中几何评分的净作用，仍需在相同候选集合和硬件上比较评分选群与按阶选群。这个配对对照没有完成。

## Scope · 调查范围

This was a targeted search for measured CPU SCF, symmetry, stored-integral, RI and GPU comparisons. The intervals above describe specific published examples. They do not bound the best possible algorithm. See [the protocol](PROTOCOL.md), [validation](VALIDATION.md) and [exclusions](TIMING-HISTORY.md) for the local evidence.
