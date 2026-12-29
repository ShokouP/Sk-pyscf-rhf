# Sk-pyscf-rhf

[CC BY 4.0](LICENSE) · [Attribution and data](NOTICE.md) · [Reproduce](REPRODUCE.md) · [Comparison protocol](PROTOCOL.md) · [Derivation in Chinese](METHOD.md)

**Conventional four-center RHF with a reusable two-electron operator.** For a fixed molecule, each SCF update needs $J(D)-K(D)/2$. This research implementation combines the three index pairings into a symmetric matrix once. During SCF, one packed matrix–vector product and small symmetry transformations recover the two-electron potential. Canonical density-fitted MP2 is available as a second stage. RHF uses the original four-center integrals.

## Measured on one CPU core

All [ten molecular checks](VALIDATION.md) passed against ordinary four-center PySCF on the original coordinates. The largest absolute discrepancy in RHF, MP2, either spin component or their combined energy was $2.28\times10^{-11}$ Hartree. The full rotation and compact implementations matched the hand counts. Use `--check` for independent validation of an input.

On an Intel Core Ultra 9 275HX, logical CPU 4, one thread, the sum of ten whole-calculation medians fell from **21.456 s to 4.570 s**. Replacing only the RHF stage and keeping the direct PySCF correlation step gave 5.063 s. The full route was faster in all 80 paired slots. The workload includes related geometries and does not represent the distribution of arbitrary molecular jobs.

| Input | Native RHF, ms | Reduced RHF, ms | Native total, ms | Full total, ms | Overall ratio |
|---|---:|---:|---:|---:|---:|
| Water, DZ | 32.99 | 28.44 | 36.22 | 31.62 | 1.15× |
| Benzene, DZ | 1,959.44 | 177.98 | 2,121.72 | 211.39 | 10.04× |
| Reoriented benzene, DZ | 2,014.97 | 221.79 | 2,179.89 | 265.86 | 8.20× |
| Displaced H on benzene, DZ | 3,138.07 | 1,957.61 | 3,303.74 | 2,115.56 | 1.56× |
| Ethane 30°, TZ | 3,364.38 | 649.80 | 3,490.71 | 710.59 | 4.91× |

[All 448 timed calls](results/main.json) include molecule setup, SCF and post-HF work. A separate interrupted block was retained and excluded. The comparison resumed on the same CPU with a fresh warm-up. DZ and TZ mean cc-pVDZ and cc-pVTZ. The RI auxiliary set is used in MP2 only. Run `python -B audit.py --csv` for the complete comparison.

## Quick start

Use CPython 3.12 with a compatible PySCF wheel, and put Zig on PATH or set `CC` to a GCC/Clang-compatible compiler. No GPU is required.

```sh
python -m pip install --prefer-binary -r requirements.txt
python -B build.py
python -B point.py --example water --check
python -B point.py --example benzene --rhf-only --check
python -B point.py --xyz molecule.xyz --basis cc-pvdz --check
```

The last command reads your own single-frame XYZ in Å. Energies are in Hartree. `--method native` runs ordinary PySCF RHF and direct DF-MP2. `--method canonical` replaces the RHF build only. `--method full` includes the adaptive post-RHF implementation. A failed independent check exits with status 2.

## What is being tested?

1. Store signed orbits of symmetric density entries. Fold Coulomb and exchange coefficients directly into their packed operator while evaluating representatives of shell quartets.
2. Reduce the integral list further when additional point-group operations mix spherical harmonics. Apply those rotations to two-index matrices before and after the packed multiply. The full four-index array is never rotated.
3. Use the planar spectral functional from [Arithmetic tensor geometry, Theorem 1.1](https://mathcommunity.github.io/oai-math-revised/papers/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=2) to evaluate a network resource for the ordered density projector. The cost is for a specified placement of four indices. It is not a prediction of runtime. For nested candidate groups the largest admitted group is already optimal for this score. A plain group-order control separates this issue from the numerical algorithm.
4. Compare against the same pinned CPU, double precision, geometries, bases and convergence settings. Test both molecular energies and differences of frozen-fragment energies for five [S66 complexes](https://doi.org/10.1021/ct2002946).

The method assumes a conventional real closed-shell solution. It can lose time on small inputs. A low-symmetry packed map still requires quartic storage in the worst case. Symmetry residuals, fallback and memory limits matter. No experimental or complete-basis accuracy claim is made. Earlier approaches to symmetry, representative integral lists and PK matrices are credited in [METHOD.md](METHOD.md).

## Work and storage predictions

[A shell-query bound](SHELL-BOUND.md) characterizes the minimum number of whole shell blocks that a universal exact builder must read when it knows only the group, permutation symmetries and positive semidefiniteness. Gaussian recurrences, approximations and extra physical information fall outside this model.

[Hand counts](COUNTS.md) give 692,076 permutationally unique shell quartets for benzene/cc-pVDZ, 176,492 under the signed subgroup and 61,000 under the full group. The invariant symmetric density dimension drops from 1,074 to 392. An experimental `--method compact` arm changes the stored operator by a sparse congruence and targets a final matrix size of 616,224 bytes in this example. These counts are conditional on the accepted group and are separate from runtime measurements. See [R9 and R10](METHOD.md) for the storage construction and a trace-based estimate of the effect of projection at a fixed density.

## 中文入口

同一台 CPU 固定单核，十个输入各计一次的全程中位数之和从 21.456 秒降至 4.570 秒，快 4.70 倍。仅替换 RHF、保留原生相关能步骤时为 5.063 秒。双 ζ 苯全程快 10.04 倍，偏移一颗氢后快 1.56 倍。结果只覆盖所列构型和基组。详见[原始计时](results/main.json)与[原坐标核验](VALIDATION.md)。

本项目在常规四中心 RHF 自洽阶段复用同一张库仑与交换合并表，另可计算 DF-MP2 相关能。每次从输入坐标重新建表。点群只能在几何、基组和密度都兼容时使用。公开的[数学推导](METHOD.md)区分了精确算术的等价式、投影张量的几何代价和实际运行时间。请用[复算命令](REPRODUCE.md)在自己的机器上比较。原创成果采用 [CC BY 4.0](NOTICE.md)。
