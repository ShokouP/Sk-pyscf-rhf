# Sk-pyscf-rhf

[CC BY 4.0](LICENSE) · [Attribution and data](NOTICE.md) · [Reproduce](REPRODUCE.md) · [Comparison protocol](PROTOCOL.md) · [Derivation in Chinese](METHOD.md)

**[Final results and attribution · 本轮结果与贡献归属](RESULTS.md)** — Seven eligible cases took **10.3857 s → 2.9845 s (3.48×)** by the sum of per-case medians. With the direct PySCF MP2 implementation held fixed, the end-to-end ratio was **3.13×**. The geometric score has no separately established timing gain.

**Conventional four-center RHF with a reusable two-electron operator.** For a fixed molecule, each SCF update needs $J(D)-K(D)/2$. This research implementation combines the three index pairings into a symmetric matrix once. During SCF, one packed matrix–vector product and small symmetry transformations recover the two-electron potential. Canonical density-fitted MP2 is available as a second stage. RHF uses the original four-center integrals.

## Measured on one CPU core

All [ten molecular checks](VALIDATION.md) passed against ordinary four-center PySCF on the original coordinates. The largest absolute discrepancy in RHF, MP2, either spin component or their combined energy was $2.28\times10^{-11}$ Hartree. The full rotation and compact implementations matched the hand counts. Use `--check` for independent validation of an input.

**Timing qualification.** An unrelated GPU process started at 06:48:13 UTC during the last three cases in the first panel. The original guard missed this launcher. Twenty paired slots overlapped that process. The initial ten-case 4.70× aggregate has been withdrawn. The seven earlier cases and the independent energy validation predate this overlap. No replacement measurements were completed before the study stopped.

The following measurements completed before that process started. They used an Intel Core Ultra 9 275HX, logical CPU 4, one thread. The workload includes related geometries and does not represent the distribution of arbitrary molecular jobs.

All times in milliseconds. RHF columns are the SCF portions of the native and full arms, including setup. The next four columns are **total** times. Native and New RHF + direct use the same PySCF correlation step. Old and Full use the project's adaptive correlation dispatcher, whose choice can change after reorientation. The ratio divides Native by Full.

| Input | Native RHF | Reduced RHF | Native | New RHF + direct | Old | Full | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| Water, DZ | 32.993 | 28.439 | 36.216 | 31.485 | 36.293 | 31.617 | 1.145× |
| Methane, DZ | 44.244 | 31.502 | 48.768 | 36.157 | 48.988 | 35.998 | 1.355× |
| Flat C4H8 ring, DZ | 1215.245 | 104.097 | 1299.636 | 181.478 | 1245.071 | 135.904 | 9.563× |
| Ethylene, TZ | 1333.009 | 166.315 | 1395.692 | 217.154 | 1376.017 | 188.187 | 7.417× |
| Benzene, DZ | 1959.440 | 177.980 | 2121.723 | 333.234 | 1997.350 | 211.386 | 10.037× |
| Reoriented benzene, DZ | 2014.974 | 221.785 | 2179.888 | 374.390 | 2062.507 | 265.859 | 8.199× |
| Displaced H on benzene, DZ | 3138.066 | 1957.610 | 3303.737 | 2143.570 | 3295.187 | 2115.563 | 1.562× |

For benzene the median fell from 2121.723 to 333.234 ms with the direct post-HF step held fixed. Allowing the adaptive correlation step brought it to 211.386 ms. The RHF change therefore accounts for most of this example's time saving. The displaced-H input shows the limit of whole-molecule symmetry. All 692,076 shell quartets are evaluated there, compared with 61,000 in the ideal geometry. These are distinct numerical inputs. Even the native reference takes longer in the displaced geometry.

[All 448 initial timed calls](results/main.json) include molecule setup, SCF and post-HF work. The affected records are ethane00 zero-based rounds 4–7 and all rounds of ethane30 and ethane60. A separate interrupted block was retained and excluded. The comparison resumed on the same CPU with a fresh warm-up. DZ and TZ mean cc-pVDZ and cc-pVTZ. The RI auxiliary set is used in MP2 only. Run `python -B audit.py --csv` for recorded values, including the qualified rows.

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

**Experimental extensions.** The three extensions below have separate validation and timing protocols. Their numerical and timing campaigns were incomplete when work stopped. The seven-case measurements above use none of them. See the [timing history](TIMING-HISTORY.md) for excluded data.

[Partial shell reuse](FRAGMENTS.md) searches for congruent quartets even when the molecular density lacks symmetry. It retains every symmetric density coordinate and the original nuclear potential. The [selection](fragment.py) and [separate count](count_certificate.py) use two combinatorial formulas.

[A shell-query bound](SHELL-BOUND.md) characterizes the minimum number of whole shell blocks that a universal exact builder must read when it knows only the group, permutation symmetries and positive semidefiniteness. Gaussian recurrences, approximations and extra physical information fall outside this model.

The proposed [one-pass compact builder](FUSED.md) applies a sparse change of coordinates to every emitted term. This removes the intermediate packed table during construction. It can increase work per integral. The three-arm comparison and all-coefficient checks are specified separately.

A separate [fixed-centre scan](PREFIX.md) uses an exact contiguous block of unchanged coefficients across multiple geometries. It recomputes the nuclear potential, all orbitals and the correlation energy at every point. The protocol includes a control giving ordinary PySCF the same retained raw integrals. Its batch timings are kept separate from single-point measurements.

[Hand counts](COUNTS.md) give 692,076 permutationally unique shell quartets for benzene/cc-pVDZ, 176,492 under the signed subgroup and 61,000 under the full group. The invariant symmetric density dimension drops from 1,074 to 392. An experimental `--method compact` arm changes the stored operator by a sparse congruence and targets a final matrix size of 616,224 bytes in this example. These counts are conditional on the accepted group and are separate from runtime measurements. See [R9 and R10](METHOD.md) for the storage construction and a trace-based estimate of the effect of projection at a fixed density.

## 中文入口

七个有效输入按各例中位数求和，整程用时从 10.3857 秒降至 2.9845 秒，加速 **3.48 倍**。固定 PySCF 的直接 MP2 步骤，只换 RHF，整程加速 **3.13 倍**。理想苯加速 10.04 倍，偏移一颗氢后加速 1.56 倍。张量算术几何评分的独立净收益尚未量化。另一个 GPU 作业与三种乙烷构象的 20 个配对轮次重叠，原十例合计 4.70 倍已撤出。本轮已停止，详见[结果与贡献归属](RESULTS.md)、[原始计时](results/main.json)与[原坐标核验](VALIDATION.md)。

本项目在常规四中心 RHF 自洽阶段复用同一张库仑与交换合并表，另可计算 DF-MP2 相关能。每次从输入坐标重新建表。点群只能在几何、基组和密度都兼容时使用。公开的[数学推导](METHOD.md)区分了精确算术的等价式、投影张量的几何代价和实际运行时间。请用[复算命令](REPRODUCE.md)在自己的机器上比较。原创成果采用 [CC BY 4.0](NOTICE.md)。
