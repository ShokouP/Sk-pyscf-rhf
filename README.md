# Sk-pyscf-rhf

[中文首页](README.zh-CN.md) · **[Repository index](INDEX.md)** · [Results](RESULTS.md) · [Benchmark CSV](assets/benchmark.csv) · [Reproduce](REPRODUCE.md) · [Releases](https://github.com/ShokouP/Sk-pyscf-rhf/releases) · [CC BY 4.0](NOTICE.md)

**Accelerate restricted Hartree–Fock (RHF) in PySCF on a CPU.** Build a packed Coulomb–exchange operator once per molecule and reuse it at every SCF iteration. The RHF stage keeps the conventional four-center integrals. Optionally continue to canonical density-fitted MP2.

[![Seven single-point inputs on one CPU thread. Total time by summed medians fell from 10.386 to 2.985 seconds. Changing only RHF gave a 3.13-fold speedup.](assets/benchmark.svg)](RESULTS.md)

**Why does moving one hydrogen matter?** On benzene/cc-pVDZ, symmetry reduced the 692,076 distinct shell quartets to 61,000 integral calls. The end-to-end speedup was **10.04×**. Displacing one H left all 692,076 calls and a **1.56×** speedup. Both results include molecular setup, every SCF iteration and DF-MP2.

Across seven eligible inputs, the sum of median times improved by **3.48×**. Keeping the direct PySCF MP2 implementation fixed gave **3.13×**. Three inputs are related benzene geometries. This sample cannot predict performance on an arbitrary molecule. [See the attribution and exclusions](RESULTS.md).

## Find your way

| Goal | Where to start |
|---|---|
| Try the solver | [Quick start](#try-the-two-geometries) · [Installation and XYZ inputs](REPRODUCE.md) |
| Check the numbers | [Figure and CSV](assets/README.md) · [Raw data](results/README.md) · [Numerical validation](VALIDATION.md) |
| Compare published speedups | [CPU RHF, symmetry, GPU and integral approximations](COMPARISONS.md) |
| Read the code | [RHF workflow](workflow.py) · [Four-center kernel](quartets.c) · [DF-MP2 modules](post/README.md) |
| Understand the limits | [Mathematics](METHOD.md) · [Timing exclusions](TIMING-HISTORY.md) · [Archived sources](editions/README.md) |

The [complete file index](INDEX.md) separates the main workflow from experimental extensions.

## Try the two geometries

Use a separate CPython 3.12 environment with a compatible PySCF wheel. Put Zig on PATH or set `CC` to a GCC/Clang-compatible compiler. The [build guide](REPRODUCE.md) lists the C interface assumptions.

```sh
git clone https://github.com/ShokouP/Sk-pyscf-rhf.git
cd Sk-pyscf-rhf
python -m pip install --prefer-binary -r requirements.txt
python -B build.py
python -B point.py --example benzene --check
python -B point.py --example distorted_benzene --check
```

Read `independent_check.ok` for the result of the native four-center reference check on the input axes. The check includes extra validation work. Use the [paired benchmark driver](REPRODUCE.md#repeat-the-comparisons) to measure speed.

| Goal | Command |
|---|---|
| Inspect the archived results with the Python standard library | `python -B audit.py --csv` |
| Compute just RHF on a small molecule | `python -B point.py --example water --rhf-only --check` |
| Keep the direct PySCF MP2 step | `python -B point.py --example benzene --method canonical --check` |
| Try your own closed-shell XYZ in Å | `python -B point.py --xyz molecule.xyz --basis cc-pvdz --check` |

If you measure a different result, [share a reproducible case](https://github.com/ShokouP/Sk-pyscf-rhf/issues/new) with the example name, basis, CPU, thread count, versions, method, energy errors and paired times. Use public geometries only.

## Benchmark and accuracy

All [ten molecular checks](VALIDATION.md) passed against PySCF on the original coordinates. The largest absolute discrepancy across RHF, correlation, opposite spin, same spin and total energy was $2.28\times10^{-11}$ Hartree, below the per-component target of $10^{-10}$ Hartree. The comparison uses the same finite basis and electronic structure model.

**Seven inputs qualify for timing.** The Intel Core Ultra 9 275HX was pinned to logical CPU 4 with one numerical thread. The table covers 352 calls across four methods and 56 matched rounds. Unrelated GPU activity overlapped 20 rounds on three ethane cases. All three cases and the separate S66 timings are excluded. The earlier ten-case 4.70× estimate is withdrawn. [Protocol](PROTOCOL.md) · [Timing history](TIMING-HISTORY.md) · [Raw records](results/main.json)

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

## What is being tested?

1. Store signed orbits of symmetric density entries. Fold Coulomb and exchange coefficients directly into their packed operator while evaluating representatives of shell quartets.
2. Reduce the integral list further when additional point-group operations mix spherical harmonics. Apply those rotations to two-index matrices before and after the packed multiply. The full four-index array is never rotated.
3. Use the planar spectral functional from [Arithmetic tensor geometry, Theorem 1.1](https://mathcommunity.github.io/oai-math-revised/papers/Arithmetic-tensor-geometry-December-11-2026/paper.pdf#page=2) to evaluate a network resource for the ordered density projector. The cost is for a specified placement of four indices. It is not a prediction of runtime. For nested candidate groups the largest admitted group is already optimal for this score. On all seven inputs the selected signed subgroup had the largest candidate order. The separate timing comparison with group-order selection was incomplete.
4. Compare against the same pinned CPU, double precision, geometries, bases and convergence settings. The separate five [S66 complexes](https://doi.org/10.1021/ct2002946) have no qualifying timing result.

The method assumes a conventional real closed-shell solution. It can lose time on small inputs. A low-symmetry packed map still requires quartic storage in the worst case. Symmetry residuals, fallback and memory limits matter. No experimental or complete-basis accuracy claim is made. Earlier approaches to symmetry, representative integral lists and PK matrices are credited in [METHOD.md](METHOD.md).

## Work and storage predictions

**Experimental extensions.** The three extensions below have separate validation and timing protocols. Their numerical and timing campaigns were incomplete when work stopped. The seven-case measurements above use none of them. See the [timing history](TIMING-HISTORY.md) for excluded data.

[Partial shell reuse](FRAGMENTS.md) searches for congruent quartets even when the molecular density lacks symmetry. It retains every symmetric density coordinate and the original nuclear potential. The [selection](fragment.py) and [separate count](count_certificate.py) use two combinatorial formulas.

[A shell-query bound](SHELL-BOUND.md) characterizes the minimum number of whole shell blocks that a universal exact builder must read when it knows only the group, permutation symmetries and positive semidefiniteness. Gaussian recurrences, approximations and extra physical information fall outside this model.

The proposed [one-pass compact builder](FUSED.md) applies a sparse change of coordinates to every emitted term. This removes the intermediate packed table during construction. It can increase work per integral. The three-arm comparison and all-coefficient checks are specified separately.

A separate [fixed-centre scan](PREFIX.md) uses an exact contiguous block of unchanged coefficients across multiple geometries. It recomputes the nuclear potential, all orbitals and the correlation energy at every point. The protocol includes a control giving ordinary PySCF the same retained raw integrals. Its batch timings are kept separate from single-point measurements.

[Hand counts](COUNTS.md) give 692,076 permutationally unique shell quartets for benzene/cc-pVDZ, 176,492 under the signed subgroup and 61,000 under the full group. The invariant symmetric density dimension drops from 1,074 to 392. An experimental `--method compact` arm changes the stored operator by a sparse congruence and targets a final matrix size of 616,224 bytes in this example. These counts are conditional on the accepted group and are separate from runtime measurements. See [R9 and R10](METHOD.md) for the storage construction and a trace-based estimate of the effect of projection at a fixed density.

## Data and attribution

Use [the seven-row CSV](assets/benchmark.csv) for a compact comparison. The timing columns are case medians in milliseconds. `native_over_full` is their ratio, `paired_low` and `paired_high` are the minimum and maximum ratios within matched rounds, and `full_wins` counts faster matched slots. The [full results](RESULTS.md) give the aggregation rule and unverified claims. The [notice](NOTICE.md) covers original work, third-party data and attribution.
