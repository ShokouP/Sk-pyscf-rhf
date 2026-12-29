# Repository guide · 目录索引

[English overview](README.md) · [中文首页](README.zh-CN.md) · [Results · 研究结果](RESULTS.md) · [Releases · 版本](https://github.com/ShokouP/Sk-pyscf-rhf/releases)

## Start with a question · 按用途查找

| I want to… | Open first | Then inspect |
|---|---|---|
| See all seven timings · 看整程加速 | [CSV](assets/benchmark.csv) | [Timing archive](results/main.json) · [Exclusions](TIMING-HISTORY.md) |
| Compare other published results · 看同类优化 | [COMPARISONS.md](COMPARISONS.md) | [Our limits and measurement boundaries](RESULTS.md) |
| Understand numerical agreement · 核对精度 | [Ten cases](VALIDATION.md) | [Raw checks](results/validation.json) · [Validation code](validate.py) |
| Compute a molecule · 从坐标求能量 | [Build and run](REPRODUCE.md) | [CLI](point.py) · [Example geometries](series.json) |
| Separate RHF and MP2 · 分清节时来源 | [Four-arm protocol](PROTOCOL.md) | [Attribution](RESULTS.md) · [Post-HF code](post/README.md) |
| Follow the mathematics · 看张量算术几何 | [R1–R10](METHOD.md) | [Hand counts](COUNTS.md) · [Query bound](SHELL-BOUND.md) |
| Reuse a figure or dataset · 引用图表与数据 | [Chart and table](assets/README.md) | [Credit and provenance](NOTICE.md) · [License](LICENSE) |

## Directory map · 文件夹入口

| Path | Contents | 状态与用途 |
|---|---|---|
| [`assets/`](assets/README.md) | Shareable chart and seven-row table | 主结果可视化与可下载数据 |
| [`results/`](results/README.md) | Original timing and numerical records | 区分有效计时、核验与排除数据 |
| [`post/`](post/README.md) | Canonical, closed-shell DF-MP2 | 自研相关能例程与 PySCF 直接法入口 |
| [`editions/`](editions/README.md) | Historical files keyed by their source digests | 对齐历史记录版本，复现时从仓库根目录进入 |

The root contains the RHF solver, documentation, example inputs and measurement drivers. The generated `work/` and `post/work/` directories hold local binaries or temporary files and are excluded from the repository.

## Main calculation · 单点计算

Follow [`point.py`](point.py) → [`workflow.py`](workflow.py) → [`engine.py`](engine.py) → [`quartets.c`](quartets.c). The optional correlation stage starts at [`post/energy.py`](post/energy.py).

| File | Responsibility | 中文说明 |
|---|---|---|
| [requirements.txt](requirements.txt) · [build.py](build.py) | Pinned Python dependencies and two main C libraries | 安装环境，构建积分与 MP2 例程 |
| [point.py](point.py) | XYZ, examples, RHF-only mode, native checks | 分子单点命令行入口 |
| [workflow.py](workflow.py) | Molecule, SCF, frame selection, fallback and energy checks | 串联完整流程 |
| [channels.py](channels.py) | Signed symmetries, character scores, pair coordinates | 选群、计分、密度坐标 |
| [dense.py](dense.py) | Extra rotations, full group and cosets | 一般旋转及完整群检验 |
| [engine.py](engine.py) | Packed potential operator, projection guards, libcint interface | 自洽阶段复用合并算子 |
| [quartets.c](quartets.c) | Representative shell quartets and Coulomb–exchange coefficients | 直接构建三角存储表 |
| [compact.py](compact.py) | Two-stage change of density coordinates | 已有数值核验，缺独立性能结论 |
| [series.json](series.json) | Illustrative geometries with optional symmetry labels | 主算例与故障回退算例 |
| [s66.json](s66.json) | Five dimer geometries and monomer splits | S66 **输入**。输出位于 [results/s66.json](results/s66.json) |

## Measurement and records · 实测与复算

| File | Purpose |
|---|---|
| [shared.py](shared.py) | Resource guard, source versions and recording · 占用检查、环境与记录 |
| [validate.py](validate.py) | Fock, gradient, energy and matrix checks · 核验程序 |
| [bench.py](bench.py) | Balanced single-point timings · 主计时与消融对照 |
| [interactions.py](interactions.py) | Dimer minus two frozen monomers · 独立相互作用能对照 |
| [audit.py](audit.py) | Standard-library reader for the archived JSON · 读取记录，区分排除状态 |
| [tables.py](tables.py) | Renderer for a complete campaign. Its default inputs include uncompleted panels. For this release use [RESULTS.md](RESULTS.md) or the [CSV](assets/benchmark.csv) · 默认需要尚未产出的全套记录 |

## Extensions · 实验分支

These paths do not contribute to the seven reported timings. Their validation and timing protocols were incomplete at close. [build_fragment.py](build_fragment.py) builds the relevant optional C library after the main build.

| Question | Mathematics | Implementation | Extra checks and driver |
|---|---|---|---|
| Can a molecule with broken symmetry still reuse a subset of quartets? · 局部匹配 | [R12–R14](FRAGMENTS.md) | [fragment.py](fragment.py) · [fragment.c](fragment.c) | [count_certificate.py](count_certificate.py) · [fragment_measure.py](fragment_measure.py) |
| Can the compact table be assembled directly? · 一次生成小表 | [R15](FUSED.md) | [fused.py](fused.py) · [fused.c](fused.c) | [fused_measure.py](fused_measure.py) |
| What stays unchanged in a constrained scan? · 固定原子扫描 | [R16–R17](PREFIX.md) | [prefix.py](prefix.py) · [prefix.c](prefix.c) | [prefix_measure.py](prefix_measure.py) |

## Reading order · 文档索引

1. [README.md](README.md) and [README.zh-CN.md](README.zh-CN.md) introduce the benchmark. [RESULTS.md](RESULTS.md) separates the algorithmic gain, the score and the unverified parts.
2. [PROTOCOL.md](PROTOCOL.md) defines the comparison. [VALIDATION.md](VALIDATION.md) records the checks. [TIMING-HISTORY.md](TIMING-HISTORY.md) explains why three ethane inputs and the S66 timings were excluded. [REPRODUCE.md](REPRODUCE.md) gives environment and commands.
3. [METHOD.md](METHOD.md) develops the operator and projector claims. [COUNTS.md](COUNTS.md) predicts discrete counts. [SHELL-BOUND.md](SHELL-BOUND.md) states the information assumptions for R11. The three experimental notes above continue the numbering.
4. [NOTICE.md](NOTICE.md) and [LICENSE](LICENSE) cover attribution and third-party boundaries. [.gitattributes](.gitattributes) fixes line endings and [.gitignore](.gitignore) excludes local build products.
