# License, attribution and provenance

The original Sk-pyscf-rhf code, derivations, illustrative geometries and numerical results in this distribution are made available under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/), SPDX identifier `CC-BY-4.0`. This includes the project’s own correlation-energy modules in [post/](post/). See [LICENSE](LICENSE) for the [official legal text](https://creativecommons.org/licenses/by/4.0/legalcode.txt). The distribution is provided without warranties. Any material in the public domain remains available independently of this notice.

**Suggested attribution**

ShokouP, *Sk-pyscf-rhf*, [source and version history](https://github.com/ShokouP/Sk-pyscf-rhf), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). When redistributing a modification, indicate what changed and retain applicable attribution and notices. For reproducibility, identify the commit or release used.

## Third-party provenance

- `s66.json` records atomic numbers by element symbol, numerical coordinates in Å and monomer splits for systems 1–5 of [Řezáč, Riley and Hobza, JCTC 7, 2427–2438 (2011)](https://doi.org/10.1021/ct2002946). The numerical values were extracted from the [Psi4 v1.9.1 S66 data table, zero-based source rows 546–627](https://github.com/psi4/psi4/blob/v1.9.1/psi4/share/psi4/databases/S66.py#L547-L628). Source credit goes to the S66 authors and the Psi4 developers. The Psi4 source file carries LGPL-3.0 terms. This project uses only the coordinate facts and fragment boundaries, encoded as JSON, and provides its own basis choices and calculations. No Psi4 executable code or third-party energy tables are distributed. No new license is asserted over source data.
- PySCF, libcint, NumPy, SciPy, h5py, psutil, setuptools and the C compiler are separate dependencies. Their original terms apply. Neither a binary distribution nor a copy of those packages is included. See [PySCF](https://github.com/pyscf/pyscf), [libcint](https://github.com/sunqm/libcint) and [requirements.txt](requirements.txt).
- The mathematical and quantum chemistry references linked in [METHOD.md](METHOD.md) retain their respective rights. Earlier work on symmetry and PK matrices is credited there. No endorsement is implied.

## 中文说明

本项目自研代码、推导、自建算例和本次计算结果按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hans) 提供。可按上面的项目名、作者账号、来源与许可署名。修改后再发布时须标明修改。外部软件、S66 原始数据和论文沿用各自的来源与条款。
