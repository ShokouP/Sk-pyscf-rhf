# A fixed-centre scan with no density or orbital reuse

29 December 2026. For local displacements, can we keep the unchanged data in place even though both the density and the molecular point group can change at every step? This follow-up concerns a **batch** of distinct geometries. The ordinary single-point results have no shared integral store.

## R16. An exact invariant prefix

Use real spherical all-electron four-centre Coulomb integrals. The labelled finite basis, laboratory axes and atomic charges stay fixed. A specified subset of atoms has identical positions for every frame. Put those atoms first at all frames, with their AO and shell lists in a common order. Every frame still uses its own nuclear potential. Let $p(x)=x(x+1)/2$, $q=p\circ p$. Write $n,n_0$ for the full and fixed AO counts, $s,s_0$ for the full and fixed shell counts, and $b\ge1$ for the number of frames.

Number each symmetric AO pair by $p(\max(i,j))+\min(i,j)$ with zero-based indices. Apply the same numbering to unordered pairs of these pairs. The first $q(n_0)$ slots contain precisely the quartets of fixed AOs. No other slot has four fixed indices. The analogue holds for shells. At any frame the following statements therefore hold.

1. All raw eightfold integrals in the prefix are unchanged. Their defining two-electron integral involves no other centre. The orientation and the radial and angular data of the four orbitals are identical.
2. All coefficients of the packed RHF operator in the prefix are unchanged. Each term in the three-pair expansion of [R2](METHOD.md) simply re-pairs the four AO labels. It cannot remove an occurrence of a moving index or introduce one into a fixed quartet.
3. Updating the suffix requires no write to the prefix. Clear the suffix, evaluate just the shell quartets with at least one moving shell and apply R2 with the full, unprojected, symmetric density coordinates. Double the diagonal of the rewritten region once. The output is exactly the same packed table as a full rebuild in exact arithmetic. Fixed-coordinate density entries may change during SCF and between frames.

In this scheme the total number of libcint shell calls is

$$
 q(s)+(b-1)\big(q(s)-q(s_0)\big).
$$

The array has $q(n)$ doubles throughout. It contains one frame at a time. The method requires no subtraction of two nearly equal integrals, no copy of the preserved region and no accumulation of corrections across steps. The retained raw-integral control uses the same suffix loop to provide PySCF with the complete ordinary array. If every atom moves, there is no saving. If no atom moves, the mathematical count becomes $q(s)$ and the CLI rejects a redundant scan.

**Prior work and scope.** [IBMOL-7, pp. 337–339](https://doi.org/10.1016/0010-4655%2880%2990088-0) treats the broader idea of reusing congruent sets of four centres. [PySCF's developer guide](https://pyscf.org/contributor/scf_developer.html) describes providing a molecular SCF solver with an integral array or custom effective potential. The point here is the preservation of an entire contiguous prefix under the RHF exchange recoupling. No first-use claim is made. This version only exploits exact stationary centres. Remaining intramonomer terms of a translated fragment are deliberately recomputed. It requires no symmetry of an individual molecule, no previous orbitals and no extrapolation.

## R17. Exact counts when fixed-centre identity is the only extra information

Consider an abstract list of $b$ real eightfold tensors, each positive definite on symmetric AO pairs. They must agree on their fixed prefix. Make no further restrictions and reveal one complete shell quartet for one frame per query, as in [R11](SHELL-BOUND.md) with trivial group. Require recovery of every frame's RHF map for arbitrary real symmetric densities.

**Claim.** The minimum deterministic worst-case shell query count is the number in R16. If linear measurements of the list are taken in advance, and no oracle queries are allowed during decoding, the minimum number of real linear measurements for simultaneous access to all frames is
$q(n)+(b-1)(q(n)-q(n_0))$. This storage claim concerns retaining the entire list, not the streaming implementation.

**Proof.** The upper bounds follow by retaining one fixed part and one separate moving part per frame. For the shell-query lower bound follow a deterministic algorithm on the tuple of identity forms on symmetric AO pairs. A missed variable shell quartet can be perturbed with its eightfold images at just that frame. A missed fixed quartet can be perturbed in all frames together. Take a nonzero tensor constant on the chosen permutation orbit, zero elsewhere. A sufficiently small multiple preserves positive definiteness, all recorded answers and the required prefix equality. It changes an RHF map by the invertibility in R7. Induction on the transcript gives the contradiction.

For the storage bound, the space of tuples satisfying the equality constraints has the stated dimension. The R7 map acts invertibly on each tensor and preserves the fixed and moving parts separately, since it only re-pairs indices. A smaller collection of real linear measurements has a nonzero null direction in this space. Perturbation along it from the identity tuple preserves positive definiteness for sufficiently small magnitude and changes at least one target map. This proves the simultaneous lower bound even with nonlinear decoding.

These lower bounds are conditional on the information model. Actual Gaussian integrals, additional isometries, a restricted set of density queries, approximation, recomputation or a different objective may reduce the cost. The time spent in SCF and MP2 is not bounded by the formula. The geometric spectral score is not used to assign a speedup to this identity-group case.

## Three-frame test protocol

All methods receive the same list, detect exact equality of positions and use identical fixed-first order. Each invocation has an empty initial table and includes planning, all three new molecules, MINAO guesses, every RHF iteration, direct DF-MP2 and the final energy differences relative to frame one. Only independent validation, package and file handling and external resource checks are excluded. No previous density or orbital is copied. A full sweep of four balanced orders is used. The warm-up checks the native unprojected Fock, the five energy components and their five differences, the final gradient, electron count and orthogonality. It separately compares the entire raw eightfold array and tests the map on an arbitrary symmetric density at each frame. Apply the [main thresholds](PROTOCOL.md), including $10^{-10}$ Hartree per energy or difference and $3\times 10^{-11}$ per tested operator or array entry.

| Arm | Two-electron integral evaluation | Fock update |
|---|---|---|
| `native` | Fresh PySCF at each frame | Ordinary PySCF |
| `fresh` | Full list at each frame with the scan kernel | Full symmetric packed map |
| `carry_eri` | Reuse prefix of the raw integrals | Ordinary PySCF |
| `carry_map` | Reuse prefix of the recoupled coefficients | Full symmetric packed map |

The three lists are generated by [frames_for](prefix.py) from public example coordinates. `ring_H` moves the last H of the perturbed benzene along the vector from its nearest C by $-0.04,0,+0.04$ Å with cc-pVDZ. `donor_H` moves the donor hydrogen of the [S66 water dimer](NOTICE.md) by the same increments along the oxygen–oxygen axis with cc-pVTZ. `translate` moves the whole second water by $-0.10,0,+0.10$ Å along that axis with cc-pVTZ. The third case deliberately has a small reusable fraction. These are frozen displacements and ordinary molecular energies. They do not locate stationary points or measure experimental barriers.

```sh
python -B build.py
python -B build_fragment.py --prefix
python -B prefix.py --example donor_H --check --core 4
python -B prefix.py --xyz frame1.xyz frame2.xyz frame3.xyz --basis cc-pvdz --check
python -B prefix_measure.py repeat_prefix --core 4
```

Supply one file per frame in Å with identical atom order and element symbols. The output `order` lists the original zero-based positions in the new order. Check mode includes additional reference builds and must not be used to measure throughput. `--rhf-only` skips correlation.

## 中文摘要

沿一条局部扫描路径，把坐标始终相同的原子排在前面。四个指标全在固定区域的积分，与任何移动原子的核位置无关。库仑与交换项重新配对时，四个指标保持不变。因此只需保留合并表的连续前段，每次清空后段并重新计算。电子密度、单电子势和 MP2 全部重新求解。这个结论适用于指定的扫描任务，不能纳入彼此独立的单点加速比。
