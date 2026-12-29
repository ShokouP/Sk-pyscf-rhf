# Comparison protocol

2026-12-29, after an exploratory run of the signed-coordinate version and before formal timings. This is a controlled numerical comparison, not a blinded study. All times must be measured anew on each machine. The symmetry-extension and S66 arms were added after the first implementation. No S66 timings or interaction energies were used to pick the algorithm.

## Question

How long does a real, closed-shell molecule take from atom list to a conventional four-center RHF energy and a canonical density-fitted MP2 energy? How much time is attributable to the RHF stage? Does a certified geometric score choose a different route from simple group selection? How large is the effect on an energy difference for systems without useful exact symmetry?

## Fixed target

- One machine, one pinned logical CPU, one BLAS and OpenMP thread. GPU computation disabled. Both C kernels compiled with IEEE double, no fast math and no fused contraction reassociation. All routes use the same PySCF installation and libcint, the same basis data, nuclear coordinates and closed-shell RHF driver. No density fitting in RHF. All occupied orbitals enter MP2. No correlation amplitudes requested as output.
- Common basis `cc-pvdz` or `cc-pvtz`, spherical functions. Common MP2 fitting basis `<basis>-ri`. Charge zero, spin zero. Identical inputs, including any supplied Abelian symmetry label, within a comparison. Input coordinates in Å. For unlabelled cases the candidate may recover a rigid frame, checking its residual explicitly. Its energy and orbital stationarity are tested on the original axes. The suggested frame adjustment must not exceed $2\times 10^{-12}$ bohr. The additional group check uses a $4\times 10^{-12}$ bohr centre tolerance. The projection check rejects any SCF density with maximum absolute discrepancy greater than $2\times10^{-9}$.
- Same MINAO start, no warm start across runs, 90 cycles maximum, energy convergence parameter $10^{-12}$, initial gradient parameter $5\times10^{-9}$. The reference uses in-memory eightfold ERIs on all examples. The memory setting is 650 MB in PySCF. A single packed operator is capped at 500 decimal MB. These settings do not bound total resident memory. Timed fallback to the standard solver if the accelerated path rejects the state.
- Absolute tolerance $10^{-10}$ Hartree **separately** for RHF, MP2 correlation, opposite spin, same spin and the sum of RHF and MP2 energies. For S66, require this on all three calculations and on their signed differences. Check the final orbital residual separately with the native, unrestricted-by-symmetry four-center Fock build on the original coordinates. This is the Euclidean norm of the spin-summed RHF occupied–virtual gradient $2F_{vo}$. Require it to pass the common gradient target, and the reference energy recomputation, orthonormality and electron count checks to pass $10^{-10}$ in their respective units. If a reference or candidate requires a tighter target, retain the failing observation, tighten all compared routes together, and identify which run is reported.
- No experimental observations, complete-basis extrapolation or exact many-body reference is part of this accuracy target. There is no claim of bitwise equality.

## Main arms

| Key | RHF | Post-HF |
|---|---|---|
| `native` | PySCF RHF | PySCF `DFRMP2` integral-direct correlation, no T2 |
| `old` | PySCF RHF | Earlier adaptive implementation in `post/` |
| `canonical` | Full two-stage reduction | Same PySCF direct step as `native` |
| `full` | Full two-stage reduction | Same adaptive implementation as `old` |

The first pair isolates the change to the post-HF step. Compare `canonical` to `native` and `full` to `old` for the RHF change, and `full` to `native` for the whole calculation. Report RHF times separately. On frame-recovered inputs the adaptive post-HF dispatcher may see different axes even with an identical dispatcher function. The `canonical` comparison avoids a switch in the post-HF algorithm.

| Additional arm | Restriction, followed by the adaptive implementation |
|---|---|
| `plain` | Merge J and K once with the identity group only |
| `axis` | Signed axis flips only |
| `atg` | Signed subgroup including supported axis exchanges, chosen by the geometric score |
| `order` | Same class of signed groups, largest order, no character table |
| `size` | Same class, smallest symmetric dimension, no character table |
| `largest` | Largest accepted rotation group, without the geometric score or character decomposition |
| `compact` | Build on representatives as in `full` and restrict the packed operator to the full invariant density basis |

The largest-group control can admit more groups than the integer character implementation. Compare the recorded routes and arithmetic work before attributing a speed difference. The score is for a four-leg projector, not a wall-clock predictor.

Two extensions were specified before formal measurements. The `compact` panel compares `full` and `compact` over three mirrored cycles. Both methods build the same representative integral list. Their matrix storage and run times are reported separately, including construction of the coordinate transfer. The density guard also uses a trace-derived fixed-density estimate as given in R10 of [METHOD.md](METHOD.md). The estimate must stay below $10^{-11}$ Hartree in addition to the maximum-entry check. It is a screening rule under exact symmetry. It does not replace validation against independent SCF solutions.

## Inputs and timing

1. `series.json` contains fixed illustrative geometries. Main cases are water, methane, an idealized flat C4H8 ring, benzene, rotated and translated benzene, benzene with a displaced hydrogen (double zeta), ethylene and three rigid ethane orientations at 0°, 30° and 60° (triple zeta). The ring is an algorithm test, not an equilibrium structure. No input is optimized here.
2. `s66.json` takes the first five equilibrium complexes in numerical order from [S66](https://doi.org/10.1021/ct2002946). Use triple zeta for the water dimer and double zeta for the next four complexes. One sample requires three independent jobs. The quantity of interest is $E(AB)-E(A)-E(B)$ with frozen monomer geometries in their own bases. It includes basis set superposition error. No counterpoise correction or comparison with CCSD(T)/CBS is intended. Compare `native` and `full` in alternating order.
3. Start timing before PySCF molecule construction and stop after returning the requested energies and releasing the ordinary SCF object. Include symmetry detection, frame recovery, full table construction, the complete SCF run, checks and fallbacks in the production path, and all post-HF integrals. Exclude package import, compilation, JSON or XYZ parsing, independent validation, metadata, resource checks and logging. `hf_time` starts at the same point as the overall clock and ends after SCF and its gap check. Small bookkeeping costs accrue to the remaining time. The runs measure fresh molecular calculations inside an initialized process.
4. Warm up each arm per case. Formal main panel uses two balanced cycles of four orderings with reversed second cycle. Each method visits every position twice. Each of the two smallest systems uses three consecutive fresh calls per slot, taking its median. For ablations one balanced cycle with six methods suffices. S66 uses six alternating pairs. Report median slot times, ratios of medians, and counts of faster matched slots. No outlier removal. If an external job appears at a block boundary, save and label the interrupted block, resume with a new warm-up when free. All timings share the same software and CPU pin. There is no claim that the rest of the machine is perfectly idle.
5. `validate.py` checks every column of the symmetric invariant space on small systems against a fully expanded ERI array and several arbitrary projected matrices on larger ones. The dense-rotation check constructs the average over all operations separately, and compares to the ordinary Fock build on original axes. A forced byte-limit rejection and a deliberately noninvariant density test exercise failure paths. Numerical checks establish only the reported finite cases.
