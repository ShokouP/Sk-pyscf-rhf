# Original-coordinate validation

[Raw checks](results/validation.json) · [Source of the checks](validate.py) · [Expected counts recorded before these runs](https://github.com/ShokouP/Sk-pyscf-rhf/blob/c9142787b428f90769635172247a98fa14a9f999/COUNTS.md)

The controls use ordinary eightfold-packed four-center ERIs on the input axes. When the solver recovers a different molecular frame, its converged orbitals are rotated back first. The original overlap, core Hamiltonian and full Coulomb and exchange potentials then give fresh RHF energy, electron count, occupied–virtual gradient and orthonormality checks. This is an independent contraction in the same PySCF/libcint installation. It does not constitute replication by another software stack or laboratory.

All ten cases passed with the common energy parameter $10^{-12}$ and gradient parameter $5\times10^{-9}$. The candidate routes were `atg`, `full`, `canonical` and `compact`. The largest absolute difference across five energy quantities and the largest gradient norm in each row are shown. Energies in this file use Hartree.

| Case | Max absolute error | Max gradient | Shell calls | Signed dimension | Compressed dimension |
|---|---:|---:|---:|---:|---:|
| Water | 8.53e−14 | 1.27e−9 | 1,203 | 107 | — |
| Methane | 1.85e−13 | 7.62e−10 | 1,395 | 104 | 53 |
| Flat C4H8 ring | 2.28e−11 | 1.33e−9 | 37,313 | 379 | — |
| Ethylene | 2.09e−12 | 1.07e−9 | 106,674 | 1,046 | — |
| Benzene | 1.22e−11 | 8.30e−10 | 61,000 | 1,074 | 392 |
| Rotated and translated benzene | 1.77e−12 | 7.59e−10 | 61,000 | 1,074 | 392 |
| Displaced H on benzene | 3.41e−13 | 2.81e−9 | 692,076 | 6,555 | — |
| Ethane 0° | 2.13e−13 | 1.54e−9 | 123,414 | 2,792 | 1,044 |
| Ethane 30° | 2.84e−13 | 9.55e−10 | 189,348 | 5,256 | 1,783 |
| Ethane 60° | 5.97e−13 | 9.42e−10 | 123,414 | 2,792 | 1,044 |

A dash means that the outer group gave no extra centre permutations. There was no failed RHF solve in this validation. The displaced benzene case used the identity RHF group and the direct correlation fallback. Different roundoff can change the SCF iteration count. For example, the flat ring used 18 native cycles and 15 in the reduced calculation. Equality of iteration counts is not an acceptance condition.

| Quantity | Largest absolute difference |
|---|---:|
| RHF energy | 2.39e−12 |
| MP2 correlation | 2.04e−11 |
| Opposite spin | 8.04e−12 |
| Same spin | 1.23e−11 |
| RHF + MP2 | 2.28e−11 |

## Checks beyond the converged density

- On small examples a fully expanded ERI tensor supplied 1,569 separate column comparisons across the tested groups, including the identity. There were also 33 random projected density checks. The worst entry error was $1.12\times10^{-13}$.
- In six cases with additional rotations, the test projects three arbitrary densities per case by explicitly summing every group operation. It checks both the coset implementation and the compact operator against ordinary contractions on the original axes. Across these 36 matrix comparisons the worst element discrepancy was below $2.03\times10^{-13}$. The signed and full counts in [COUNTS.md](COUNTS.md) were matched, including the rotated benzene input.
- The program independently compared the Coulomb trace accumulated during representative shell evaluation to the diagonal of the native integral array. For the smaller explicit tensors it also diagonalized the symmetric operator. The observed operator norm divided by the trace lay between 0.370 and 0.392. The upper bound in [R10](METHOD.md) need not be tight on real Gaussian integrals.
- A noninvariant trial density is rejected when a nontrivial group removes a symmetric coordinate. A one-byte map cap forces a fallback to conventional RHF for water. These tests exercise rejection and recovery separately.

## Reproduction

With the native libraries built, run `python -B validate.py new_validation --core 4`. The independent validation retains SCF states and may build extra ERI arrays, so its raw times are excluded from performance claims. Use `python -B audit.py` to recompute statistics from the archived data. Only the listed molecules, bases and thresholds were checked.
