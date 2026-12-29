# Using partial geometric matches without symmetrizing the density

29 December 2026. The displaced-H case in the first panel retained every quartet. This motivated a subsequent experiment. It has its own C library and timing panel. Neither the earlier numerical kernel nor its measured input is replaced.

**Precedent.** E. Ortoleva, G. Castiglione and E. Clementi, [IBMOL-7, *Computer Physics Communications* 19 (1980), 337–357](https://doi.org/10.1016/0010-4655%2880%2990088-0), describe classifying congruent four-centre groups and their transformations without requiring a point group of the entire molecule. See the [program summary, p. 337](https://www.academia.edu/5258374/A_program_to_introduce_local_symmetry_in_AB_initio_computations_of_molecules_IBMOL_7). [Bartha et al., 1985, pp. 227–232](https://doi.org/10.1007/BF03155717) also treat local symmetry in integral evaluation. This implementation searches a restricted family of transformations. The specific questions here concern exact counts before integral evaluation, full-density packed RHF assembly and the end-to-end cost against controls. No priority claim for local reuse is intended.

## R12. Partial reduction in exact arithmetic

Consider conventional electron–electron Coulomb integrals of real spherical Gaussian functions. The nuclei outside the four shells do not occur in their defining integral. A rigid motion mapping the four labelled centres and their contracted bases to four other centres preserves an ERI after the corresponding four one-leg basis changes. This follows by changing variables simultaneously in both electron coordinates, since distances and the integration measure are preserved. The same motion may fail to preserve the nuclear attraction, molecular density, or RHF state.

Restrict the motions to a finite sign-flip group $K$ in a common orthonormal frame. The real spherical components are eigenfunctions of each coordinate flip. A motion $g$ may map only part of the atom list into the list. It must preserve element labels, exponents, angular momenta and contractions wherever used. Write $D_g$ for its domain of matched shells. A quartet is in the domain when all four shells are in $D_g$. Available partial maps are restrictions of an action on a larger set, obtained conceptually by completing all missing images. Equivalently the identity acts everywhere, each partial map has its stated inverse on its image, and if two steps are available their product is available and agrees. These conditions are checked on the atom table.

Let $x$ denote an unordered pair of unordered shell pairs. Two such $x$ are equivalent if an available action maps one to the other, including the usual eightfold index permutations. The domain and inverse laws make this an equivalence relation. Evaluate only the lexicographically largest member of a class. For each **distinct destination** quartet, choose one available $g$. If $i$ is an AO on a matched centre, write $p_g(i)$ for its image and $s_g(i)$ for its component sign. Then

$$
 I_{p_g(i)p_g(j),p_g(k)p_g(l)}
   =s_g(i)s_g(j)s_g(k)s_g(l)\,I_{ij,kl}.
$$

Use the ordinary full symmetric density coordinates. In the three-pair scatter of [R2](METHOD.md), replace the signed coordinate code at $(i,j)$ by the ordinary code at $(p_g(i),p_g(j))$ multiplied by $s_g(i)s_g(j)$. The two codes in every product supply the same required four signs, independently of the pairing. Summing once per destination therefore reproduces the full quadratic form on **every** symmetric density. Polarization recovers the full linear operator. A multiplicity applied only to the source density entries would in general be wrong. The source and target density entries need not agree.

The partial group does not reduce the rank required of the molecular density coordinate system. The implementation stores every symmetric pair. It never averages the density over partial matches. The full molecular RHF, including the original one-electron potential, is solved on a rigidly reoriented copy. No unmatched atom is moved to restore symmetry.

## R13. Exact number of integral calls without listing quartets

For each source quartet $x$ define $S_x=\{g:x\text{ is in the domain of }g\}$ and $H_x=\{g\in S_x:gx=x\}$. The latter is a subgroup. Each nonempty fibre of the map $S_x\to Kx$ is a left coset $gH_x$ and has size $|H_x|$. Indeed $gh$ is available and has the same image whenever $h$ stabilizes $x$. Conversely, equality of two available images implies that the inverse of one followed by the other fixes $x$. The number of distinct destinations is $|S_x|/|H_x|$. The desired call count is therefore

$$
 N=\sum_x \frac{|H_x|}{|S_x|}
 =\sum_{A\subseteq K\setminus\{e\}}\frac{(-1)^{|A|}}{1+|A|}
        \sum_{g\in K} t(A,g).
$$

Here $t(A,g)$ is the number of fixed quartets of $g$ supported on shells in $\bigcap_{a\in A}D_a$, with the empty intersection equal to the original set. To verify the formula, fix $x$ and one stabilizing $g$. Its coefficient is
$\sum_{A\subseteq S_x\setminus\{e\}}(-1)^{|A|}/(1+|A|)=\int_0^1(1-u)^{|S_x|-1}\,du=1/|S_x|$.
Sum over the stabilizer and then over $x$.

All elements of $K$ square to the identity. For each intersection retain the $c$ shells whose images under $g$ are defined and remain inside it. Let $f$ of these shells be fixed. Applying the unordered-pair rule twice gives

$$
 p=(f^2+c)/2,\qquad
 t(A,g)=\tfrac12\big(p^2+c(c+1)/2\big).
$$

There are at most eight operations, hence at most 128 subsets. All denominator divisions can be postponed by multiplying by 840. The implementation computes $N$ exactly for each accepted partial permutation table and checks the C routine against that prediction. It selects the least $N$ among the proposed frames, using the number of matched centres and then group order to break ties. This does not minimize running time, and there is no claim that the finite frame proposals exhaust geometric matches.

When all shell centres avoid the frame origin, the radial spherical vector of [R11](SHELL-BOUND.md) is equivariant on every available partial match. Its fourth power restricted to any one partial class gives the same perturbation witness used there. The identity on symmetric pairs also respects every partial map. Thus $N$ is sharp in the abstract positive-semidefinite oracle class with those specified partial congruences and no further analytic information. There is no conflict with the full-group count. Partial congruences add information that global molecular point symmetry alone does not supply.

## R14. A second count by cycles and intersections

The first equality of R13 works for any finite group of partial matches of the stated kind. One can sum it without enumerating all subsets of that group. For a fixed $g$, restrict the directed graph of shell images under $g$ to complete cycles. No shell in an open chain belongs to a $g$-fixed quartet, since the finite set of shells in such a quartet is permuted by $g$. Each cycle receives one mask $M$ equal to the intersection of $S_s$ for its shells $s$. Masks combine under intersection. In a fixed quartet each cycle used is present in full, so the resulting mask is exactly $S_x$.

Let $F_j(k)$ be the count by mask of objects fixed by $g^k$ on this cycle set at level $j$. Level zero means shells. Each later level takes unordered pairs with repetition. At level zero a cycle of length $d$ contributes $d$ objects to its mask if $d\mid k$ and zero otherwise. For count vectors indexed by masks define $(u*v)_M=\sum_{A\cap B=M}u_Av_B$. Then

$$
 F_{j+1}(k)=\tfrac12\big(F_j(k)*F_j(k)+F_j(2k)\big).
$$

Indeed, two distinct fixed entries occur in both orders. An equal pair of fixed entries occurs in one order and once in the second term. A pair swapped by $g^k$ contributes twice in the second term and zero in the first. Its two entries have the same mask by construction. This exhausts the possibilities. Only $k=1,2,4$ at level zero are needed. In particular one must evaluate powers on the complete cycles of $g$ even when the partial map labelled $g^2$ is available on a larger set.

The desired count is $\sum_g\sum_M F_2(1)_M/|M|$ by R13. The identity lies in each mask. [count_certificate.py](count_certificate.py) applies this recurrence to the archived atom maps with one identical cycle per corresponding shell slot. The builder in [fragment.py](fragment.py) uses the subset formula instead. Both methods count whole shell blocks, independent of zeros within blocks. Neither method certifies a geometric match from coordinates or counts extra equivalences outside the supplied maps.

## Computational specification

[fragment.py](fragment.py) takes the centroid of atoms heavier than H, tries the input axes and up to 40 frames proposed from centred atom vectors, tests distance and basis matches at $4\times10^{-12}$ bohr, and keeps a closed sign subgroup that permutes the heavy-atom scaffold. The approximate equalities are a floating-point criterion. [fragment.c](fragment.c) evaluates the representatives and scatters the distinct images into the unprojected operator. A failed group search can fall back to a standard full molecular calculation.

The paired controls are PySCF (`native`), a full-density table in the original frame (`plain_direct`), the same frame search and rotation without sharing any shell quartets (`aligned`), and the partial shell algorithm (`partial`). All four use the identical direct PySCF correlation algorithm. Compare `partial` to `aligned` to isolate actual reuse. Compare `partial` to `plain_direct` to include orientation overhead. The ordinary reference remains `native`. Same CPU affinity and thresholds as [the main protocol](PROTOCOL.md). Four balanced orders are used. A separate validation checks four arbitrary symmetric, unprojected densities per case, the Coulomb trace, the full original-frame residual and five energy components.

Inputs are benzene with one displaced H, 30° ethane and methane with their last H shifted by $(0.001,0.002,-0.003)$ Å, and the S66 water dimer. These are fixed algorithm tests. Unequal O–H lengths in `tilted` remove the nontrivial atom interchange and check fallback. No isolated fragment energy is substituted for a molecular energy.

```sh
python -B build.py
python -B build_fragment.py
python -B fragment.py --example distorted_benzene --check
python -B fragment_measure.py repeat_partial --core 4
```

## 中文摘要

偏移一颗氢以后，整分子的 Fock 算子不再能按原点群压缩。但只要四个中心及其基函数仍然匹配，电子间的四中心积分就能通过刚体变换复用。每个不同目标块仍然使用自己的密度坐标，原子核吸引势仍按完整分子计算。上面的包含排除公式只读匹配表就能给出精确壳层调用数。它不保证运行时间按相同比例下降，且保留了完整的对称密度矩阵存储。
