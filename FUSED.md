# One-pass assembly of the compact RHF operator

29 December 2026. The earlier [compact construction](METHOD.md) reaches the final table size in R9 but keeps the intermediate and final tables simultaneously during the change of basis. Here the objective is to eliminate that overlap without asking for a second pass through the shell quartets.

## R15. Direct scatter in the smaller space

Work under the exact real invariance assumptions of R2, R3 and R9. Let $h$ and $r$ be the dimensions of the invariant symmetric density spaces for $H$ and $G$ respectively, where $H\le G$. The input geometry determines an $h\times r$ sparse transfer matrix $T$ before any two-electron integrals are evaluated. The target matrix is

$$
 M_G=T^{\mathsf T}M_{G,H}T.
$$

Each scatter of R2 is a triple $(a,b,v)$ with any component signs folded into the real number $v$. A forbidden coordinate produces no triple. One triple contributes $v(e_a e_b^{\mathsf T}+e_b e_a^{\mathsf T})$ to $M_{G,H}$, including when $a=b$. Thus if $t_i$ is the transpose of row $i$ of $T$, its contribution to $M_G$ is

$$
 v(t_a t_b^{\mathsf T}+t_b t_a^{\mathsf T}).
$$

For every ordered choice $(p,q)$ in the Cartesian product of the two row supports, add $vT_{ap}T_{bq}$ at the packed address of the unordered pair $\{p,q\}$. Finally double every diagonal element once. For $p\ne q$ the packed address collects both possible orders, giving the two terms of the displayed expression. For $p=q$ it collects one and the final doubling supplies the other. This proves the formula, even for $a=b$, common row supports and zero rows. Summing triples gives the same exact matrix as post-assembly congruence. All density guards and the SCF algorithm remain unchanged. Accumulation order in floating point differs.

**Resource statement.** The assembly allocates $r(r+1)/2$ integral-dependent real coefficients for the output and no packed matrix of size $h(h+1)/2$. A shell buffer, libcint workspace, shell tables, group data, sparse basis construction and transfer coefficients are additional. R7 and R9 give a matching lower bound on the number of linear measurements of arbitrary invariant tensors in their specified model. The statement does not minimize temporary storage of the entire solver. In particular, memory occupied by PySCF and the post-HF stage is outside this count. The number of scalar updates here is $\sum_{(a,b,v)}\operatorname{nnz}(t_a)\operatorname{nnz}(t_b)$ before diagonal doubling. This can cost more time than accumulating a larger table first.

**Relation to geometry.** The arithmetic tensor geometry score concerns the ordered projector network in R5 and R8. The implementation uses the character multiplicities to compute the smaller target dimension, certifies the score comparison, then verifies the actual sparse factor against the projector. The congruence identity itself follows from linear algebra. The largest nested group also minimizes the score by R6. A speedup over PySCF alone would not assign a separate speed benefit to the score.

## Implementation and test design

- [fused.c](fused.c) uses the same representative and orbit weights as [quartets.c](quartets.c). [fused.py](fused.py) factors the small projector blocks using [compact.py](compact.py), stores $T$ by rows and uses the original compact matrix application. No term is pruned by an integral or energy threshold in the additional scatter. The PySCF/libcint conventions of the other methods still apply.
- The standalone command accepts an input only when the extra rotation group and its integer character test succeed, the transfer passes the checks of R9, and the final packed table fits the user's byte limit. A rejected input exits explicitly. The general-purpose entry point is [point.py](point.py).
- [fused_measure.py](fused_measure.py) compares `full`, `compact` and `fused` on methane, benzene, rigidly moved benzene and ethane at 0°, 30° and 60°. These are the six cases of the main validation with an accepted larger rotation group. The experiment extends the earlier two-arm compact design **before timing either compact arm**. All six permutations occur once for each case, with three fresh calls per methane slot and one elsewhere. All three arms include the same adaptive correlation code. As in the [main protocol](PROTOCOL.md), the reference warm-up uses conventional PySCF on the input axes.
- Outside the timed calls, compare every packed coefficient between the two compact builds with an absolute tolerance of $3\times10^{-11}$, check transfers to $10^{-13}$ and the relative Coulomb trace to $10^{-11}$. Set the test table cap to exactly $4r(r+1)$ bytes and require the intermediate $H$ builder to decline and the direct builder to succeed. Timings use the ordinary 500 MB packed limit. The standard full-gradient, energy, charge and orthonormality criteria still apply.

```sh
python -B build.py
python -B build_fragment.py --fused
python -B fused.py --example benzene --max-map-mb 1 --check
python -B fused.py --example ethane30 --basis cc-pvtz --rhf-only --check
python -B fused_measure.py repeat_fused --core 4
```

## 中文摘要

把旧算子的每一项写成两个坐标向量的对称外积，再把这两个坐标分别换成小空间内的稀疏向量，就能在每个壳层块仍在缓存时直接更新小表。旧的大表无需分配。代价是一次更新可能变成稀疏行非零数之积次更新。这里降低的是组装所需的积分表容量，速度是否提高须看同机配对时间。
