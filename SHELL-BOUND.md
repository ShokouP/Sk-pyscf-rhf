# Which shell orbits must a universal exact RHF builder read?

29 December 2026. This note concerns the query model behind the [hand counts](COUNTS.md). The upper bound uses the representative-list idea of [Dupuis and King, 1977, pp. 613–625](https://doi.org/10.1002/qua.560110408) and [R2–R3](METHOD.md). For context on shell data structures see [Q-Chem 6.2, Appendix A.2.2](https://manual.q-chem.com/6.2/A1.S2.SS2.html). We give the converse in an abstract model below. We have not established priority for this statement.

## R11. An exact deterministic query count

Fix a real Euclidean coefficient space with a specified orthonormal coordinate frame, decomposed into complete shells. Let a finite group $G$ act orthogonally, permuting shell spaces with possible internal orthogonal transformations. Use ordered pairs to represent a four-index tensor. The hidden input $I$ may be any real, eightfold-symmetric, $G$-invariant tensor, positive semidefinite as a form on the space of symmetric matrices. The group, its action and the shell partition are given. One oracle query returns one whole shell quartet, with all its internal components. Arithmetic, linear combinations, symmetry transformations and storage are free. The program may choose the next query adaptively from previous answers. No geometry formula for $I$ or additional side information is available.

The objective is to recover the restricted linear operator $L_I(D)=J_I(D)-K_I(D)/2$ exactly for all real symmetric $G$-invariant densities, with no subsequent queries. No idempotency or fixed electron count is imposed. The cost is the worst-case number of queries. Form orbits $\Omega$ of ordered shell labels under the group and the usual eight index permutations. For $D$ in the stated space, define the tensor

$$
 C(D)_{ij,kl}=D_{ij}D_{kl}
          -\tfrac14(D_{ik}D_{jl}+D_{il}D_{jk}).
$$

Call an orbit active if the polynomial $C(D)$ restricted to its blocks is not identically zero on that density space. Then the exact minimum number of queries is the number of active orbits. For a scalar energy query at one given $D$, the corresponding minimum is the number with $C(D)|_\Omega\ne0$ at that $D$.

**Upper bound.** Symmetry and block knowledge allow all blocks in an orbit to be recovered from one. Missing inactive blocks contribute zero to $\langle D,L_I(D)\rangle=\langle I,C(D)\rangle$ for every admissible $D$. Polarizing on that subspace gives the bilinear form and hence the operator there, since $L_I$ preserves the subspace. For a single energy query only the specified scalar is needed. Identical vanishing is decidable algebraically, for instance by testing a basis and pairwise sums of its elements for each quadratic polynomial.

**Lower bound.** Use the identity operator on symmetric matrices as one possible input, with entries $(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/2$. It is invariant and positive definite on that space. Follow any deterministic algorithm on this input. Suppose it never queries an active orbit $\Omega$. Pick a witnessing density $D$ and let $A$ equal $C(D)$ on $\Omega$ and zero elsewhere. This tensor has the required permutation and group symmetries. Invariance follows because the block mask is a union of entire transformed shell blocks. The identity plus $\epsilon A$ is still positive definite on the symmetric space for any positive $\epsilon$ with $\epsilon\|A\|_{\mathrm{op}}<1$. All queried answers are unchanged, so induction gives the same query transcript and output. Yet the scalar contraction at $D$ changes by $\epsilon\|A\|_F^2>0$. This contradicts exactness. For the single-query objective use its prescribed $D$ in the same argument. The zero-density case costs zero. This proves both statements.

## A sufficient condition for every orbit to be active

Suppose the representation has a fixed vector $u$ whose restriction to every shell is nonzero. Set $D=uu^T$. Direct substitution gives $C(D)=u^{\otimes4}/2$. Every shell block is nonzero as a tensor. Consequently a single common density witnesses **all** orbit lower bounds, and the representative list is minimal in this model. Rescaling $D$ by a nonzero scalar does not change the conclusion.

For complete real spherical shells a useful sufficient condition is a point $x_0$ fixed by the group and different from every atom. At a centre $x_a$, take the vector of real degree-$l$ harmonics in the direction $(x_a-x_0)/|x_a-x_0|$, once per radial contraction. Its squared norm is constant on the sphere by rotational covariance and orthogonality, and positive by integration. It transforms to the corresponding vector on the image centre, including the usual parity under improper operations. With identical radial lists at equivalent centres, concatenating these vectors produces the required fixed vector. This argument uses ideal exact symmetry.

For the ideal benzene and ethane geometries the centre of the molecule suffices. The resulting minima are 61,000 for benzene/cc-pVDZ, 123,414 for the 0° and 60° ethane endpoints, and 189,348 for 30° ethane/cc-pVTZ. In the numerical checks the implementation made exactly these numbers of shell calls. The theorem explains why merely merging further blocks by symmetry cannot improve the universal count for these examples.

**Boundary.** At the central carbon of tetrahedral methane there is a p shell with no fixed vector. A block with that one p shell and three s shells on the same centre is inactive. Its vector component would have to be fixed by every tetrahedral rotation. Counting all 1,395 shell orbits is an upper bound here, not necessarily minimal. An actual Gaussian integral routine can also exploit radial identities, locality, screening, fitting, or integral recurrences that return more information per call. The lower bound does not cover those strategies, a fixed physical family of Coulomb tensors, a particular SCF trajectory, or elapsed time.

## 中文结论

把一整组壳层积分看成一次读取，允许在一个块内部任意旋转、按已知点群和置换恢复其他块。如果隐藏积分可取任意具有这些对称性且半正定的张量，则通用精确 RHF 构造器必须读到每个能改变不变密度二次型的壳层轨道。若分子有一个不与任何原子重合的群不动点，可用径向球谐向量同时见证全部轨道。这个命题说明苯和乙烷的上述计数在所定查询模型中取到下界。甲烷中心碳给出条件失效的实例。该命题不排除利用真实高斯积分的解析结构继续加速。
