# Predicting work without evaluating any integral

2026-12-29. These are hand calculations for ideal coordinates, to be checked against the full rotation implementation. The signed subgroup counts were already available from development runs. No timing is inferred here. The rounded, rotated examples must first pass numerical group detection.

## Counts

For a group element $g$, let $f_j$ be the number of shells left in place by $g^j$. A shell includes all its contractions. An unordered pair drawn with replacement is fixed if both members are fixed or form a transposition. Thus

$$
 p(g)=\frac{f_1^2+f_2}{2},\qquad
 t(g)=\frac{p(g)^2+p(g^2)}{2},\qquad p(g^2)=\frac{f_2^2+f_4}{2}.
$$

Apply this argument twice and average $t(g)$ over the group. Each quartet contributes one to the average per orbit, by the orbit–stabilizer formula. This counts calls to a shell integral routine, including calls which return zero. Likewise for the trace $\chi$ of the real AO representation,

$$
 r=\frac{1}{2|G|}\sum_{g\in G}(\chi(g)^2+\chi(g^2)).
$$

This is the trace of the orthogonal projector on symmetric densities. A single packed matrix contains $r(r+1)/2$ binary64 values. Only the two-electron matrix is counted. Transfer arrays, SCF and peak memory are separate.

| Molecule | Basis | AO | Shells | All quartets | Signed calls | Full calls | Signed dimension | Full dimension | Final packed bytes |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Methane | cc-pVDZ | 34 | 17 | 11,781 | 2,229 | 1,395 | 104 | 53 | 11,448 |
| Benzene | cc-pVDZ | 114 | 48 | 692,076 | 176,492 | 61,000 | 1,074 | 392 | 616,224 |
| Ethane, 0° or 60° | cc-pVTZ | 144 | 54 | 1,103,355 | 305,019 | 123,414 | 2,792 | 1,044 | 4,363,920 |
| Ethane, 30° | cc-pVTZ | 144 | 54 | 1,103,355 | 552,231 | 189,348 | 5,256 | 1,783 | 12,723,488 |

## Benzene

Each C contributes five shells with $3s,2p,1d$ radial sets. Each H contributes three shells with $2s,1p$. Reflection through the molecular plane acts trivially on the nuclei. The effective permutation group is the dihedral group on six vertices. Its twelve operations contribute

- one identity with $t=692076$,
- four rotations by $\pm60^\circ,\pm120^\circ$ with $t=0$,
- one half-turn and three edge bisectors with $(f_1,f_2,f_4)=(0,48,48)$, giving $t=876$,
- three vertex bisectors with $(16,48,48)$, giving $t=12140$.

The mean is $61000$. The four operations seen after restricting the signed group to the nuclei give $(692076+2\cdot876+12140)/4=176492$.

The full group has 24 operations. Identity and molecular-plane reflection have AO traces 114 and 54. Each vertex bisector has trace 18, and its product with the horizontal reflection has trace 6. All other traces vanish. Sixteen operations square to the identity. This gives $r=(114^2+54^2+3(18^2+6^2)+16\cdot114)/48=392$. In the order-eight subgroup the corresponding formula has one vertex bisector and eight occurrences of the identity after squaring. This gives 1074. The order-eight and full-group table sizes are 4,618,200 and 616,224 bytes.

## Methane

The 24 operations permute four H atoms. Group them by cycle shapes $1^4,2^2,31,4,21^2$ of sizes $1,3,8,6,6$. The C shells are fixed. Thus $f_1$ takes the values $17,5,8,5,11$ and $t$ takes $11781,297,666,123,2457$ respectively. AO traces are $34,2,4,0,12$. In the signed subgroup the same five class counts are $1,3,0,2,2$. Substitution gives both rows of counts for the two choices of group.

## Ethane

Each C contributes nine shells with $4s,3p,2d,1f$ radial sets. Each H has six with $3s,2p,1d$. The proper dihedral group of order six at 30° has one identity, two threefold rotations and three half-turns exchanging the carbon ends. The shell triples are respectively $(54,54,54),(18,18,18),(0,54,54)$, giving $t=1103355,14706,1107$. AO traces are $144,6,0$. The signed order-two subgroup has only the identity and one half-turn.

At the endpoints, there are six more operations. One inversion or horizontal mirror has $(0,54,54)$ and trace zero. Its two products with threefold rotations have $(0,18,18)$ and trace zero, giving $t=126$. Three mirrors through the carbon axis fix both C and two H atoms, with $(30,54,54)$ and trace 32, giving $t=114507$. The order-four subgroup includes the identity, two fixed-point-free involutions on the nuclei and one mirror fixing both C and two H. This gives the stated counts. The two endpoint groups have identical counts here despite differing geometries.

## Scope

The result is conditional on preserving all indicated symmetries, the exact shell grouping, and the [stated indexing convention](METHOD.md). The full-rotation algorithm can reject a proposed group. A discrepancy triggers investigation of the detected group, basis and orbit enumeration. A smaller integral-call count alone is insufficient evidence for a faster calculation.
