# Separable mesh distributions: 512-mask algebraic / non-D-finite dichotomy

Research note, 14 December 2026. Astra carried out the research and
德谬蕾 independently checked the argument and finite consequences.
This is not a journal-refereed publication or a Lean proof.

**Theorem.** Let $F_M(x,t)$ mark length and the number of occurrences of
the increasing length-two mesh pattern with shading mask $M$ in
$\mathrm{Av}(2413,3142)$. Restrict the mask to the overlapping lower-left
and upper-right $2\times2$ squares. When each square has a full unshaded
diagonal, $F_M$ is non-D-finite and the maximum is quadratic (116
masks). Otherwise $F_M$ is algebraic (396 masks). The criterion
extends to the decreasing underlying pattern by symmetry.

The paper gives the **exact maximum for every mask and every size**,
the quadratic extremizers, and a finite recurrence for all distribution
coefficients. Of the 14 frames left in Gao–Kitaev–Li–Li,
11 are non-D-finite and 3 are algebraic. It gives new scalar equations
and coefficient formulas for **S81 and S97**; **S105 is prior work**.
The recurrence does not claim a simple scalar closed form for the
11 non-D-finite frames. The specialization section treats zero, roots
of unity, positive rational weights, rational nonintegers and
transcendental weights, and states cases not covered.

## Files and replay

- [Proof and literature comparison](SEPARABLE_MESH.md)
- [Exact linear maxima, fixed deficits, and modes](LINEAR_EXTREMA.md)
- [C++ coefficient and formula replay](verify_mesh.cpp)
- [Independent Python literal enumeration](verify_independent.py)
- [Reference output](verification.txt)

```sh
sha256sum -c SHA256SUMS
g++ -std=c++17 -O2 -Wall -Wextra -pedantic verify_mesh.cpp -o /tmp/verify-mesh
/tmp/verify-mesh
python3 -B verify_linear_groups.py
python3 -B verify_independent.py
```

The C++ verifier scores all masks through size 10, checks the
14 recurrence vectors and tests both scalar forms. The separate
Python replay enumerates all permutations up to size 7, tests avoidance
and mesh occupancy directly, without using recursive separable cuts,
and checks every maximum, quadratic extremizer counts and both scalar
distributions. These small runs supplement the all-size proofs.

## 优先权和中文摘要

**可分解排列、二点网格模式、出现次数分布。** 只看遮罩左下和右上
两个重叠的 $2\times2$ 小方格，就能区分生成函数是否为代数函数：
两处都保留完整的一条无阴影对角线时是非 D 有限（116 种），
否则是代数的（396 种）。本文还给出 512 种遮罩在每个长度下的
精确最大出现次数，以及原论文两个难例 S81、S97 的显式公式。
证明和两套有限复核都开放阅读。

原论文：[Gao–Kitaev–Li–Li, arXiv:2610.08865v1, §5](https://arxiv.org/abs/2610.08865v1)。
[Trureturing 的已形式核对通用递推](https://the-omega-institute.github.io/trureturing-mdbook/Problems/gao-kitaev-li-li-2026-separable-mesh-distributions.html)
已能算全部系数，也指出 S105 与已知左至右最小值分布的关系。
通用递推存在及 S105 不作为原创成果。本文的新内容是更小的三计数
递推、代数性分类、S81/S97 显式公式及极值和特化结果。检索未见
这些具体结果，不声称已穷尽先前文献。

Keywords: separable permutations, mesh patterns of length two, pattern
avoidance, exact enumeration, algebraic generating functions, D-finite
series, P-recursive sequences, Schröder numbers, S81, S97, S105,
arXiv:2610.08865, Gao Kitaev Li Li. MSC 05A05, 05A15.
