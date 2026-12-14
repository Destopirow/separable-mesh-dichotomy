# Which length-two mesh distributions on separable permutations are algebraic?

Research note, 14 December 2026. The enumeration convention throughout
is positive size. A mask cell `xy` means (position strip x, value strip y),
with 0, 1, 2 counting how many of the two selected positions or selected
values precede the cell.

## Abstract

For every one of the 512 shadings M of the increasing two-point mesh
pattern, let F_M(x,t) mark size and number of occurrences in separable
permutations. Let L and R be the bottom-left and top-right two-by-two
restrictions of M, with R translated back to {0,1}². We give an exact
dichotomy: if both L and R leave one full diagonal unshaded, the
maximum count is quadratic and F_M is not D-finite; otherwise the count
is at most n−1 and F_M is algebraic. The split is 116 versus 396.
We give the exact quadratic maxima, all extremizers, and prove that
every one of the 116 distributions is still non-D-finite at every
positive rational t≠1. Zero and all roots of unity are algebraic
specializations for every M. The 14 frames left in Gao–Kitaev–Li–Li
split as eleven non-D-finite and three algebraic; one of the latter is
known, and we give scalar equations and coefficient formulas for
the other two. A three-counter recurrence handles every mask.

## 1. Origin and what the earlier result covers

The source problem is [Gao, Kitaev, Li and Li, §5, arXiv:2610.08865v1](https://arxiv.org/pdf/2610.08865v1),
published in *Discrete Applied Mathematics* 396 (2027), 342–365,
[doi:10.1016/j.dam.2026.10.006](https://doi.org/10.1016/j.dam.2026.10.006).
In Tables 3–6 they leave 14 equidistribution frames to enumerate.

[Trureturing, Dec. 5, 2026](https://the-omega-institute.github.io/trureturing-mdbook/Problems/gao-kitaev-li-li-2026-separable-mesh-distributions.html)
gives and Lean-checks a general coefficient recurrence via a
1041-coordinate marking histogram, lists the representative masks,
and distinguishes this from a conventional scalar formula. It also
identifies the prior resolution of S105 by the pointwise identity
n minus the number of left-to-right minima, whose generating function
on the host class is in [Chen–Kitaev–Zhang, Theorem 5](https://doi.org/10.1016/j.dam.2024.05.004). Neither that
resolution nor the existence of a general coefficient recursion is a
novelty claim here. We instead find a three-counter closure, an exact
algebraic/non-D-finite classification, scalar formulas in the two
remaining algebraic frames, and extremal/specialization facts.
Searches on Dec. 14 did not locate these precise additions as
previous results; this is not an exhaustive priority claim.

## 2. Three-counter split

The host class Sep is Av(2413,3142). Every element other than a singleton
has a unique least direct or skew cut; a least cut of sign + or − has
a left child which is singleton or of the other sign, and an arbitrary
nonempty right child. This follows equivalently from the usual signed
Schröder tree representation by grouping the first component of
each maximal direct or skew sum separately from the others. Write
`A+B` and `A−B` for direct and skew sums, respectively, not formal
addition or subtraction.

For any four-cell point mask E, define N_E(A) to count points of A
having no other point in the quadrants indicated by E. Put
```
X = X_M
L = M ∩ {0,1}²
R = {(i−1,j−1) : (i,j) ∈ M ∩ {1,2}²}
l(A)=N_L(A),    r(A)=N_R(A)
s_ij = 1 if ij is absent from M, 0 otherwise
u_ij(E) = 1 if ij is absent from E, 0 otherwise.
```
For two nonempty children, direct inspection yields
```
X(A+B)=s_22 X(A)+s_00 X(B)+l(A)r(B)
X(A−B)=s_20 X(A)+s_02 X(B)
N_E(A+B)=u_11(E)N_E(A)+u_00(E)N_E(B)
N_E(A−B)=u_10(E)N_E(A)+u_01(E)N_E(B).
```
For a pair in a single child, all exterior points occupy just the
indicated extreme quadrant. A pair across a skew sum is decreasing.
For a pair across a direct sum, points in the first child can occupy
only {0,1}² of the pair's grid, and points in the second can occupy
only {1,2}². Emptiness is exactly the product of separate choices in
these two children (including when both can reach cell 11).
Each single point is described by the same outer-quadrant argument.
At a singleton, (X,l,r)=(0,1,1).

In particular the histogram of this triple, indexed by size and root
sign, closes under convolution over least cuts. Each size n has at most
`(C(n,2)+1)(n+1)²` candidate states per sign; the straightforward
recurrence takes O(N^10) integer arithmetic operations through size N
for a fixed mask, not enumeration of all separables.
This recurrence determines the full distribution also in the
non-D-finite cases. No simpler scalar closed form for those eleven
frames from the paper is asserted.

## 3. Complete dichotomy

Call a point mask *wide* if at least one of its two diagonals is
unshaded. If E is not wide, each of the two N_E recurrences above
keeps at most one child. Thus N_E≤1 by induction. If E is wide, a
monotone permutation of every size has N_E=n: choose increasing for
an unshaded main diagonal and decreasing for an unshaded other
diagonal. These are the exactly two cases.

### Both wide

For each n≥2 take a direct sum of monotone blocks of lengths floor(n/2)
and ceil(n/2), chosen independently for L and R as above. Every pair
across the cut qualifies. Thus X≥floor(n²/4). For fixed real t>1
the coefficient of x^n in F_M(x,t) is at least t^floor(n²/4).
A P-recursive complex sequence is bounded in absolute value by
exp(O(n log n)): solving a fixed polynomial-coefficient recurrence
for its last term bounds growth of its running maximum by a fixed
power of n at each step. Since D-finite series are P-recursive,
F_M(x,t) is not D-finite for all these specializations. If the
two-variable F_M were D-finite, in particular its x derivatives
would satisfy a nonzero ODE with coefficients in Q[x,t]. Setting
all but the finitely many exceptional t where every coefficient
vanishes produces a nonzero ODE, a contradiction. In fact F_M is
not D-finite even as a series in x over Q(t).

The two endpoint masks share only cell 11 in the original grid.
For fixed 11 unshaded, each local mask has five of eight choices
wide. For fixed 11 shaded, each has two of eight wide. Cells 02
and 20 are immaterial to this test. The total both-wide count
is 4(5²+2²)=116.

### At least one not wide

By reversal followed by complement, which sends ij to (2−i)(2−j)
and preserves the increasing pattern and the host, it suffices to
take L not wide, so l is a flag. At every subtree keep its type
(leaf,+,−), l∈{0,1}, and consider the four weights `t^(eX+wr)`
with `e,w∈{0,1}`, propagated from (e,w)=(1,0) at the whole tree.
At a direct cut they become at left and right respectively
```
(e s_22, w u_11(R)),    (e s_00, w u_00(R)+e l(A)).
```
At a skew cut they become
```
(e s_20, w u_10(R)),    (e s_02, w u_01(R)).
```
If u_00(R)=0 these stay in {0,1}². Otherwise M11 is absent,
so M00 is shaded by L not wide. Then direct-right resets e to 0,
and the invariant ew=0 (true initially and preserved on the
other edges) shows its new w≤1. In this case no state (1,1) is
required. The flag l at the parent is a deterministic function
of the children's flags by §2.

Expanding down to the leaves, the exponent is exactly the sum
of leaf w's; the leftmost leaf never acquires weight. This proves
X≤n−1. For algebraicity, introduce a series indexed by the
finitely many permitted (type,l,e,w). The leaf contribution is
`x t^w` when l=1. A nonleaf is a product of child series for
the flags and propagated weights just described, summed over
all least cuts of its type. This is a proper polynomial system:
all components have constant term zero, and the Jacobian of
(left minus right) at x=0 and at that zero solution is the
identity. The formal algebraic implicit function theorem gives
algebraic components, hence an algebraic F_M. Equivalently, work in
the extension of Q(x,t) generated by the component series. Upon
relative differentiation, the invertible Jacobian forces all the
component differentials to vanish. A finitely generated extension
of a characteristic-zero field with zero differential space is
algebraic. This proves the
remaining 396 cases.

**Joint version.** For any finite list of masks, if all are in
the algebraic branch, propagate their flags and (e,w)'s
componentwise and use the product of the leaf weights; this
proves joint algebraicity. If the list contains a quadratic
mask, all positive real parameters >1 give superfactorial
growth, so the joint distribution is not D-finite either.
Complement alone gives the same statements for underlying
pattern 21 after reflecting its mask.

## 4. Exact maxima and extremizers in the quadratic branch

Build a graph on the positions, with one undirected edge for each
increasing occurrence. If none of 00,11,22 is shaded, the identity
permutation supplies all C(n,2) possible edges, and it is alone
in doing so. If any of 00,11,22 is shaded, a triangle would have
three positions with strictly increasing values. Its first, middle
or last point would obstruct the opposite edge in one of those
shaded cells. Thus the graph is triangle-free and Mantel gives
floor(n²/4) edges at most, attained by §3. We use the equality case:
the graph is complete bipartite with balanced sides (trivial
small-size cases interpreted directly).

Suppose that 00 or 22 is shaded. If three positions alternate
A,B,A (or B,A,B) between the two sides, the three values increase
by the two cross-edges. Shading 00 obstructs the later cross-edge;
shading 22 obstructs the earlier cross-edge. Thus the sides are
two contiguous blocks, with all values ascending between blocks.
For a split a+b=n, all vertices in each block must qualify for
its point mask. For a wide point mask, this means an arbitrary
separable block when the mask is empty, decreasing when it is
nonempty and contained in {00,11}, and increasing when nonempty
and contained in {01,10}. Indeed each pair's signed diagonal is
exactly the two quadrants in which the pair's members can
obstruct each other. There is no double counting across the
two possible ordered balanced splits: if 00 shaded the first
block decreases and cannot span another direct cut; if 22
shaded the second block decreases and cannot span another cut.
Writing S_j for the number of nonempty separables of size j,
the extreme coefficient is the sum over ordered balanced
(a,b) of `g_L(a)g_R(b)`, where g_E(j)=S_j for E empty and 1
otherwise.

Now let 11 be the only shaded main-diagonal cell. Both-wide forces
01,10,12,21 unshaded, leaving only 02,20 potentially shaded in
addition to 11. Four positions alternating A,B,A,B would form a
strictly increasing path; 11 obstructs the cross-edge from the
first to the fourth. Hence there are at most three runs of sides.
Each run decreases: were two adjacent ordered points of a run
increasing, adjoining a position of the opposite side from the
preceding or following run would give three increasing positions
and obstruct the cross-edge spanning the other two. Values of
successive runs are increasing blockwise, also between runs one
and three by transitivity. Conversely, two decreasing runs in
direct sum, or three decreasing runs in direct sum with the first
and third forming one side, have exactly the indicated full
bipartite graph. For a cross-edge, an earlier point cannot exceed
the second endpoint (cell 02), and a later point cannot be
smaller than the first endpoint (cell 20), by block monotonicity.
The sides must be balanced; for n even this gives n/2 permutations
(one two-block split and n/2−1 three-block splits), and for n odd
n (two two-block splits and n−2 three-block splits, with n=1
understood on its own).

## 5. Exact specialization result at rational weights

For all masks, t=0 gives algebraicity by tracking only the three
bits (X>0,l>0,r>0); addition becomes OR and multiplication AND
in §2. Any root of unity of order b gives algebraicity by tracking
the three counters modulo b, and weighting the finitely many
final counts by the corresponding root-of-unity powers.
Least-cut recurrences in both constructions are proper finite
polynomial systems. These facts do not assert rationality.

For a both-wide M and any rational t=a/b in lowest terms, b>1,
choose a prime p dividing b. Let f_n(t)=[x^n]F_M, d its degree.
Put c_d=[t^d]f_n and c_{d-1}=[t^(d−1)]f_n. Wherever p∤c_d, the
leading term is p-adically strictly larger than all others, so
v_p(f_n(a/b))=−d v_p(b). This occurs for infinitely many even
n=2m: if there is no shaded main-diagonal cell then c_d=1;
for center-only shading c_d=m; for other diagonal shading and
no free block c_d=1; and with one free block c_d=S_m. In this
last case if p is odd, infinitely many S_m are nonzero mod p:
otherwise S(x)=sum S_m x^m is polynomial over F_p, contradicting
that its quadratic discriminant `1−6x+x²` has two different
roots over the algebraic closure (its discriminant is 32).

Here is the needed strengthening in the final case, p=2 with
one free block. Normalize by reversal/complement so R is empty.
The four possible masks are {00} plus an arbitrary subset of
{02,20}. For m≥3, n=2m, d=m², one has
```
c_d=S_m,
c_{d−1}=S_{m+1} + (1+s_02+s_20) S_{m−1}.                  (*)
```
The second coefficient is even, while v_2(S_m)=1 for every m≥2.
To see the latter, write S=x+2P and P=(x+P)S using least cuts;
mod 2 this gives P=x²/(1−x). For u=v_2(b)≥1, factor b^(-d)
from f_n(a/b). Its resulting numerator has top term of valuation
1, second term of valuation at least u+1≥2, and remaining terms
of valuation at least 2u≥2. Thus v_2(f_n(a/b))=1−du.

**Proof of (*).** The occurrence graph is bipartite because 00
implies every first endpoint is a left-to-right minimum, and
no such record can be a second endpoint. With m²−1 edges, the
two parts either have sizes m−1,m+1 and all edges, or sizes m,m
and one edge missing. All these graphs are connected for m≥3.
Orient all edges by their positions. No directed two-edge path is
possible, so one part consists of sources, one of sinks. In
the complete cases the first part is a decreasing block of the
lowest values, giving S_{m−1}+S_{m+1}.

In the near-complete case, every source is a record. Either
all sources precede all sinks, or the last source and first
sink are swapped (the only permitted position inversion).
If the source block is first, the first source has value m+1,
its tail decreases through m−1,…,1, and the exceptional sink
has value m; this is the only cross-value inversion. If that
sink is not first within the sink block then m+1, a lower source,
a greater earlier sink, m have relative order 3142. It must
therefore be first. Shading 02 would obstruct the edges from
the later sources to this sink, so there are s_02 S_{m−1}
possibilities (the prefix is separable; its remaining tail
values are above it). In the swapped-position case, the sources
have the lowest m values in decreasing order: the position-inverted pair
cannot also be value-inverted, since that would make the first sink a
left-to-right minimum. The exceptional sink before the last source
must be the smallest sink. Otherwise
an earlier source, that sink, the last source, and a smaller
later sink form 2413. Shading 20 would delete the edges from the
earlier sources into this sink, so this case gives s_20 S_{m−1}
possibilities. The stated prefixes are separable and the
suffix is an arbitrary separable block. This proves (*).

A P-recursion over Q for rational f_n can be cleared to integer
polynomial coefficients. A nonzero integer polynomial at n
has reciprocal p-adic size bounded by its ordinary absolute
size, O(n^C), and all other polynomial coefficients have
p-adic size at most 1. Thus `|f_n|_p ≤ exp(O(n log n))` for any
P-recursive sequence, contradicting either valuation above.
A recursion over C for a rational sequence would also descend to
Q: for fixed order and coefficient degree it is a homogeneous
linear system with rational entries and finitely many unknowns;
if a complex solution exists then a rational one exists.
Consequently all rational weights with b>1 are non-D-finite,
including negative nonintegers. Positive integers >1 were handled
by growth. We do not claim the status of negative integers ≤−2
or of every algebraic nonrational t in the unit disk.
In contrast every transcendental complex t is non-D-finite in
the quadratic branch: the same homogeneous-equation argument, now
about determinant polynomials in t with rational coefficients,
would turn a specialized P-recursion into one over Q(t).

## 6. The fourteen frames in the source paper

`S(x)=(1−x−sqrt(1−6x+x²))/2` counts positive-size separables.
Set `U(x)=S/(1+S)=(S+x)/2`.

| Frame | Increasing mask | Result |
|---|---|---|
| S3 | 00,02,11,20,22 | non-D-finite |
| S4 | 01,10,12,21 | non-D-finite |
| S6 | 00,02,20,22 | non-D-finite |
| S7 | 11 | non-D-finite |
| S8 | empty | non-D-finite |
| S15 | 10,12 | non-D-finite |
| S81 | 00,11,12,20 | algebraic; scalar form below |
| S85 | 00,11,20 | non-D-finite |
| S89 | 00,12,20 | non-D-finite |
| S93 | 00,20 | non-D-finite |
| S97 | 01,10,11,21 | algebraic; scalar form below |
| S101 | 01,10,21 | non-D-finite |
| S105 | 10,11 | prior algebraic form via left-to-right minima |
| S109 | 10 | non-D-finite |

### S81

Here r=1 on each host (the first point). The left marker l counts
points with 00 and 11 empty, so it vanishes for a direct sum and
adds for a skew sum. The statistic X satisfies X(A+B)=X(A)+l(A),
X(A−B)=X(B). Let `H=H(x,t,u)` mark X by t and l by u on all
positive-size hosts; let P(x,t) and K(x,t,u) mark the direct
and skew types. Put `P_0=(S−x)/2`. Least cuts give
```
H=xu+P+K,       K=(xu+P_0)H,       P=S(xt+K(x,t,t)).
```
The right factor S in the last relation is unweighted. Solving gives
```
P= Sxt/[1−(1+S)(xt+P_0)],     F_81=H(x,t,1)=(1+S)(x+P).
```
In particular
```
F_81(x,t)= S(1−S)+S t U/(1−t U).
[t^0]F_81=x(1+S),   [t^k]F_81=S U^k for k≥1.
```
For a uniform size-n host the count converges in law as n→∞.
With `s=√2−1`, `u=s/(1+s)`, its limiting probabilities are
```
p_0=1−2s,     p_k=u^k(1+k/(1+s)), k≥1.
```
Indeed the dominant square-root singularity of S occurs at
`ρ=3−2√2`. Writing each coefficient series as a function h(S),
standard square-root transfer gives coefficient ratio h'(s)
against S. This is uniform for t in a neighborhood of 1 since
`|U(x)|≤U(ρ)<1` on |x|≤ρ, giving tightness and exponential
moments as well.

### S97

Now r=1 (the minimum), and l(A)=1 exactly when the last point
of A is its maximum. So X adds in a skew split, and is additive
plus l(A) in a direct one. The canonical direct left child
is a singleton or a skew sum, the latter having l=0. For type
series P,K and total F, this gives
```
P=(xt+K)F,      K=(x+P)F,      F=x+P+K.
```
Thus `F²+(xt−1)F+x=0` on the zero-constant branch. Since
`F=x(1+tF)/(1−F)`, Lagrange inversion gives, 0≤k≤n−1,
```
[x^n t^k]F = (1/n) binom(n,k) binom(2n−k−2,n−k−1).
```
The coefficient is zero outside the indicated range.
Here the limiting normal law has centering
`(1−1/√2)n+O(1)` and variance `n/(4√2)+O(1)`.
Indeed the dominant discriminant root
`ρ(t)=(1+√(1+t))^(−2)` is simple, separated from the second
root, uniformly in a complex neighborhood of t=1. Square-root
transfer gives normalized mgf `c(e^v)/c(1)`
times `(ρ(1)/ρ(e^v))^n(1+O(n^−1))` there. Differentiating
`−log ρ(t)` with t d/dt gives `1−1/√(1+t)`; a second
application at t=1 gives `1/(4√2)`. Taylor expansion at
v proportional to n^(-1/2) yields convergence to the standard
normal after centering and scaling.

### S105, to identify the prior case

A second endpoint counts once, exactly if some earlier point is
smaller: take the last such earlier point. This is the identity
credited by trureturing. An equivalent compact equation, allowing
direct comparison without t inverses, is
```
A=S(xt),       A F²+[(1+A)x−1]F+(1+A)x=0.
```
Indeed the nonrecord statistic increases by |B| in a direct sum,
in addition to nonrecords in A, and adds in a skew sum. Hence
P=(x+K)A, K=(x+P)F, F=x+P+K; eliminate. Novelty is not claimed
for this distribution.

## 7. Reproducibility and limits

`verify_mesh.cpp` computes literal mesh scores for every mask
through size 10 independently of the three-counter formulas, and
checks the host list against every ordinary permutation through
size 8 using the literal forbidden classical patterns. It then
checks exact top and relevant second coefficients in all quadratic
masks, upper bounds in all masks, full distribution vectors for
the 14 three-counter recurrences and the two new scalar formulas.
Finite checking is supplementary; all-size claims use the proofs
above. No heavy search, specialized package, or external
computation is required. Paths that do not suffice for this
classification: the known full histograms alone do not imply
algebraicity, and monotone witnesses alone cannot see the
one-bounded-endpoint cases. For t<1, coefficient positivity
by itself supplies no superfactorial lower bound; the exact
leading-degree and modulo-4 argument handles rational weights.

