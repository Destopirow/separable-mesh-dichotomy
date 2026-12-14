# Supplement: exact maxima for the 396 algebraic masks

This supplements SEPARABLE_MESH.md without changing the frozen main
package. Notation, sign conventions and prior-art scope are as there.

Let m_j(M) be the maximum number of occurrences of the increasing
two-point mesh pattern with mask M in a separable permutation of
length j. The **algebraic** branch (at least one of L,R not wide)
has exactly the following profiles for positive n:

| Criterion | m_n(M) | Masks |
|---|---|---:|
| m_3=2 | n−1 | 252 |
| m_3≤1, m_4=2 | floor(n/2) | 48 |
| m_4≤1 and at least one cell unshaded | 1 for n≥2, 0 for n=1 | 95 |
| all nine cells shaded | 1 at n=2, 0 otherwise | 1 |

Thus together with the main proof, m_n is known exactly for all 512
masks and all n. The small cardinalities in the table are checked by
`python3 verify_linear_groups.py`, which reads literal occurrences
on the six permutations of length 3 and the 22 separables of length 4.
No continuation of a sampled sequence is used in the proof.

## 1. The branch m_3=2

We know m_n≤n−1. With two edges on three positions, either the edges
make a directed path (direction is increasing index), a star with its
source first, or its reversal/complement. A path uses 123, its edges
are the two adjacent pairs, and it forces both 00 and 22 unshaded.
Then the identity of length n supplies its n−1 adjacent pairs,
whose only possible occupied cells are 00 and 22.

For a star with first vertex as source, its three-point pattern is
123 or 132. In the 123 case, the far endpoint witnesses that 22 is
unshaded and the middle point witnesses that 11 is unshaded. So
the identity again supplies n−1 occurrences, all pairs starting
at its first point. In the 132 case, the other two points
respectively imply 12 and 21 are unshaded. The direct sum of a
singleton and a decreasing sequence of length n−1 then supplies
every cross-pair. Reversal/complement handles a last vertex as
sink. These constructions cover n≥2; n=1 is clear.

## 2. The matching branch

Deleting points other than a pair's endpoints cannot destroy its
occurrence. If two edges shared a vertex, restricting to their
three vertices would give two occurrences, contrary to m_3≤1.
Thus the occurrence graph is a matching and has at most floor(n/2)
edges. Also neither endpoint mask is wide: a wide mask would
allow two occurrences in a direct sum of a suitable monotone
two-point block and a singleton on its other side.

If 00 and 22 are both unshaded, concatenate floor(n/2) copies of
12 by direct sums; if 02 and 20 are both unshaded, do so by skew
sums. All inner block pairs survive, regardless of the possible
extra singleton needed at odd size.

Suppose neither pair of corners is available. In a four-point
witness with two disjoint occurrences consider a top direct
or skew cut. The two edges cannot both lie in the same child.
If each lies within a different child, that cut would require
one of the two opposite corner pairs unshaded. If both cross
the split, both endpoint counters are at most one, so at most
one cross-pair is possible. Hence exactly one edge crosses a
direct cut, and the other is internal; the children have sizes
3 and 1. By reversal/complement place the three-point child A
first. Then M22 is unshaded (the interior occurrence survives),
and M00 is shaded (the opposite pair is not available). The
left flag l(A)=1, and its unique flagged point is not used
by the internal occurrence.

A cannot be direct-decomposable. Indeed at a direct cut A=C+D,
M00 shaded implies l(A)=u_11(L)l(C); hence the unique flag
comes from C. If an internal edge crosses A's cut, it uses
that same point, a contradiction. If the internal edge does
not cross then it must lie in C because M00 is shaded. Thus C
is the increasing pair 12 and D is a singleton; but then
l(C)=1 and r(D)=1, forcing a cross-edge after all. So A is
a skew sum of the increasing pair and a singleton in one of
the two orders. Its unique point qualifying for l is precisely
that singleton. The proof has identified a two-leaf context:
replace that increasing pair in A with any nonempty separable
τ, obtaining A'. The singleton in A' still qualifies for l
because every point of τ occupies the same unshaded quadrant
relative to it. The unchanged skew corner leaves X(A')=X(τ).
Consequently X(A'+1)=X(τ)+1 because the added right singleton
gives r=1 and 22 is unshaded. Iteration from size 1 (zero
occurrences) or size 2 (one) attains floor(n/2) at all sizes.

## 3. The remaining bounded branch

For n≥4, two edges with disjoint endpoints would give two at
size 4. Two edges with shared endpoints would use three points;
adjoin any fourth point, still preserving both. Separable
permutations are closed under taking patterns. Thus m_4≤1
forces at most one occurrence for n≥4. At n=3, §1 rules out
two occurrences, since they would imply m_4=3. For n=2 the one increasing pair
always qualifies. If a cell is unshaded, take the two
selected points and a third point in that cell (one of the
six three-point order types). Inflate that third point to
a monotone interval of length n−2, which leaves the selected
pair an occurrence and remains separable. This attains one
for all n≥3. If every cell is shaded, any third point blocks
a given pair, so only size 2 can have a positive count.

## 4. Extremal and fixed-deficit sequences are algebraic in this branch

Write F(x,t) for the algebraic series of the main result.
For the m_n=n−1 group, F(xz,z^(−1)) has only nonnegative
z-exponents; at deficit d=m_n−X, exponent n−X is d+1.
For m_n=floor(n/2), consider F(xz,z^(−2)); its exponent n−2X
is 2d for even n and 2d+1 for odd n. By reading the indicated
fixed coefficient(s) in z, the size series for every fixed
deficit, including top, is algebraic. Indeed the substitution
preserves the polynomial relation, and fixed z coefficients
are derivatives at zero divided by a factorial. Derivatives
of algebraic functions in characteristic zero are algebraic.
Specialization at z=0 preserves algebraicity for these series:
clear denominators in a nonzero polynomial relation over
Q[x,z], divide out the common maximal z-power of its
coefficient polynomials, and then set z=0. In the bounded
case, fixed occurrence coefficients of F suffice, with
the finitely many exceptional sizes handled separately.
One could also keep the masks' finite grammar and add
these bounded-deficit constraints explicitly.

## 5. Exact shapes of the S81 and S97 distributions

The main formulas also make two qualitative summaries exact.
For S81, `[t^1]F=S U=(S−x)/2`, so for n≥2 the one-occurrence
coefficient is S_n/2 and the zero-occurrence coefficient is
S_{n−1}. Prepending a singleton by direct or skew sum gives
disjoint injections, so S_n≥2 S_{n−1}, with strictness for
n≥3 (e.g. there is a permutation starting with neither 1
nor n). For k≥1 the difference between the k and k+1
coefficients is `[x^n] S U^k(1−U)=[x^n]U^{k+1}`;
it is strictly positive whenever n≥k+1. Thus S81 is
unimodal with a unique mode at 1 for n≥3 and a tie at n=2.

For S97, consecutive coefficient ratio at size n is
```
a_{n,k+1}/a_{n,k} = [(n−k)/(k+1)] [(n−k−1)/(2n−k−2)].
```
Both factors are strictly decreasing in k, giving strict
log-concavity. For n≥2 the ratio is at least one exactly
for `k≤ n−1−sqrt(n(n−1)/2)`. The mode is the ceiling of
the latter number, with an additional mode one greater
when the latter is integral. Equivalently, two modes
occur exactly when n(n−1)/2 is a square (n≥2).

