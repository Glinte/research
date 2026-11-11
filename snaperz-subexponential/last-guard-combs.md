# An exact growing-width family for one guarded whirl

Let Q_n apply ordinary inverse whirls at gates 0,...,n-3 and the
Snaperz gate at n-2. The earlier guard atlas observed a root period
2n-1. There is a much larger uniformly solvable family.

**Theorem.** For n>=3 and any binary word b of length n-3, put

    a=n-sum(b),         X(b)=(a,b,0,0).

The primitive Q_n period of X(b) is exactly 2n-1. Its root-anchored
terminal-bit word, including the source at time zero, is

    00 1^(a-1) 0^(2n-a-2).                              (1)

The different b give distinct cycles. Thus this construction describes
exactly (2n-1)2^(n-3) states in 2^(n-3) indexed cycles. It gives exact
polynomial-time membership, orbit phase, arbitrary-time endpoint, and
terminal-count queries for their union. It is not asserted that this
union contains every cycle of period 2n-1.

This is a result for a modified model. The actual canonical Snaperz
orbit already leaves the union at width six. The original counting goal
remains open; the theorem does not assign physical Snaperz pulse counts
to Q_n cycles.

## 1. Ordinary rotation followed by one leaf slide

The [guard-band theorem](guard-band-map.md) proves that the ordinary
whirling sweep O acts on the Dyck contour word by

    U P D R -> P U R D.

It moves the root corner across the first edge of a plane tree. The
final ordinary whirl commutes with its guard, so

    Q_n = S_(n-2) O.

The last guard exchanges suffixes DDUD and DUDD. In tree language it
has two inverse cases:

* If the final root child is a leaf and the preceding child is not a
  leaf, move that final leaf under the preceding child, as its last child.
* If the final root child has at least two children and its last child
  is a leaf, move that leaf out to become the final child of the root.

It is inactive in the other cases. The two cases are disjoint. This
is a statement about the actual cyclic order, not an unordered-tree
replacement. All of the following steps use this local rule.

## 2. A contour traversal that restores an arbitrary comb

Put k=a-2>=1. Since b has k-1 zeros, it uniquely specifies nonnegative
integers ell_0,...,ell_(k-1) by

    b=1^ell_(k-1) 0 1^ell_(k-2) ... 0 1^ell_0.

Let V be the rooted plane tree with a leftmost spine

    v_0 -> v_1 -> ... -> v_k

and ell_i additional leaf children after the spine child at v_i.
It has k+sum ell_i=n-2 edges. The Dyck word of X(b) is obtained by
putting a two-edge stem r--s--v_0 above V. These trees come from the
contour encoding, rather than directly interpreting the occupancies
as this tree's preorder outdegrees.

**Prelude, two steps.** The first rotation moves the root from r to s.
The guard slides the old root leaf r under v_0, after its existing
children. The second rotation moves the root from s to v_0. The final
two children are now the leaves r and s, so the guard does nothing.
The root v_0 has child list

    v_1, its original ell_0 leaves, r, s.

**Descent, k steps.** Follow the original leftmost spine to v_k. At
each step the guard transports the last leaf s from the old root to
the new root, as its final child. The old root has another child besides
the traversed edge and s: at v_0 this is r, and later it is the preceding
spine vertex. Thus the outward leaf-slide case is always legal.
At v_k the child list is (v_(k-1),s).

**Return traversal.** The next rotation returns to v_(k-1). Its last
child v_k now has the sole child s, so the guard is inactive. More
generally, on returning to v_i there is a final nonleaf child v_(i+1),
whose accumulated subtree contains all previously processed descendants.
Before that child are the unvisited original ell_i leaves and the
edge toward the preceding spine vertex (or the extra leaf r at v_0).

Visit each original side leaf w and return, using two Q steps. At w
the guard is inactive, since the old root's last child is nonleaf.
On returning to v_i the guard moves w under v_(i+1), as its last child.
This affects an already traversed edge behind the moving root. The
remaining contour order is unchanged. After all ell_i such excursions,
v_i has just its preceding neighbor and the nonleaf child v_(i+1).
Moving up the spine therefore leaves the guard inactive and establishes
the same configuration at the next vertex.

At v_0, after all its original side leaves have moved under v_1, the
next unvisited edge leads to r. Make this one final rotation. The root
is again r, with stem r--v_0--v_1. The new lower spine is

    v_1 -> v_2 -> ... -> v_k -> s.

Its side-leaf groups are exactly ell_0,...,ell_(k-1) in the same order:
each old group at v_i has moved under v_(i+1). The rooted ordered tree,
and hence its occupancy word, is exactly X(b) again.

The total elapsed time is

    2 + k + k + 2 sum ell_i + 1 = 2n-1.                (2)

This argument treats arbitrary group sizes and arbitrary spine length.
It does not infer a uniform identity from a finite list of binary words.

## 3. The terminal word proves primitivity and separates the cycles

The terminal coordinate is one precisely when the last root child is
a leaf. It is zero in the two prelude source states. From time two
through the arrival at v_k, the final child is the transported leaf s.
This gives k+1=a-1 consecutive ones. Throughout the return traversal,
the final child is nonleaf: at a side leaf its parent remains nonleaf,
and after a side leaf returns the guard moves it into the accumulated
subtree. The final stem state also ends in zero. This proves (1).

Viewed cyclically, (1) has exactly one transition from zero to one.
Both symbols occur. It therefore cannot be a proper power of a shorter
cyclic word. Any earlier state return would force such a shorter
terminal period, so the state period in (2) is primitive.

If two displayed sources lay on the same Q cycle, their one-counts
would agree, giving the same a. Their anchored words (1) would then
agree without a phase shift. Primitivity forces their phase difference
to be zero, so the sources, and b, would be identical. This proves the
cycle census without assuming membership can be decided for free.

At fixed a there are binom(n-3,a-3) disjoint cycles with identical
anchored terminal histories. Thus terminal observation alone does not
recover the binary cycle label, even in this tractable family.

## 4. Exact membership and powers with charged construction

An arbitrary Catalan state belongs to the certified union if and only
if its first 2n-1 successive Q states include a source of the form
(a,b,0,0) with b binary. If it does, the phase is minus the first hitting
time modulo 2n-1. If it does not, it lies outside the union. Invertibility
and the theorem justify both directions. At most 2n-2 sweeps suffice;
the routine neither enumerates 2^(n-3) labels nor waits for an unknown
cycle to close.

For a source with head a, write t=q(2n-1)+r, 0<=r<2n-1. The terminal
count on the half-open interval [0,t) is exactly

    V_a(t)=q(a-1)+max(0,min(r,a+1)-2).                  (3)

At a supplied phase s, use V_a(s+t)-V_a(s). For the endpoint reduce
s+t modulo 2n-1 and execute at most 2n-2 source sweeps. The implementation
uses the linear-word contour formula, so membership and endpoint work
are O(n^2) word-symbol operations, plus arithmetic polynomial in n and
the bit length of t. Time and output-count integers retain their actual
bit costs. This is a fast power query for the stated union, not a claim
about the other Q cycles.

The implementation is [last_guard_combs.py](last_guard_combs.py). It
returns an explicit outside-class status when the input is not certified.
Its returned counts are modified-system terminal visits; there is no
original physical-pulse field.

## 5. The direct canonical bridge fails

For the original sweep A, independent local gates give

    A_6^6(6,0,0,0,0,0) = (2,0,2,0,2,0).

The states at times zero through five belong to the certified Q family,
but this state does not. Its primitive Q period is 22, whereas every
certified width-six cycle has period 11. Thus covering this family alone
cannot cover every state visited by the original canonical dynamics.
Even membership would not identify A's clock with Q's clock; a reduction
would have to preserve the dynamics and readouts as well.

This closes the proposed direct-coverage test. The result is retained as
a uniform theorem for a modified model, not a reason to catalogue further
Q cycle classes without a concrete canonical connection.

## 6. Independent verification

Six stdlib unittest tests pass. The bounded
[audit](last_guard_combs_audit.py), with its
[saved report](results/last-guard-combs.json), uses local ordinary whirls
and the final Snaperz gate, independently of the production contour code.
It checks all 1,023 binary source cycles through width twelve, including
primitive periods, complete terminal words, and disjointness. It checks
the contour formula on all 6,917 Catalan states of widths one through nine,
and membership and phase on every such state of width at least three.

Every source cycle receives a query with a 1,001-bit time at a nonzero
phase. Larger controls use widths 64, 257 and 1,000. The width-1,000 query
uses 2,038 modified sweeps, within the proved bound 4n-4. Its reference
period and remainder are replayed independently; the huge trajectory is
not simulated. The audit also checks the canonical escape above.

The report separates membership and query construction from independent
validation, which uses 31,081 modified reference sweeps and six original
Snaperz sweeps. The ledgers count sweeps and symbol lengths, not actual
bit operations. Four source hashes make the finite checks reproducible.
These checks validate the implementations; the arbitrary-width theorem
rests on the contour traversal proof above.
