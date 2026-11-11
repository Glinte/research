# Exponential interval complexity in every nested tower order

**Result.** Group Catalan states into two levels of the exact sweep tower.
Allow arbitrary ordering of the smaller bases and arbitrary, independently
chosen phase permutations in every column at both levels. In **every** such
ordering, the ordinary sweep needs exponentially many explicit interval
translations/reflections. A direct piecewise-affine representation with
arbitrary slopes also needs exponentially many pieces.

This rejects a substantial family of possible inputs to the earlier
[interval-pairing orbit counter](interval-pairing-proposal.md). Its bound
does not depend on choosing a natural, lexicographic, or poorly optimized
order. It persists even if an oracle chooses every allowed local ordering.
Splitting the sweep into any number of interval-isometry factors does not
reduce their total explicit piece count below the same exponential scale.

This is a full-domain representation theorem. It does **not** prove that
the canonical root period is exponential, that every interval-orbit
description must factor the sweep, or that the original count requires
exponential computation. Noncontiguous representations, algebraic rules
between different towers, and root-specific algorithms are outside its
scope. The main counting goal remains open.

The subsequent [canonical restriction](canonical-tower-restriction.md)
sharpens that qualification: after restricting to the root orbit and
renumbering its states, a member of this same ordering family has only
two pieces at every width. The root uses at most one selected outer
column per parent group. Constructing its coordinate map remains an
unsolved efficiency question; this full-domain theorem cannot supply
an exponential representation-size bound for that restriction.

## 1. The tower and the whole class of allowed orders

Use the [proved boundary induction](boundary-word-induction.md): for
y=(a,z) in C_m,

```
D(y,t) = (a+1-t, J^t(0,z)),     0 <= t <= a,
B(y)   = D(y,0),
F(y)   = P E(y).
```

Here A is the ordinary sweep, J(x)=A(x+e_0), E(a,z)=J^a(0,z), and
P(a,z)=(a,A(z)). The tower partitions C_(m+1), with

```
A D(y,t) = D(y,t+1)                 if t < a,
A D(y,a) = B(F(y)).
```

At physical width n, choose any permutation of C_(n-2). For each base v,
list its lower states D(v,u) in any order, 0<=u<=v_0. For each of those
states y, list its outer tower D(y,t) in any order, 0<=t<=y_0. Concatenate
these lists. The only requirements are that each outer column is
contiguous and that all columns belonging to the same v are contiguous.

Every phase permutation can depend on the entire base state and on n.
Different columns may have different orders. In particular, all rankings
obtained by arbitrarily permuting children throughout the recursive tower
hierarchy belong to this class. The base order at width n-2 need not itself
respect any hierarchy or be efficiently computable.

Let C_n denote the Catalan number. For n>=6 define

```
L_n = C_(n-1) - 4 C_(n-2) + 3 C_(n-3)
    = 3/(n-3) * binom(2n-6, n-6).
```

**Theorem 1.** In every order just described, A_n requires at least
L_n+1 disjoint contiguous translation/reflection pieces. Moreover,

```
L_n / C_n -> 3/64.
```

Thus the number of pieces is Omega(C_n), unconditionally.

## 2. A column-image argument independent of all the ordering choices

For a lower state y, let T_y be its entire outer tower, viewed as an
interval in the chosen rank order. The tower identity gives the set equality

```
A(T_y) = (T_y \ {B(y)}) union {B(F(y))}.                 (1)
```

Only the top tower state can exit. This is true even when the phases inside
T_y are permuted arbitrarily.

Now fix v=(a,b,z) in C_(n-2), and consider its a positive inner phases

```
y_u = D(v,u),       1 <= u <= a.
```

Their F-images all have the **same first coordinate**, b+2. Indeed the
first injection into (0,b,z) sets its head to b+1, and subsequent injections
preserve that positive head. Thus (y_u)_1=b+1. The first coordinate of
E(x) is x_1+1: the first injection sets it, and later injections keep it.
P preserves the first coordinate, proving

```
(F(y_u))_0 = b+2        for every positive inner phase u.     (2)
```

The a+1 lower states D(v,u), including phase zero, have pairwise distinct
heads a+1-u. Consequently at most **one** positive-phase F-image can belong
to this same lower group. F is a permutation, so two distinct images cannot
both equal its unique state of head b+2.

At most two source columns lie at the two ends of the v group. Therefore
at least max(a-3,0) positive-phase source columns are strictly inside that
group and have F(y) outside it. Call them separated columns.

For a separated column T_y, both neighboring columns still belong to its
v group, whereas B(F(y)) lies outside the entire group. Hence its rank is
not adjacent to any rank in T_y. In the arbitrary ordering inside T_y,
choose a pair of adjacent inputs containing its top tower state. Their
images consist of B(F(y)) and a point inside T_y, so the image difference
has absolute value greater than one. No translation or reflection piece
can contain both inputs.

This supplies a forced internal cut in each separated column. The columns
are disjoint, so the cuts are distinct, regardless of all phase and base
order choices.

## 3. Counting the forced cuts

Summing the preceding bound over v in C_(n-2) gives

```
sum_v max(v_0-3,0) = L_n.                              (3)
```

One direct derivation uses the standard rooted-tree decomposition of a
Catalan state. If C(x)=1+x C(x)^2, the generating function for states
whose head is a is (x C(x))^a. Therefore

```
sum_(a>=4) (a-3) (x C(x))^a = x^4 C(x)^6,
```

since 1/(1-x C(x))=C(x). At size m=n-2 the coefficient is
[x^(n-6)] C(x)^6, giving the binomial expression for L_n.
Alternatively, the tower identity sums head+1 to C_(m+1), and the
numbers of states with heads one and two both equal C_(m-1). Correcting
sum_v(v_0-3) at those two head values gives
C_(m+1)-4C_m+3C_(m-1).

The Catalan ratio C_(n-j)/C_n tends to 4^-j, so (3) has limiting ratio
3/64 to the full domain. L_n forced cuts require L_n+1 pieces, proving
Theorem 1. No canonical orbit length enters the argument.

## 4. Arbitrary slopes do not rescue a direct affine chart

For n>=8 put

```
K_n = 4/(n-4) * binom(2n-8, n-8).
```

**Theorem 2.** A direct representation of A_n by affine functions on
disjoint contiguous rank intervals needs at least K_n+1 pieces in every
allowed order, even with arbitrary slopes and intercepts. Furthermore,
K_n/C_n tends to 1/64.

Among the separated columns in the proof above, discard those with
y_0<=2. There are at most two such inner phases per base v, leaving at
least max(a-5,0) columns with y_0>=3. Each such column has at least four
consecutive ranks. Its image (1) contains every one of those ranks except
one, together with the separated external rank B(F(y)).

An interval of at least four integers with one point removed still
contains two consecutive integers. If A were affine on the entire input
column, its slope would be an integer, because adjacent integer inputs
have integer images. All image differences would be multiples of that
slope. The consecutive image pair forces slope +1 or -1. But such a map
has a contiguous image, contradicting the separated external point in
(1). Thus each remaining column requires an internal affine-piece cut.

The same generating-function calculation gives

```
sum_v max(v_0-5,0) = [x^(n-8)] C(x)^8 = K_n.
```

The displayed binomial formula proves the limiting ratio 1/64.
This corollary concerns **direct** affine charts. Products of arbitrary
slope maps can fragment much more quickly; the next additive factor
bound is specific to translations and reflections.

## 5. Factoring into interval isometries cannot hide the cost

Let p(f) be the minimum number of disjoint contiguous isometry pieces of
a permutation f of an integer interval. For two such permutations,

```
p(g f) <= p(f) + p(g) - 1.                             (4)
```

To see this, start with a p(f)-piece partition. Its image pieces are
disjoint intervals partitioning the target. Each of the p(g)-1 domain
boundaries of g is either already between two of these image intervals,
or splits exactly one. In the latter case its preimage creates one
additional cut inside one f piece. The composition on every refined
piece is again an isometry. This proves (4), including reflections.

Consequently any factorization A=f_k ... f_1 in a permitted tower order
obeys

```
sum_i p(f_i) >= L_n + k.                               (5)
```

In particular, the existing two-reversor construction A=V U needs total
piece count at least L_n+2. Allowing more factors does not make the
explicit input subexponential. The bound applies even to an optimally
chosen factorization, as long as every factor uses this same rank order
and is represented by explicit contiguous isometry pieces.

This blocks this family of presentations to the standard interval-pairing
algorithm; it does not refute that algorithm. Nor does it cover unrelated
pairings that preserve the root orbit without factoring A, uncharged
changes of rank between factors, or implicitly encoded families of pieces
with a separately proved counting procedure.

## 6. The order itself is cheap to construct

The natural member of the class recursively orders bases and increases
each tower phase. It admits polynomial-time rank/unrank independent of
orbit enumeration; the lower bound is not caused by an expensive codec.

Starting from the width-one head h=1, an insertion with phase t changes
the head to h+1-t, with 0<=t<=h. Define completion counts

```
Q(h,0) = 1,
Q(h,l) = sum_(j=1)^(h+1) Q(j,l-1).
```

In particular Q(1,n-1)=C_n. Inverse injection recovers the insertion phases
of a supplied state. The Q table counts all earlier phase choices during
ranking, and permits the reverse choices during unranking. There are
O(n^2) relevant table entries and O(n^3) elementary arithmetic/gate
operations in this straightforward implementation, with O(n)-bit counts.
Neither procedure traverses a cycle or builds the Catalan domain.

## 7. Verification and research decision

The [implementation](tower_interval_obstruction.py) provides the codec,
local witnesses for arbitrary phase orders, closed bounds, and explicit
finite diagnostics. The [audit](tower_interval_audit.py) checks 49 orders
at widths 4--10: natural orders, simultaneous reversals, and independent
random permutations at both levels and of the bases. It enumerates
165,935 domain states in total; this is charged diagnostic work, not a
fast counting algorithm.

| Width | Domain | Isometry pieces in natural order | Affine pieces in natural order |
|---:|---:|---:|---:|
| 6 | 132 | 76 | 57 |
| 7 | 429 | 248 | 186 |
| 8 | 1,430 | 838 | 626 |
| 9 | 4,862 | 2,834 | 2,120 |
| 10 | 16,796 | 9,656 | 7,255 |

The theorem covers **all** allowed orders; these sampled permutations
only check the implementation. Tests also exhaust small base permutations,
all pairs of permutations on four points for (4), and all permutations
on seven points against an independent affine-partition dynamic program.
Rank/unrank checks at widths 32, 64, and 128 construct individual states
without a full-domain table.

```
python -m unittest test_tower_interval_obstruction -v
python tower_interval_audit.py --output results/tower-interval-obstruction.json
```

Do not spend the next round searching for a better local ordering within
these tower groups or optimizing their explicit interval fragments.
The obstruction already permits optimal choices. Further work on the
tower must supply arithmetic transformations across different columns,
a noncontiguous representation with a proved evaluator, or a restriction
specific to the canonical root. The existing boundary compiler supplies
some such identities but still does not control interior powers or their
iterated construction cost. No complete subexponential counter follows.
