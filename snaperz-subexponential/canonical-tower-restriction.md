# The canonical orbit escapes the full-domain tower obstruction

**Result.** The canonical root cycle occupies at most one outer column in
each parent tower group. Consequently, after restricting to that cycle,
an ordering from the same nested-tower family can represent the sweep
with just **two** interval pieces, for every n>=4.

This sharply limits the preceding [full-domain theorem](tower-interval-obstruction.md):
its exponential cut mechanism is entirely absent on the canonical root
cycle. It is not merely weaker by a constant factor. The two results are
consistent because the new order filters out states outside that cycle
and renumbers the surviving states consecutively.

Abstractly, any single cycle can be numbered chronologically to obtain
two pieces. The substantive point here is that this numbering extends
to the specific nested-tower ordering class whose full-domain members
all have exponential interval complexity.

The ordering's existence is **not** an efficient construction. The
implemented root rank/unrank map is built by traversing a smaller return
cycle, and its construction performs exactly p_n-1 lower-dimensional
sweeps. The small final action therefore gives no asymptotic speedup.
It does show that a representation-size argument for these root-specific
orders cannot establish the missing computational lower bound.

## 1. A polynomially recognizable invariant union

Keep the notation of [boundary induction](boundary-word-induction.md):

```
B(w)=(w_0+1,0,w_tail),   C(w)=(1,w),
P(w_0,w_tail)=(w_0,A(w_tail)),
E(w_0,w_tail)=J^(w_0)(0,w_tail),
F=P E,
D(y,t)=(y_0+1-t,J^t(0,y_tail)),   0<=t<=y_0.
```

The full A tower has base map F and column height y_0+1. Products in the
following identities have the usual right-to-left function convention.
The previously proved boundary rules imply

```
F B²(w)   = C B(P E P²(w)),
F C B(w)  = B²(P²(w)).                                  (1)
```

For example, use P B=B P, E B=C E P, P C=C A, and A C=B P to obtain
the first identity. The second uses E C=B P followed by P B=B P twice.
Every lower operator on the right is a permutation. Hence

```
Y_n = B²(C_(n-3)) union C B(C_(n-3))
```

is F-invariant. It contains the lower root R_(n-1). Its suspension

```
K_n = {D(y,t): y in Y_n, 0<=t<=y_0}                      (2)
```

is therefore A-invariant and contains R_n. Every canonical phase belongs
to K_n. This is an invariant **superset**, not a characterization of the
root cycle; already at width six K_6 has 34 states and the root period
is only 14.

The size of (2) follows directly from the column heights:

```
|K_n| = sum_(w in C_(n-3)) [(w_0+3)+2]
      = C_(n-2)+4 C_(n-3).                              (3)
```

Thus K_n itself is still exponential, with |K_n|/C_n tending to 1/8.
Recognizing this invariant union alone does not bound the root period
subexponentially. Its invariance is a repackaging of the known
three-coordinate return identities, not a new deeper reduction.

The later [cubic invariant search](cubic-boolean-invariants.md) gives an
equivalent membership test using just the first four coordinates of a
valid Catalan state: K_n is the common zero set of the known color chi and
an explicit second bit eta. This is the same domain, with the same size
and return law. It does not characterize the root cycle inside that domain.

## 2. Exactly one selected column per parent

Decode y in Y_n one more tower level. For y=B²(w), its parent is B(w)
and its inner phase is zero. For y=C B(w), use

```
C(z)=D(E^-1(z), (E^-1(z))_0),
E^-1 B(w)=C(P^-1(w)).
```

Its parent is C(P^-1(w)), with inner phase one. The two kinds of parent
are disjoint: the first has head at least two and second coordinate zero;
the second has head one. Both parameterizations are injective.

Therefore the projection from Y_n to its parent bases is a bijection onto

```
V_n = B(C_(n-3)) union C(C_(n-3)).                       (4)
```

Each parent group contains precisely one outer column from K_n. In
particular, the canonical cycle never contains two distinct outer columns
from the same parent group. The separated-column argument in the full-domain
theorem needs several surviving columns in a parent group, so it supplies
no ordering-independent forced cut here.

The selected outer column and its height are explicit:

| Parent | Selected lower base y | Physical column height |
|---|---|---:|
| B(w) | B²(w) | w_0+3 |
| C(w) | C B(P(w)) | 2 |

Two polynomial tower decodings recognize membership in K_n: the parent
must lie in B or C, and the recovered inner phase must respectively be
zero or one. No orbit enumeration is needed for this test. It does not
decide membership in the canonical cycle within K_n.

## 3. The induced parent map and the compatible two-piece root order

At an outer-column return, the parent changes by

```
T(B(w)) = C(E P²(w)),       duration w_0+3,
T(C(w)) = B(P³(w)),         duration 2.                   (5)
```

These formulas follow from (1) and the parent projection. T is a
permutation of V_n, alternating its B and C copies. Its first return
to B acts on w by P³ E P² and has physical weight w_0+5. This is exactly
the previously known three-coordinate reduction in raw coordinates.

Start T at the parent root R_(n-2). Its distinct visited parents each
specify one whole physical A column. Summing the column heights over one
primitive T lap gives p_n. No physical root encounter can be hidden inside
one of these columns, whose nonzero phases have positive suffix head.

Now order the visited parents chronologically along this T cycle, then
place any unvisited parents afterward. This is an allowed base ordering
at width n-2. Keep each selected outer column in increasing physical
phase order. Complete every other local ordering arbitrarily. After
restricting the resulting full nested-tower order to the canonical root
cycle, the ranks are precisely physical times 0,...,p_n-1. Consequently

```
A(t)=t+1      for 0<=t<p_n-1,
A(p_n-1)=0.                                            (6)
```

This uses two interval translations. It does not contradict exponential
fragmentation of A on the **unfiltered** full rank interval: discarded
columns leave gaps there. Renumbering the root cycle requires knowing
which columns belong to it and in what order they occur.

The usual root-cycle reflections also have constant descriptions in
these coordinates: U(t)=-t mod p_n and V(t)=1-t mod p_n each use at most
two reflection pieces, and A=V U. When p_n is even, the physical midpoint
is obtained by unranking p_n/2. The description of (6) itself already
contains the unknown period.

Thus small action size exists for every canonical width within this
ordering family. Finding a short, efficiently constructible membership
and coordinate map is a separate requirement **for this approach**.
A counting algorithm need not solve the stronger full rank/unrank task.

## 4. A complete constructor with its unsatisfactory exact cost

[canonical_tower_restriction.py](canonical_tower_restriction.py) constructs
the root order by explicitly traversing (5). It stores each parent and
its cumulative physical offset. Ranking a supplied state performs two
tower decodings and a dictionary lookup. Unranking uses a binary search
among cumulative offsets followed by a bounded tower encoding. These
operations recover the complete physical state, not just the head.

The primitive period, midpoint bit, and pulse count are all exact once
construction finishes. A parent-state budget returns an incomplete
result with no guessed period. Both the constructor and midpoint access
carry operation ledgers. The two-piece count is reported alongside the
number of stored parent states, never as a substitute for it.

There is an exact cost identity. Put m=n-3>=3, and let M be the number of
B-parent visits. There are 2M stored parent states. If their lower heads
are a_0,...,a_(M-1), then

```
p_n = sum_j (a_j+5).
```

Each parent pair executes five lower tail sweeps and min(a_j,m-1)
injections. The only a_j=m is the unique lower root; all other heads
are at most m-1. Therefore the constructor executes

```
5M + sum_j min(a_j,m-1) = p_n-1                       (7)
```

ordinary/injection sweeps. Its exact local-gate count is

```
(n-4)(p_n-1) - 5M.                                    (8)
```

Also 6<=a_j+5<=n+2, so

```
2p_n/(n+2) <= 2M <= p_n/3.                            (9)
```

The stored data alone is Omega(p_n/n). This constructor cannot separate
an exponential root period from subexponential computation. No exponential
lower bound on p_n is being assumed or proved. Equations (7)--(8) expose
the same work conservation as the earlier literal return-family counter;
this is a coordinate-construction control, not a competing fast counter.

## 5. Audit and consequence for the research

The [audit](results/canonical-tower-restriction.json) completes widths
4--31, 35, and 50 and independently checks period and midpoint through the
scalar streaming counter. It builds 191,722 parent states using 30,163,406
local-gate evaluations. Independent verification uses 1,095,718 physical
sweeps. All these discovery and checking costs are explicit.

| Width | Period | Stored parent states | Interval pieces | Construction gates |
|---:|---:|---:|---:|---:|
| 16 | 466 | 112 | 2 | 5,300 |
| 24 | 942 | 224 | 2 | 18,260 |
| 31 | 115,318 | 27,552 | 2 | 3,044,679 |
| 35 | 201,661 | 48,160 | 2 | 6,131,060 |
| 50 | 439,822 | 104,832 | 2 | 19,969,686 |

Tests exhaust the invariant union through width nine, check its closure
and unique-parent property, compare every canonical rank through width
30 with direct simulation, and explicitly extend small root orders to
full nested-tower orders before filtering. They also check the budget
status, the difference between invariant and root membership, and the
exact work identities (7)--(8).

```
python -m unittest test_canonical_tower_restriction -v
python canonical_tower_audit.py --output results/canonical-tower-restriction.json
```

The practical consequence is to stop trying to transfer the full-domain
interval-size bound to the canonical cycle: an all-width counterexample
to that transfer now exists. If pursuing root-specific interval counting,
test an actual membership/ranking constructor and charge its full work.
Optimizing the already constant action description cannot help. Arithmetic
composition and direct counting methods that avoid such a coordinate map
remain open; the original subexponential objective is not resolved.
