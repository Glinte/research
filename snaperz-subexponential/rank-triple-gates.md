# A diagonal rule at both parities

Use \(S_i=[x_i>0]\), \(P_i\) for the mass before i and
\[
 R_i=P_i+S_i,\quad V_i=\Delta R_i,\quad
 T_i=S_{i-1}S_iS_{i+1},\quad
 D_i=(1-S_i)(x_{i-1}-2)_+ .
\]
Then \(V_i=T_i-D_i\). Supply \(V_a\) at a left cut and the
ordinary triples through b, where \(1\le a<b<n\).

The [planar score argument](rank-triple-min-plus.md) extends
to **all widths** with one additional support test. We also
reduce the bound on common exceptional ticks for fixed inputs
from \(O(n^3)\) to \(n(b-a)\), including at even widths with
no extra test.

## Where the gate is needed

Write \(i=j-1\) for \(a<j\le b\). At time t let
\[
 J_j(t)=[S_i(t-1)=0]\,
         [(S_{i-1},S_i,S_j,S_{j+1})(t)=(0,1,1,0)] .
\]
This is an isolated occupied pair whose first site was empty.
Open the gate if
\[
           T_j(t-1)=T_j(t)=T_i(t)=J_j(t)=0.
\]
Use \(T_a=[V_a=1]\). The update is
\[
 R_j(t+1)=
 \begin{cases}
  \min(R_j(t),R_i(t)+1)&\text{gate open},\\
  R_j(t)+T_j(t)&\text{otherwise}.
 \end{cases}                                                       \tag{1}
\]

Indeed \(R_j-R_i=(x_i-1)_++S_j\). With j empty, the minimum
gives exactly \(R_j-D_j\). All four tests vanish because a
previous triple at j would have kept it occupied. With j
present the only danger is a strict reduction by the minimum
when \(x_i\ge2\). If the three triple tests vanish, i has an
empty left neighbor and j has an empty right neighbor. Site i
must have been empty on the preceding tick. Otherwise either
j was empty, leaving at most one at i, or j survived despite an
occupied left neighbor, giving the previous triple. Thus J
closes the gate.

In the native even sectors J vanishes. An empty i that fills
must have been a left member of its pair, since an empty right
member has an empty predecessor. This makes j a left member
now, so positive j forces its right neighbor present.

There is freedom in choosing J. When all three triple tests
vanish the only forced decisions are

| Current pair | Decision |
|---|---|
| \(x_i\ge3,\ x_j=0\) | Open |
| \(x_i\ge2,\ x_j>0\) | Close |

Either choice works elsewhere in this case. In particular J
can be restricted to \(x_i\ge2\). On the packed lap at width
15 the support test fires 42 times over all cuts and ticks,
and 16 are necessary for (1) with the other gates fixed.
At width 29 these counts are 1,791 and 888. See the
[local obstruction](rank-triple-gate-obstruction.md) for two
histories requiring opposite choices.

## A common set from prefix minima

Give any fixed gate choices and triples along a K-tick interval.
On the time diagram draw an edge to the next tick at each site
with cost \(T_j\), using \(V_a\) instead at a. An open gate
adds a diagonal from \((j-1,t)\) to \((j,t+1)\) of cost one.
Let \(C_i(t)\) be the shortest path cost from \((i,0)\) to
\((b,t)\), infinite if unreachable. We have
\[
                  R_b(t)=\min_{a\le i\le b}(R_i(0)+C_i(t)).
\]
Planarity implies that for \(i<j\) and \(t<u\)
\[
                 C_i(u)+C_j(t)\le C_i(t)+C_j(u).
\]
For a finite right side the two paths meet, so exchange tails.
This holds also for the even diagram with horizontal edges
in the [earlier recurrence](rank-triple-min-plus.md#a-planar-minimum),
using R coordinates and charging one for each horizontal edge.

Use the initial monotonicity \(0\le R_a\le\cdots\le R_b\le n\).
Write
\[
   B_j(t)=\min_{a\le i\le j}C_i(t),\qquad
   L_j(t)=\min(n,B_j(t)-B_b(t)).
\]
Each L is nonincreasing. To see this compare times t and u.
If a minimum for \(B_b(u)\) is at or before j there is
nothing to prove. Otherwise apply the crossing inequality
with a winner for \(B_j(t)\) and that later winner for
\(B_b(u)\), treating infinite \(B_j(t)\) separately.

The prefix minima may replace C in the expression for
\(R_b\) since any earlier source costs no more in initial
mass. Capping the offsets at n cannot change the minimum,
as the term for b already has offset zero. Thus
\[
           R_b(t)-B_b(t)=\min_j (R_j(0)+L_j(t)).
\]
This lies between \(R_a(0)\) and \(R_b(0)\) and never increases.
Consequently every output satisfies
\[
            V_b(t)\le\Delta B_b(t),\qquad
            \sum_{t<K}(\Delta B_b(t)-V_b(t))
                         \le R_b(0)-R_a(0).
\]
Moreover outside the **same** set of at most \(n(b-a)\)
ticks for all initial rows the inequality is equality. Indeed
only changes of L matter, and \(L_b=0\) throughout.
The [algorithm](rank_triple_gates.py) computes the set without
any initial row.

## Score bound using conflicting gates

Let U contain \(T_b\), possibly with other observations on a
packed lap. For each U factor group all its occurrences.
Suppose at most B offsets per group have either of these
properties.

* \(V_a,T_{a+1},\ldots,T_b\) vary.
* At some gate with the three triple tests zero in the group,
  both forced decisions in the table occur.

The first offset and the offset just after each variation of
the triples may be set aside to resolve the preceding test.
On each remaining interval one can choose a **common** gate
schedule, even when J varies. The theorem now gives
\(O((1+B)n^2)\) offsets covering all variations in \(V_b\).
The [translation and counting argument](rank-triple-min-plus.md#a-mass-offset-translates-the-reflected-triple)
uses only this common set and the packed reflection, valid
at odd as well as even widths. Hence for cyclic factor score E,
\[
           E(U,V_b)\le \operatorname{poly}(n)(1+B)E(U)E(T_b).
\]
Supplying all the stated drivers and J makes \(B=0\).
For \(a+4\le h<b\), apply the result at \(h-3\) and use
the [four-cut prediction](rank-triple-stream.md#the-state)
with \(T_{h-2},T_{h-1},T_h,T_{h+1}\) retained in U.
This controls the score of the individual physical pile
at h. A general subexponential bound on the driver scores
and conflicts is still needed.

The [tests](test_rank_triple_gates.py) check every Catalan
cycle through width nine and packed laps through width 29.
They also verify the common set against all nondecreasing
initial tuples in small arbitrary diagrams.

    python3 -m pytest -q test_rank_triple_gates.py
