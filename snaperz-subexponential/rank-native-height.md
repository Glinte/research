# Low height forces periodic motion in the native sectors

Consider an infinite inverse trajectory satisfying the native
[alternating pair constraints](support-alphabet.md#two-ticks-at-even-width).
A cut j is just before site j. Use heights with
\[
 x_j=1+H_{j+1}-H_j,\qquad
 H_j(t+1)-H_j(t)=[x_{j-1}(t)>0]-x_{j-1}(t)[x_j(t)=0].
\]
The absolute origin is arbitrary. Keep it consistent over time.

**Finite theorem.** Take any interval of cuts and any 28
consecutive rows numbered 0 through 27. If all the heights
in this rectangle lie in one interval of five integers, then
at most **1,576 cuts** in the interval fail either equality
\[
   H_j(3)=H_j(63),\qquad H_j(4)=H_j(64).                      \tag{1}
\]
In particular the unmarked collision bit at cut j, the indicator
of a strict height increase, repeats from tick 3 to tick 63
with at most that many exceptions. No height restriction
is needed on rows after 27 or outside the spatial interval.

For a **spatially stationary** law supported on the height
condition across the whole line on these 28 rows, (1) holds
at every cut almost surely. Indeed, divide the expected
exception count by the width and let it grow. The condition
and the equalities are invariant under additive changes of
height, so the law need only be stationary on occupancies.
Taking spatial differences, the entire trajectory is periodic
with period dividing 60 from row three onward.

The finite theorem also applies in the interior of a packed
trajectory at even width. It suffices that the native rule
holds in the rectangle and the future radius-64 cones
used at its interior cuts. We count the outer 64 cuts
at each end as possible exceptions already.

## Proof by a finite graph

Shift the five permitted heights to \(0,\ldots,4\). For three
successive heights \(a,b,c\) the [local rule](height-two-rings.md#1-use-the-unnormalized-local-height-rule)
at the middle cut is
\[
 J(a,b,c)=
 \begin{cases}
 b & a=b+1,\\
 a & a\ne b+1,\ b=c+1,\\
 b+1 &\text{otherwise.}
 \end{cases}
\]
Require \(x=1+b-a\ge0\), \(y=1+c-b\ge0\). When \(j+t\)
is even require either \(x=0\) and y even, or x and y both
odd. A simultaneous parity shift can be absorbed in j.

The [certificate](rank_native_height.py) uses a deterministic
graph whose edge labels are height digits plus five times
the parity of cut index plus time. The initial graph
\(G_0\) permits every alternating sequence of the two parities
with arbitrary height digits. For each of 27 steps perform
the following operations.

1. For a graph vertex u reading height d at cut j tomorrow,
   put \(q=(j+t+1)\bmod 2\). All outgoing symbols there have
   this parity. Make vertices \((u,a,b)\) for all legal
   downward slopes. Include
   \[
     (u,a,b)\xrightarrow{c+5q}(v,b,c)
     \quad\text{when}\quad
     u\xrightarrow{J(a,b,c)+5q} v
   \]
   with \(J(a,b,c)\le4\) and the slope and pair restrictions
   above. The native restriction applies when \(q=1\).
   The emitted label is at cut \(j+1\) today, which has
   exactly parity q.
2. Keep the edges within strongly connected components
   and discard empty vertices. Merge states by repeated
   partition refinement on their labelled successor classes.
   Verify that every preserved edge projects to an edge
   with the same label. The resulting graph is the next
   \(G_i\). For the bound we only need this forward projection.

Each edge in any reduced graph belongs to a cycle, since
its representative edge was on a cycle before projection.
Hence every path stays within one component.

### Terminal verification

\(G_{27}\) has 123 vertices and 153 edges. Its simple
cycles have these direct J evolutions, obtained by repeating
the emitted digits periodically in space.

| Spatial length | Delay | Temporal period | Count |
|--:|--:|--:|--:|
| 10 | 0 | 10 | 4 |
| 6 | 1 | 6 | 2 |
| 6 | 2 | 6 | 2 |
| 6 | 3 | 6 | 1 |

The other two components have 26 and 27 vertices and
41 and 42 edges respectively. Check all 638,028 and
660,212 paths of length 25. On every path, the apex after
12 steps of J equals the middle input digit. The code
evaluates the triangle in two six-step parts, caching
identical subtriangles. Thus every bi-infinite path in
either component has period dividing 12 under J.

A finite path extends at both ends within its component.
By radius-one locality, on the labels of this path (1)
can fail only within 64 cuts of either endpoint. Assign
an exception budget of 128 to each terminal component.

### Tracking the finite ends

At stage i consider a path for a subinterval of row
\(27-i\) in a single component A of \(G_i\). For \(i<27\),
drop the first and last transitions so both adjacent
heights in the previous row of the rectangle are available.
Lift the remaining transitions by step 1 above. The emitted
path in row \(26-i\) covers the original interval apart
from its **first two cuts**. Intervals of size at most
two can be paid for outright.

A path in this intermediate graph follows a path through
its acyclic graph of components. Every such component P
lies over one old component A, since every edge projects
to a transition within an old component. If P contains
internal edges, they all project in step 2 to one new
component \(B(P)\). Charge the budget of this new component
for the whole subpath in P. For a singleton with no loop,
charge zero. Also charge one for every transition crossing
between components. These charges cover every emitted
position, including those lost in step 2.

Thus the old budget for A is two plus the maximum over
paths above A of
\[
        \#\text{crossings}+
        \sum_{P\text{ with internal edges on the path}}
                      \operatorname{budget}(B(P)).
\]
Compute it in reverse topological order, checking that
each crossing advances the order. The budget of the only
initial component is 1,576. The entire interval on row
27 labels a path there, proving the theorem.

    python3 rank_native_height.py
    python3 -m unittest test_rank_native_height

Use ordinary Python with assertions enabled. The
[tests](test_rank_native_height.py) check the certificate
and compare graph acceptance with direct evolution on
critical native rings of even width through 12, starting
at minimum height zero and span at most four.
