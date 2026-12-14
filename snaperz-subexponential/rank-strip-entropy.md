# Distinguishing isolated strips by their unlabelled collisions

The [repeated prefixes](rank-gap-ladder.md#simultaneous-choices-on-many-narrow-strips)
from a small productive graph have many distinguishable
continuations. We can read the extra information directly
on **short windows of collision masks** in the periodic
strips. At even widths no other observations are needed.
At odd widths there is a correction for isolated singletons.

## Recovering pile excesses

Use the inverse sweep and write
\[
  S_j=[x_j>0],\qquad M_j=S_{j-1}S_j,\qquad
  a_j=\max(x_j-1,0).
\]
Use zero exterior supports. This a denotes pile excess here.
The [decoder](rank_strip_entropy.py) uses one update of a
whole excess vector per observed mask. With
\(B=M_j,\ C=M_{j+1}\) the exact rule is
\[
 a'_j=\begin{cases}
     a_j+1-B & C=1,\\
     0 & C=0,\ B=1,\\
     \max(a_{j-1}-1,0) & C=B=0.
     \end{cases}                                             \tag{1}
\]
Indeed when positive, j updates to \(1-B+x_j S_{j+1}\).
When empty, j receives \(a_{j-1}\). In the last case
of (1), a positive pile at j forces an empty left neighbor.
So that formula works whether j was empty or occupied.
Use zero for the missing left excess.

**Theorem.** On any Catalan trajectory of width \(m\ge2\),
start the decoder at the **zero vector** and supply just
the collision records of \(2m-3\) successive inverse
updates. It returns the exact excesses after these updates.
The same horizon works on any periodic isolated strip
of m particles, regardless of site span. At \(m=1\)
use zero updates.

For the proof first take a Catalan input. The estimate
stays below or equal to the true excesses by monotonicity.
A remaining underestimate after t steps traces back through
t **positive** excesses, one per step, by (1). From the
earlier to the later row each step either stays at a pile
with an occupied right neighbor or moves right into an empty
site. As in the [support characteristic](support-history.md#1-differences-move-along-nonmerging-characteristics),
\[
                 j+\sum_{i\le j}x_i
\]
increases by exactly one at each step. On a stay the mass
increases by one. On a move the old mass through j becomes
the new mass through \(j+1\), since that site was empty.
The potential starts at least two and ends at most
\(2m-2\), since the terminal site cannot have positive
excess. Thus \(t\le2m-4\).

In the periodic case split the orbit at all rank cuts
that never meet. Each component has Catalan positions
relative to its stationary first position, by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
It stays separated from its neighbors by at least one
permanently empty site. Apply the same proof within each
component. An underestimate cannot arrive across an empty
site, and a singleton has no excess. This applies also
to isolated strips presented as restrictions of the packed
dynamics, whenever the prescribed periodic extension stays
inside the strip.

The horizon is sharp **for this zero initialization**.
At \(x=(2,1^{m-2},0)\) it takes \(m-2\) inverse updates
to collect the pile at the head. Its excess is underestimated
by one. Over the next \(m-2\) updates this underestimate
moves right one site per step, ending at site \(m-2\) with
pile two. This includes \(m=2\) with both intervals empty.

## The only information missed

At the target tick record M once more and let U indicate
sites holding a single particle with both neighbors empty.
Recover each pile by
\[
    x_j = a_j + [a_j>0\ \text{or}\ M_j\ \text{or}\ M_{j+1}
                       \ \text{or}\ U_j].
\]
In either [even sector](support-alphabet.md#two-ticks-at-even-width)
U vanishes. This includes every isolated strip on a
packed lap of even width while both exterior cuts are free.
For general inputs U cannot simply be erased. On a line
with all particles separated by at least one empty site,
every collision record is zero for every placement.

If two histories still have the same masks beyond the
decoding horizon, then all their remaining pile differences
are **static** until the end of agreement. Indeed they have
identical excesses and identical fluxes
\[
               F_{j+1}=a_j(1-M_{j+1})-M_{j+1}.
\]
Thus every difference persists with exactly the same two
values, necessarily zero and one, and with an isolated
singleton on the occupied side. In particular on a
connected interval of at least two particles in which
every internal cut meets after the horizon, such a
difference is impossible. The unmatched unit would be a
fixed isolated component throughout that later interval.
On two shifts of the same trajectory, a difference is
likewise impossible if the two parts after the horizon
share even one absolute tick.

There is also a quantitative bound. Take two readings
consisting of at least \(2m-3\) past M masks and the two
target masks M and U, for the same site interval and
with m particles in each history. In ordinary time the
past for the decoder is the **future** of the target.
Let D be the number of differing collision bits in the
readings and E the number of differing U bits. Then
\[
       \#\{j:x_j\ne y_j\}\le 2D+E .                           \tag{2}
\]
Indeed under a fixed M each old coordinate in (1) is
used by at most one new coordinate. Its use at j would
require \(M_{j+1}=1\) and its use at \(j+1\) would require
\(M_{j+1}=0\). Thus the update cannot increase Hamming
distance. A change to one bit of M affects at most two
new coordinates. This works even for intermediate masks
unrelated to any trajectory. At the end each additional
bit of M affects only its two incident sites and each
bit of U affects one. This proves (2).

The [tests](test_rank_strip_entropy.py) compare (1)
to every Catalan input through width nine, decode with
zero initialization through width eight and check (2)
on every pair of inputs through width six. They also
use the ramp and separated orbits with long empty gaps.

    uv run --frozen pytest -q test_rank_strip_entropy.py

## Independent collision bits in periodic strips

Let M now denote the number of types in the
[productive graph](rank-gap-root.md) of the packed
lap. Use ordinary outputs. Suppose \(\log M=o(n)\).
Take any interval of \(T\ge 2^{\epsilon n}\) outputs
on the lap and fix \(0<\theta<1\). Logarithms here
are binary.

**Theorem.** There are constants \(c,\rho>0\), \(D,C\)
depending only on \(\epsilon,\theta\) such that at
all sufficiently large widths, for each integer d with
\[
           D\log(2+M/n)\le d\le c n,
\]
the interval contains disjoint copies of a common
prefix history of length \(L\ge T^{1-\theta}\).
The prefix has L distinct rows. Beyond the prefix there
are at least \(c n/d\) disjoint strips of \(\rho d\)
to d particles each, with both exterior cuts free.
The site intervals of the strips are fixed, disjoint
and of lengths at most \(C d\). On every copy each strip
is periodic with some period at most \(4^d\), allowed to
vary with strip and copy.

Fix **any** window of \(2d+1\) successive outputs inside
the common copy length, for instance the middle window.
Then there are two possibilities.

1. In each selected strip one can specify at least
   \(c d/\log(d+1)\) **individual collision bits** from
   this window, each at a fixed edge and time.
2. In each selected strip one can specify at least
   \(c d\) bits of U at the **first** output of this
   window, each at a fixed site.

In the applicable case, **every assignment to all
specified bits together** occurs in at least \(2^{cn}\)
copies. The selected strips and bits may depend on the
window. At even widths only case 1 can occur, giving
\(\Omega(n/\log(d+1))\) independently variable true
collisions. These are simultaneous observations in
the original site coordinates, without marking any
collisions or testing neighboring masks jointly.

The theorem applies also if M is small and the
[merge count](rank-merge.md) or one individual occupancy
factor ratio is exponential. In that case the interval can
be chosen with another autonomous piece of linear width
**farther right**, distinct at every output throughout
the interval. Thus the complicated exterior can coexist
with a large number of independently variable short
records to its left.

### How many strip tuples are available?

Use the [bin selection](rank-gap-ladder.md#one-independent-path-choice-per-occupied-bin).
For clarity we recall the information needed here. Some
vertex u occurs entirely in the interval with span
at least \(T/((2n+1)M)\). On each path to u record the
first x with span at least \(T^{1-\theta}\) and its
preceding vertex. Fixing both loses at most \(M^2\)
choices and the path up through that predecessor costs
fewer than \(T^{1-\theta}\) choices. So at least
\(T^\theta/((2n+1)M^3)\) paths lead from one x to u.
They give disjoint copies of the prefix with \(L=l_x\).

Fix the first and last vertex of each occupied bin of
d ranks between x and u, inclusive. There are at most
\(b=\lceil n/d\rceil\le2n/d\) bins. The bound on
\(\log R_d\) in the bin selection permits the record to
cost at most \(\epsilon\theta n/8\) bits for D large.
Each bin with distinct endpoints \(x_i,z_i\) gives the
strip of ranks \((w(x_i),w(z_i)]\). Its rows on each
copy have an isolated extension of period at most
\(4^d\) since \(4^d<L\) for c small enough. At any one
common time in the copies the tuple of strip rows
distinguishes all the paths. At the first differing bin
the offset into \(x_i\) is the same, so the two rows
through \(w(x_i)\) agree, but those through \(w(z_i)\)
differ by distinctness in \(z_i\).

Use the [freezing argument](rank-gap-ladder.md#freezing-the-ends)
to fix the first position and the position just beyond
each strip at cost at most \(\epsilon\theta n/8\) bits.
The latter position is replaced by n at the outer edge.
These positions are constant throughout their copies.
Use the half-open interval of sites between them for
the strip, padding by zeros. Discard strips with interval
length exceeding \(Cd\) or with fewer than \(\rho d\)
particles. Together they use at most
\(n/C+2\rho n\) particles, so fixing their ordered
positions at one common time costs at most another
\(\epsilon\theta n/8\) for C large and \(\rho\) small.
Thus with some fixed \(\sigma>0\) there are at least
\(2^{\sigma n}\) different tuples on the surviving
strips. A full history on one strip is determined by
its first row and has at most \(2^{(C+1)d}\) choices.

To see the exterior assertion, use the
[piece estimates](rank-gap-tapes.md#two-bounds-for-the-same-partition).
One piece in the right part of a productive vertex v
must have exponentially many distinct rows during its
leaf interval. The first h rows of that piece are
distinct if h is their total distinct count, by
autonomy. Use the first \(\lfloor h/2\rfloor\) leaves
as the interval of the theorem with some fixed positive
\(\epsilon\). All vertices u used in the proof lie
strictly below v. All their strips therefore lie to
the left of the cut of v.

### Binary choices in the actual masks

At a strip use as binary tests the individual entries
of the \(2d+1\) masks and of U at the first tick of
the chosen window. Since the window is in ordinary
time, apply the decoder backwards from its last tick.
By (1) these tests recover its first row. The cyclic
extension then recovers the full strip history. This
gives \(2^{\sigma n}\) distinct binary vectors.

Set \(s=\lceil\beta n/d\rceil\) with \(\beta>0\)
small and \(c\le\beta\), so \(s\le2\beta n/d\).
Discard vectors whose projection onto **some** set of
at most s strips has fewer than \(2^{\beta n}\) preimages.
As in the [tuple deletion](rank-gap-ladder.md#keeping-all-combinations)
this costs at most \(2^{b+(C+1)ds+\beta n}\) vectors.
For D large and \(\beta\) small there remain at least
\(2^{\sigma n/2}\).

Call a subset of binary tests free when all its assignments
occur on the remaining vectors. We will find a free set
with many tests on each of many strips.

There are at most \(3Cd^2\) tests per strip. The number
of subsets containing fewer than \(\alpha d/\log(d+1)\)
collision bits and fewer than \(\alpha d\) U bits has
logarithm at most
\[
      O_C\big(\alpha d\log(2/\alpha)\big)
\]
by the binomial bounds. For the other subsets we need a
better estimate than counting tests. We use **compression
by deleting coordinates**.

Start from the remaining binary vectors regarded as
sets of one bits. Process each bit once. Replace a set
containing the bit by that set without the bit whenever
the latter is absent. This preserves cardinality. A
projection to the coordinates of any one strip never
grows. If the bit being processed is outside the strip
there is no change. Otherwise for each pattern on the
other strip bits, a lone value can only stay alone or
produce both values if some full set was prevented
from moving. Such prevention already requires both
values in the projection. Thus a lone value remains
alone. A projection with both values cannot grow.

After all operations the family is closed under deletion.
Indeed a processed bit had both its values present whenever
the upper value was present. A later compression preserves
this property by taking unions and intersections in the
later bit. Every final set is free for the original vectors.
For one compression, a projection using the changed bit
can be full afterwards only if every upper value survived,
so the corresponding lower values were also originally
present. Other projections are unchanged.

Now the compressed family still has at least \(2^{\sigma n/2}\)
members but at most \(2^{(C+1)d}\) projections on each
strip. Suppose in every member fewer than s strips
reached either size threshold. The family size would
be at most
\[
      2^{b+(C+1)ds+O_C(\alpha db\log(2/\alpha))}.
\]
Taking D large and \(\beta,\alpha\) small contradicts
the lower bound. Choose a member reaching a threshold on
at least s strips. At least half reach the same threshold.
Keep just those tests on at most s such strips. Their
assignments have the required multiplicity by the
deletion before compression. This proves the theorem
after decreasing c.

### Two finite examples

Take the four [packed copies](rank-gap-products.md#packed-examples)
in each of widths 54 and 58. In each case one bit in
each strip suffices to realize all four binary patterns.
Number sites from zero, use edge j for the collision
at sites \(j-1,j\), and count time from the first output
of each copy. The last column gives the minimum and maximum
number of different bits between the two alternatives
in any \(2m+1\) consecutive masks, where m is the strip
mass. These particular pairs need no U bits.

| Width | Rank interval | Sites | Edge | Time | Differences |
|---:|:---|:---|---:|---:|---:|
| 54 | 31–42 | 26–39 | 27 | 0 | 48–52 |
| 54 | 43–54 | 40–53 | 45 | 1 | 51–55 |
| 58 | 35–44 | 30–43 | 31 | 0 | 39–46 |
| 58 | 45–58 | 44–57 | 45 | 0 | 86–88 |

We measured the first rows by direct sweeps to the
cited starting times. The [local check](test_rank_strip_entropy.py)
uses those fixed initial rows and replays each strip
at all phases of the indicated common period, 16 or 24.
The [whole-copy replay](rank_gap_products.py) checks
independence and the fixed prefix on the original lap.
These small squares illustrate the readings only.

## Robust independent readings with linear total information

A different form gives \(\Omega(n)\) independent bits if
one allows local functions of the short records. We can
require that these bits survive **timing errors and changes
to a positive multiple of d individual observations** on
each strip.

Use the same hypotheses, increasing the lower bound on
d to \(D\log(n+M)\) and adjusting the constants. Fix the
target at the middle of the copies. On each of at least
\(c n/d\) strips there is a separate function of its
\(2d+1\) successive collision masks, beginning at the
target, and U at the target. Its output has
\(\lfloor c d\rfloor\) bits. U can again be omitted at
even widths. All assignments on all these strips occur
in at least \(2^{cn}\) copies each. In every such chosen
copy the assigned reading on each strip is unchanged if

* the target is moved by any integer at most
  \(2^{\gamma d}\) in absolute value, and
* up to \(\gamma d\) bits are flipped anywhere in its
  resulting input.

Here \(\gamma>0\) is a constant. These are functions of
local observations chosen for this family. They do not
prescribe particular strip histories. In fact changing a
choice on an earlier strip can change the phase of a later
one. The result is a necessary pattern for exponential
growth under the M assumption. We have no proof ruling
it out on the packed input.

### Independent paths with dependent phases

Return to the bin selection. Before fixing the first
positions, **all combinations** of paths within the bins
are possible. The edges between bins are fixed, and each
concatenation is an actual path in the expansion of u.
This remains true on fixing the first positions and the
positions beyond the strips. Indeed the first position of
a strip over the \(x_i\) copy is fixed by the first
parent on that bin path. It equals the position of the
last particle of \(x_i\) at its exterior close plus one
by the [closing rule](rank-gap-exposure.md#which-positions-to-expose).
The position just beyond the strip is fixed by the edge
out of \(z_i\), already fixed between bins, or by the
chosen u occurrence if \(z_i=u\).

Let \(N_i\) count the remaining paths in bin i after
fixing these positions. For a surviving strip
\(N_i\le 2^{(C+1)d}\). In fact each path gives a
periodic strip trajectory during a copy of \(x_i\) in
\(z_i\). At **any one** offset of that \(x_i\) copy
the paths all have different strip rows. This uses
distinct prefix rows in \(z_i\) and agreement through
the width of \(x_i\).

We can discard the other strips by fixing **one path**
in each discarded bin. The product of \(N_i\) over the
surviving strips is at least \(2^{\sigma n}\) for some
fixed \(\sigma>0\). To see this directly, each discarded
bin has at most as many paths as possible first rows at
offset zero of its \(x_i\) copy. These rows all lie in
the already fixed ordered site intervals. The tuple is
encoded by concatenating its sorted positions and uses
at most \(n/C+2\rho n\) particles, just as in the
earlier cost calculation. The change to offset zero
in this argument matters since we want a product of
path sets after deletion.

Since \(b\le2n/d\), there are at least \(\lambda n/d\)
bins with \(N_i\ge2^{\lambda d}\) for some constant
\(\lambda>0\). Select \(s=\lceil\beta n/d\rceil\)
of them for small fixed \(\beta>0\). Decrease c
so that \(s\le2\beta n/d\), and take \(\beta\) so
small that even the **unselected** surviving bins have
product at least \(2^{\sigma n/2}\).

Proceed through the bins from lower to higher ranks.
When arriving at a selected bin, the earlier choices
have fixed the offset of the target inside \(x_i\).
There are at most \(4^n\) possible offsets since the
whole lap is shorter than that. At each such offset we
have a set of \(N_i\) distinct possible strip rows at
the target, by varying just this bin's path. We need
one coding which can realize all labels on **each**
of these sets.

### A packing that works at every offset

Fix one selected bin and use as vertices the possible
rows at the target over all these sets. Each row specifies
its whole isolated orbit in the same site interval. Put
\(H=\lfloor2^{\gamma d}\rfloor\). Join distinct vertices
if for some two shifts in \([-H,H]\) their corresponding
rows have Hamming distance at most \(4\gamma d\). All
readings at these shifts fit inside the copy since
\(L\ge T^{1-\theta}\) and c is small.

For a fixed vertex the number of vertices in its closed
neighborhood is at most
\[
  (2H+1)^2\sum_{j\le4\gamma d}
       \binom{\lceil Cd\rceil}{j}\binom{d+j}{j}.
\]
Indeed specify the shifts, the sites of disagreement
and the replacement piles whose sum is at most d.
Invertibility recovers the unshifted second row.
For \(\gamma\) sufficiently small and D large this
bound is at most \(\Delta=2^{\lambda d/8}\).

Use \(q=2^{\lfloor c d\rfloor}\le\Delta\) labels.
Independently at each vertex, with probability
\(1/(2\Delta)\) select it and give it an independent
uniform label. Retain the selected vertices having
no selected neighbor. For a fixed label the probability
of retaining a vertex with that label is at least
\(1/(4\Delta q)\) by the union bound on its neighbors.

In a set of \(N_i\) rows for one offset, greedily take
at least \(N_i/\Delta^2\) vertices with disjoint closed
neighborhoods. Each choice removes at most \(\Delta^2\)
possibilities. Their retention events with a given label
are independent. Thus the probability that a given label
is missing from this set is at most
\[
        \exp\big(-N_i/(4\Delta^3 q)\big)
             \le \exp\big(-2^{\lambda d/2}/4\big).
\]
Since \(d\ge D\log(n+M)\) for sufficiently large D,
even multiplication by \(4^n q\) leaves this below one.
We can therefore fix a packing with every label present
at every offset. Repeat separately on every selected strip.

Define the local function on the mask readings for each
retained vertex, its allowed shifts and all allowed bit
changes, by giving it the assigned label. Distinct retained
vertices have rows farther apart than \(4\gamma d\) even
after the shifts. By (2) their readings differ on more
than \(2\gamma d\) bits, so these definitions are consistent.
Use arbitrary outputs elsewhere.

Now fix arbitrary choices in all the unselected surviving
bins. In increasing order of rank choose a retained vertex
with the desired label at the resulting offset on each
selected strip and use its path. Every assignment thus has
at least \(2^{\sigma n/2}\) different realizing paths,
as required.

## Recovering the exponential rate of an arbitrary set of phases

For this bound only, take any \(1\le d\le n\),
\(L\ge\max(4^d,4d+1)\) and integer \(r\ge0\). The latter
is an error budget in bits. Set \(b=\lceil n/d\rceil\).
Use the bin count
\(R_d\le(1+M/b)^{2b}\)
from the [repeated-prefix bound](rank-gap-ladder.md#a-pair-without-an-exterior-requirement).
Put
\[
  V(n,k)=\sum_{j=0}^{\min(k,n)}\binom nj\binom{n+j}j,\qquad
  B=M L R_d\binom{n+2b}{2b} V(n,2r).
\]

Take any nonempty subset A of the outputs of the lap.
Choose a family of at most b disjoint intervals of sites,
fixed throughout this test. Also choose one orientation,
beginning or ending. At each \(t\in A\) keep the following
record, if eligible.

* Take the \(2d+1\) successive ordinary outputs beginning
  or ending at t, according to the chosen orientation.
* Require that this window fit in a common stretch of
  at least L outputs during which each site interval
  holds at most d particles, with both exterior rank
  cuts free. Require a periodic isolated extension of
  period at most \(4^d\) within each site interval.
  More explicitly, on the stretch each chosen interval
  contains a fixed nonempty range of ranks, separated
  by at least one empty site from any outside particles.
  Its positions throughout are given by the corresponding
  part of the isolated orbit. Rank ranges and the
  enclosing stretch may depend on t.
* On every interval record all the internal collision
  bits on the window and U on its **first** output.
  At even widths U can again be omitted. Concatenate
  the bits in fixed order.

Take the smallest number of records required to cover
the attained records to Hamming distance r. Use actual
records as centers. Maximize over the site intervals
and orientation, taking at least one. Call this Q.

**Theorem.** Uniformly in A,
\[
                     Q\le |A|\le B Q .                          \tag{3}
\]
If A lies within the leaf interval of one occurrence of
a vertex v, the upper bound works even requiring the
entire enclosing stretch to lie inside that interval
and the observed strips to consist of ranks **at or below
the cut of v**.

For the proof use the path from the leaf at t to its
sink. In the restricted case with v a nonleaf, stop
**just before** the edge to v. Then every vertex
on the path has width at most the cut of v. The last
vertex determines its position in v's list since the
children have distinct types. If v is a leaf the
subset has size one and the bound is immediate.

Record the last vertex y with span less than L and the leaf's
offset inside y. This costs at most \(M L\) choices.
The remaining path, if any, starts at x with span at
least L. For this part record the first and last vertex
in each occupied bin and empty markers as before. This
costs \(R_d\) choices and fixes x and the edge from y to x.
These records determine the offset of t in the x copy.
If the remaining part is empty the records already
distinguish the leaves.

Take the strips between the two recorded vertices in
each bin having different endpoints. Fix their site
intervals by recording the first position and the
position just beyond the strip as before. Their ordered
list uses at most \(\binom{n+2b}{2b}\) choices. The x
copy supplies the required enclosing stretch and its
entire position relative to t is known. Pick the beginning
orientation if it fits, otherwise the ending orientation.
One fits since \(L\ge4d+1\). This choice is common to
all paths with the same records.

The tuple of strip rows on the **first** output of the
observation window distinguishes all paths within the
class, since this is still a common offset into x.
The first differing bin argument applies as before.

For each fixed class cover the observation records by
Q centers. By (2) each center covers tuples differing
at at most \(2r\) sites from its own decoded first rows.
All tuples together use at most n sites and total mass
at most n. The number of choices of differing sites
and replacement pile sizes is at most \(V(n,2r)\).
This proves (3). The lower bound on \(|A|\) is immediate
since there is at most one observation record per time
for each fixed family and orientation.

If \(\log M=o(n)\), choose d tending to infinity with
\(d=o(n)\) and \(\log(2+M/n)=o(d)\), and let
\(\log L=o(n),\ r=o(n)\). Then \(\log B=o(n)\) by
the bin estimate and the elementary binomial bounds.
Thus the logarithms of Q and \(|A|\) agree up to
\(o(n)\) **for every subset of phases**, with the
same choice of parameters. In particular at the
full-lap level only the records on these periodic
pieces need carry the exponential rate, even after
the stated bit errors.

## A counting test strictly to the left of the observed site

We apply (3) to the [two-mask counter](rank-local-pairs.md).
On the ordinary lap use
\[
  W_j=(M_j,M_{j+1}),\qquad
  F=\max_{j,k}\frac{\#\{\text{different k-words of }W_j\}}k .
\]
Use outputs 1 through p, with exterior edges zero and
no wrapping. Reversing this order gives the inverse lap
from the packed root through the tick before the return.
The counter needs only n and takes
\(\operatorname{poly}(n,F)\) bit work.

Here is a test with no productive-graph data in the
definition of the observations. Choose one rank cut a
and one interval I of the packed outputs on which a
stays free. Write q for the fixed position of particle
\(a+1\) there. Choose **one site \(j\ge q\)**.
Select pairwise disjoint nonconstant factors of \(W_j\)
lying wholly in I. Require that each factor be fresh,
meaning that this occurrence begins earlier than every
other occurrence of the same word at j on the entire
linear lap. The lengths can differ. Use their starting
times as A in the observation test defining Q above.
Impose two restrictions.

* All the enclosing stretches of at least L outputs for
  the observations must lie inside I.
* All the site intervals supplying observations lie
  **strictly below q**. Thus every measured bit comes
  from particles on the opposite side of the free cut.

Maximize the resulting covering number over these choices,
using at least one even if no selection is possible.
Write the result as \(Q_{\rm new}\). Then
\[
              Q_{\rm new}=O(nF),\qquad
              F=O\big(M B Q_{\rm new}\big).                   \tag{4}
\]
In particular, under the small M and parameter assumptions
following (3),
\[
                     \log F=\log Q_{\rm new}+o(n).
\]
Thus subexponential growth of \(Q_{\rm new}\) would
suffice for subexponential counting under the same M
hypothesis. This permits testing just the short records
on the periodic strips on the **left** of a cut even
if the factors to its right can be exponentially long.
Neither the required M bound nor a subexponential estimate
for these covering numbers is proved here.

For the first inequality in (4), each fresh factor at j
contains a phrase end by the
[greedy parsing bound](local-history.md#4-bounding-the-number-of-phrases).
The number of ends in the whole word is \(O(nF)\), using
\(\log p=O(n)\). Disjointness gives \(|A|=O(nF)\), which
bounds every covering number in this test.

For the second inequality use the
[leaf interval decomposition](rank-gap-tapes.md#two-bounds-for-the-same-partition)
at a fixed site j. The word \(W_j\) has at most M distinct
binary joins there, with at most M terminal words. One
can take for terminals the single-output leaves, constant
zero words and the words inside the right strips of
nonleaf vertices. This is the same bound as for the
occupancy at j. In detail the mask pair vanishes when
the center is empty. When the center is occupied, neither
incident collision can cross a free cut. Hence throughout
a vertex with cut a and right head q, site \(j<q\) reads
only the left prefix, obtained by joining the children.
Site \(j\ge q\) reads only the right strip on the vertex's
leaf interval. The fixed prefix history through its
width and the free exterior make the resulting words
intrinsic to the vertex. At the root join the sinks
chronologically as in the decomposition.

Count first occurrences at j of nonconstant length-k words.
A join can yield at most \(k-1\) distinct words crossing
its seam. For each remaining first occurrence descend
to the terminal word containing it. This must be a
nonleaf right strip since the factor is nonconstant.
Only the earliest use of that terminal in the expansion
can contain such a first occurrence, as the same word
at the same offset in an earlier use would refute freshness.

Fix this one occurrence of a vertex v and use its leaf
interval for I. The cut a of v stays free throughout I.
Select greedily the earliest available length-k first
occurrence assigned here and discard overlapping starts,
repeating to exhaustion. Each selected word accounts
for at most k assigned starts including its own. For
their set A use (3) restricted to v. The resulting
observations are on the left of the cut of v and their
site intervals can be taken below q. In the proof the
right endpoint of each half-open interval was the first
position just beyond the strip, at most q here. Thus
\(|A|\le B Q_{\rm new}\). Summing over the terminals,
adding the join contributions and at most four constant
words, and dividing by k proves the second inequality.
