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
