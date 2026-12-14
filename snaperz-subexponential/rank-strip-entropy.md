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
