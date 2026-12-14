# Unit-speed walkers and the choices at their peaks

The alternating [rank layers](facilitated-sweep.md) have a description
by ordered walks of slopes \(+1,-1\). There is an exact local rule
for **all** the possible walks above a given walk. At each peak choose
one of three letters. There is only one short-leg restriction before
testing the conditions at the two boundaries and at the preceding walk.

The [implementation](gap_walks.py) gives a literal packed counter and
a verifier of arbitrary cyclic families. The number of layers examined
in the counter is still the packed period. A formula below relates the
peaks to support observations in the original time coordinate.

## Scattering

Use edges \(1,\ldots,n\) on the line of vertices \(0,\ldots,n\).
Put \(z_j\) walkers on edge j, with z the gaps after the successive
ones in the Dyck word. The n walkers keep their order and have numbers
\(1,\ldots,n\). These labels index units of **gap**, in contrast to
the particle ranks indexing the gaps.

The vertices used at time s have parity \(n-s\). The walkers all
arrive at those vertices and then take one step. At a boundary
everyone turns back. At an interior vertex receiving a walkers
from the left and b from the right, one walker continues straight
if \(a\le1\) and \(a+b>0\). This is the lowest numbered walker
there. All others turn back. In particular a lone walker travels
straight.

Indeed the numbers leaving to the left and right are obtained by
the pair involution
\[
               (0,b)\ \longleftrightarrow\ (1,b-1),\qquad b>0,
\]
with other pairs fixed. If a is one, the single walker coming
from the left goes straight. If a is zero, one walker from the
right goes straight. This proves the equivalence and preserves
the order, with the walkers going left always the lower numbers.

Start everyone at n at time zero with incoming direction \(+1\).
This initial boundary reflection is idle. Stop at the next time
when every walker turns back. By the idle-layer clock this time
is \(p_n\), since the first positive time uses U. At even stopping
time the midpoint bit is one precisely when just one walker
arrives along edge n. At odd time the bit is zero. Reflecting the
paths at the stop completes the cycle of \(2p_n\) steps.

## Constructing the next walk

Write y and z for two successive walks in order of their labels,
so \(y\le z\). Use any common even period, with positions of
the same parity at each time. At each local maximum \((s,h)\) of
y use one of the following options.

| Letter | Meaning | Required valleys of z |
|---|---|---|
| S | The peak is shared | \((s-1,h-1),(s+1,h-1)\) |
| T | The peak meets a valley | \((s,h)\) |
| O | The two walks are apart | none |

Merge coincident valleys, taking times cyclically. There must be
at least one valley. The only other restriction on this choice
in isolation is the following **unit-leg rule**. At an S, if
\(y(s\pm2)=h\), the position \(s\pm2\) must itself be an S,
testing each sign separately.

Between successive valleys \((s,a),(t,b)\), using lifted times
\(s<t\), set
\[
                   z(u)=\min(a+u-s,b+t-u).
\]
This construction gives exactly the chosen contacts. The walks
coincide at T and at the three positions \(s-1,s,s+1\) of each S.
They are strictly apart everywhere else. In particular z is unique.

### Why these are the choices

At an interior vertex a walker arriving from the right turns
precisely when it has a lower companion. Thus every valley of z
touches y, including at the left wall. If y also turns there
from descending to ascending, or continues in either direction,
the two use a common incident edge. Two walkers using the same
edge rightward must turn together at the right end. This gives
a shared peak one tick away. In the case of opposite turns there
is a T. Conversely a shared peak forces both adjacent valleys
of z, since that walker must turn when meeting the lower one.
A peak of y meeting z can only meet an extremum, for the same
reason. If y rises again immediately after an S, it rises with z
and the next peak is shared. Reversing time proves the other sign
of the unit-leg rule, since the rank gate is an involution.

### Why the construction is sufficient

Each specified valley lies on y. In either direction from any
such point, equality with its rising cone is possible only along
a stretch of y rising at every step in that direction. At a T
there is no such step. At a valley supplied by an S there is
one step toward that peak. In the other direction y either
falls or takes one step to another shared peak by the unit-leg
rule. Hence equality occurs only at the given point and its
adjacent shared peaks.

In particular distinct valleys are strictly farther apart in
time than their height difference. The parity condition gives an
integer peak strictly between them. The formula for z is the
lower envelope of the rising cones of all the valleys, since all
valleys lie on y, a function of slopes \(\pm1\). This proves the
claimed contacts, including repeated copies of one valley per period.
The formula also follows by uniqueness of a single rise and fall
between consecutive valleys.

## An exact test for the full family

Take n cyclic walks with this parity and slopes, staying in
\([0,n]\). They arise by the scattering rule if and only if

1. every valley of the first walk is at zero,
2. every walk after the first is obtained by the construction
   from its predecessor,
3. every peak below n is shared with at least one adjacent walk.

These conditions test the local dynamics. For a specified packed
start also require all positions n at time zero.

For necessity, a lowest walker alone cannot turn from descending
to ascending in the interior. An interior peak requires at least
two walkers from the left. The other claims follow from the
two-walk calculation. Conversely the construction puts the walks
in order. At a common interior vertex every walker except the
lowest turns by the contact description. The lowest cannot turn
from a descent since every interior valley requires a lower
companion. On an ascent it turns if and only if another walker
arrived from the left, by condition 3 and the order of the
departures. This is precisely scattering. Boundary turns follow
from the position bounds.

## Which ordinary phases are peaks?

Use \(X(t)=I^t R_n\) for the inverse trajectory. At cut i let j
be the mass in the first i cells, numbered from zero. The peaks
of walk i in a whole cycle are exactly
\[
     (s,h)=(2t+n-j,j),\qquad 0\le t<p_n,\quad
               X_{i-1}(t)X_i(t)=0.
\]
Use empty exterior cells. For \(i<n\) the letter is S when
\(X_i=0\), T when \(X_i>0,X_{i+1}=0\), and O otherwise.

To see this, associate gate j at time \(s=2t+n-j\) to its use
in inverse sweep t, processing ranks from right to left. At the
packed start the gaps are zero except at n. The gates in inverse
sweeps at negative times scheduled after time zero act only on
these initial zeros until met by the rightmost signal. Equivalently
schedule the inverse sweeps starting at zero by these dates, with
no negative sweeps. The gates sharing a gap retain exactly their
original order, and any omitted early gate at time \(s<n-j\)
sees zero walkers by unit speed.

The initial number arriving from the left at j is therefore
the gap between ordinary particles j and \(j+1\) at time t.
Write \(p_a(t)\) for their zero-based positions, taking
\(p_{n+1}=n\). The labels from the left are
\(p_j(t)<i\le p_{j+1}(t)\), exactly the cuts of prefix mass j.
They all turn at n or at a gap of at least two. This is exactly
the given product test. The next walker shares that peak if
\(i<p_{j+1}(t)\). Otherwise it meets the peak from the right
precisely when the gap at \(j+1\) immediately after its own gate
is positive. Since the gate at j is idle, this says that site i
has one particle on the next inverse row. With its left neighbor
empty and the site positive, the [inverse rule](local-history.md)
gives this exactly when the right neighbor was empty. Finally
j starts at n and increases by at most one per tick, so the dates
increase strictly and stay below \(2p_n\) up to the next root.

Run `python3 -m unittest test_gap_walks`. Tests compare the two
layers on every Catalan word through width nine, the peak and
letter formulas through width 22, and the full local test against
literal scattering on small cyclic families. The single-step lift
is also tested on arbitrary unit walks through period ten.
