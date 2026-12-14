# A fixed left boundary forces period twelve at low height

Use an even-sector trajectory and the
[height update](rank-native-height.md). Suppose cut zero
is fixed at height zero with an empty site to its left.
Take any interval of rows on which
\[
                        0\le H_j\le4\quad (0\le j\le m).
\]
Assume the usual native parity condition on internal pairs
and the pair across cut zero. The right exterior can vary.

**Prefix theorem.** Trim \(9m\) rows at each end. In the
remaining interval all cuts from 0 through \(m-3\) have
temporal period 12. Moreover among **every six consecutive
cuts** of \(0,\ldots,m\) there is one whose height stays
strictly positive throughout the remaining interval.

**Closed strip.** For an isolated native Catalan trajectory
of width m the period conclusion includes **all** cuts.
Consequently any run of \(18m+13\) low rows forces the
entire orbit to have primitive period dividing 12 and
height at most four. If the orbit is also erodible then
\(m\le4\).

For period, the trimmed interval contains two identical
occupancy rows twelve ticks apart. The sweep is invertible
and these rows enclose a full repeating word of low rows.
For erodibility use [the contact theorem](periodic-contact-transfer.md#1-the-erasure-core-is-visible-in-the-orbits-minimum-prefix-surpluses).
Every prefix must attain height zero on the orbit.
The first six cuts rule this out if \(m\ge5\).
For a concrete period-12 example take
\((1,1,3,1,0,2,0,0)\), of height at most four on the
cycle. Increasing the height allowance by one already
permits the erodible packed orbit at width six, of
period fourteen.

Thus in a [clipped strip query](rank-strip-queries.md)
one can recognize the permanently low case by twelve
sweeps and answer all horizons and first hits by arithmetic
on at most twelve phases. On any other query, **every**
\(18m+13\) consecutive actual rows must have some prefix
excess at least five. This is a restriction on long
queries. We have no upper bound on the number of such
excursions. The same restriction applies to the isolated
left prefix of c particles within an even packed free
gap at c, using \(m=c\). Its rows are distinct throughout
the gap since a repeat would preclude closure. Restriction
at a free cut preserves the native sector after padding
the left prefix with zeros. Indeed a pair split across
the two nonempty parts is impossible, and any pair with
only its first member occupied is forbidden.

## Finite proof

Use the [time graphs](rank-native-columns.md#certificate)
with heights before the site. Begin with two vertices
for the two parities. The height pair is \((1,0)\) at
cuts \(-1,0\), encoding the empty left exterior.
Connect the two vertices in both directions. Extending
by one spatial cut checks the update at the previous
rightmost cut and tests the native pair whenever its
parity is even.

The [certificate](rank_native_wall.py) extends each
graph and takes the projected graphs of all components
with cycles. It repeats from every newly obtained graph.
This closes on **18 graphs**, of size at most 40.
For every extension the following finite properties hold.

1. A time path can meet at most one component containing
   a cycle. Check this by maximizing the number of such
   components on a path of the acyclic component graph.
2. A path through only singleton components has at most
   nine vertices. Every singleton lacks a loop by parity.

On trimming nine rows from each end, the remaining
nonempty path therefore stays in one cyclic component.
Its projection preserves all labels. Continue to the
next spatial cut with this projected path. Thus \(9m\)
rows on each side suffice to make a single sequence of
graph choices for the entire trimmed interval.

For the contact claim retain only graphs with at least
one vertex allowing height zero at their last cut. Start
at any of these graphs and extend only to retained graphs.
The numbers of possible final graphs for runs of one
through six consecutive retained cuts are
\[
                         10,\ 4,\ 3,\ 2,\ 1,\ 0.
\]
Thus some cut among any six stays strictly positive on
the common trimmed interval.

For period, choose any one cut j and mark its height on
the graph path after j extensions. Preserve this mark on
up to three further extensions. The same two path bounds
hold also on these extensions. The numbers of distinct
marked graphs initially and after one, two and three
extensions are \(18,17,17,22\). On each of the final 22,
every 12-step path has equal marks at its ends, checked
by propagating the possible ending marks backwards twelve
steps. This proves period 12 at j whenever \(j+3\le m\).

When the strip ends at m and \(m-j<3\), instead impose the
closed right boundary there. Retain only vertices with
height zero at m. When m is the center of the required
pair, its left height must be one since the exterior
pile is zero. This supplies a necessary condition on
each vertex. Every path on these restricted graphs stays
within one cyclic component, with no transient vertices.
The same lag-12 check passes on all such components for
each of the three possible margins, with 8, 7 and 7
tests respectively.

    python3 rank_native_wall.py
    python3 -m unittest test_rank_native_wall

Use Python with assertions enabled. The [tests](test_rank_native_wall.py)
also compare with literal sweeps on native Catalan cycles
through even width twelve and independently check erasure
on the low orbits.
