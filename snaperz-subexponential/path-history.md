# Verifying a lap with three bits at each visited lattice point

The [path counter](path_history.py) computes the first packed period,
terminal parity and pulse count from n alone. It uses a separate word
for every lattice point the binary path visits. Each visit contributes
three bits. The words have no timestamps or excursion lengths.
The default counter omits every visit at which all n ones have
already appeared.

Let V be the maximum of one and the number of distinct length-k
substrings divided by k over these words and all positive k. Use the
first p−1 ordinary sweeps, including departure from the packed root and
omitting the final step back. The counter takes **poly(n,V) bit work**
including construction. A subexponential bound on V remains open.

    from path_history import Paths
    counter = Paths()
    print(counter.packed(21))
    print(counter.work)

## What is recorded

Write a row x as a Dyck word with a block of x_i ones followed by a zero
for every site. Put L = 2n. At time t let b_i be its i-th bit and q_i
the number of ones through i, indexed from one. The visited vertices
are (i,q_i). Use the [left-to-right Fredkin scan](facilitated-sweep.md).

At i, g is the previous finalized bit, d the current bit after the
preceding exchange, and c the old bit at i+1. Record (g,d,c). At the
first position take (g,d) = (0,1). At the final position take c = 0.
The two new bits are

    (e,f) = (c,d) if g = 1, otherwise (d,c).

Emit e and carry f. The next position's first two fields are (e,f).
Only this exchange changes q_i. Its motion is m = e−d = c−f. At the
last position d = c = 0 and the extra exchange is idle.

## How to read an arrival

For fixed i, q_i moves one step at most per sweep. On two consecutive
visits to the **same vertex**, the second arrival reverses the first
departure, including a stay. This recovers the incoming motion m.
For the first visit away from the initial height, m is the sign of
the difference from that height.

The old bit b_i on a subsequent visit is exactly the **previous d at
that vertex**. For a stay it is the emitted bit d. For a return from
below it is one, and leaving for below required d = 1. The reverse
case has both bits zero. On a first arrival from below or above use
one or zero respectively. For the initial visit use the given bit.

We also know c on the **source** of an incoming motion. For a rise
it was one, for a fall zero, and for a stay it was c on the preceding
record. Every arrival thus identifies its source by the destination
height, m and prior c. All these rules use at most two consecutive
letters of one word, with an initial marker where needed.

## Checking T proposed sweeps

Start with T visits to (1,1). From each (i,j) send the counts of
records with c = 0 and 1 to (i+1,j) and (i+1,j+1) respectively.
Read exactly these prefix lengths. Reject shortages, vertices outside
the Dyck triangle, invalid bits and wrong boundary fields. For each
i the proposed final q_i is the initial one plus all motions on that
diagonal. Require a Dyck endpoint. Include this endpoint as a final
arrival without a departure, using its adjacent bits. Check the
initial and final bits and require that the last departure from
each visited height other than the endpoint points toward it.

Check each (i,j) with i < L against its neighbors. All lists below
are in the order of the single word they come from.

1. For each c compare the (e,f) list at (i,j) with that c to the
   (g,d) list at (i+1,j+c) whose old bit is c.
2. In that neighbor's list, select the records with d = c−m.
   For each possible m, compare their emitted bits to the right
   bits on arrivals at (i,j+m) with descriptors (m, prior c = c).
   Exclude the initial visit and include the endpoint.

The first check partitions the T neighbor records. The second partitions
the T arrivals, since their source descriptions are disjoint and the
first check supplies T matching departures in total. In particular
there can be no unmatched arrivals at a height without a proposed
source. At L all motions are stays.

Here is why these tests suffice. On each diagonal the directed edges
given by the motions balance at each height except for the prescribed
initial and final vertices. Consume the next edge of the current
vertex until stuck. Balance forces the stop at the prescribed end.
Any unused edges would then balance too. Following the last unused
exit from a height with unused edges brings us strictly closer to
the end, which would have to have an unused exit. This is impossible.
Consequently these separate walks exist and use all the records.
The nearest-neighbor return rules above are valid on each such walk.

Induct on time. Initially the bits and the right bits agree with
the given path. If they agree at the current time, adjacent records
are paired in the first check, since earlier ticks have consumed
matching prefixes. Thus the whole scan is correct. Its motions give
the true next heights and its outputs give the next old bits by the
arrival rule. With earlier matches removed, the second comparison
now pairs precisely this tick's neighbor output with the next
arrival's right bit, proving agreement for the next time. This
also proves that a failed test precludes every longer valid prefix.

## Omitting height n

The preceding test describes the full version, `Paths(trim=False)`.
One can omit **all** words at height n. The last one in the input
appears just after a vertex at height n−1 with c = 1. Its gate has
input (e,f,0), obtained from that preceding vertex. The height falls
there exactly when (e,f) = (1,1), equivalently when the preceding
vertex has d = c = 1. Such a fall leaves a one immediately to its
right. At every later index of this zero tail the motion is zero.
Indeed the only way to carry a one past the first gate on the tail
is to send it with control zero at the next gate, where it is emitted.

Thus the count pass discards all messages entering height n and
subtracts the known fall count on the next diagonal when computing
its endpoint. For a stay at height n−1 with c = 1, the neighbor's
next bit is 1−d. Compare this list directly to the corresponding
right bits at arrivals. For a rise into height n no arrival record
is needed. Check that every arrival from height n has right bit one.
The packed count on diagonal n is T minus all retained visits there.

For sufficiency one can induct directly on ticks, scanning each
tick from the left. At the first position a record is available
by the T count (width one is immediate). If a retained neighbor
is needed, the spatial comparison guarantees a pending record
there. Its first unconsumed entry has the required old bit by the
nearest-neighbor rule on the actual visits already made. So that
entry supplies the matching (g,d). Its right bit is correct too.
At time zero this is checked directly. Otherwise its incoming
motion and source c are known from the actual earlier visits.
In the comparison for this descriptor every preceding occurrence
is already matched. The preceding tick's neighbor output therefore
gives this right bit, using the explicit zero-tail rules above
when necessary. This proves correctness of the scan, including
the determined tail. The count pass consequently consumes all and
only the retained records, and the final height formula is exact.
This proof uses no reconstruction of the times spent at height n.

## Discovery and cost

Each comparison is a filtered letter map or a filtered adjacent-pair
map of one concatenation grammar at a time. At a concatenation the
pair map inserts at most one extra letter at the join. Equality and
prefix extraction use the [compressed word routines](local-history.md).
All counts on a lap have O(n) bits.

Vertex (n,n) occurs exactly at the packed root. Disallow it at the
endpoint and at every departure after the initial one. Use the
[separate predictors](level-history.md) with one history per vertex.
A single literal sweep determines the first symbols or detects the
return. When the proposals cover that sweep, binary search for the
longest accepted prefix, bounded by the supply at (1,1). Copy just
the numbers consumed by the check. Progress exhausts a proposal,
requires a literal or finds the return. The phrase and search bounds
in [local history](local-history.md) give the claimed polynomial
cost, with O(n²) histories. Equivalently, subexponential individual
grammar sizes would suffice.

For n at least two, terminal occupancy means a visit to (2n−2,n−1).
Count those visits, adding one for the omitted departure exactly when
n = 2, since the predecessor is (1,n−1,0,...). Take the parity and
apply the [pulse formula](counting-results.md). Width one gives
period one and parity zero.

## Comparison with isolated ranks

The [rank merge bound](rank-merge.md) implies V ≤ poly(n,1+J).
To see this, project its trajectory grammar onto one fixed vertex
(i,j). Write r_a = a + p_a for the binary position of rank a with
zero-based site p_a. A record is present if r_j ≤ i < r_(j+1),
with an infinite sentinel. Then c tests r_(j+1) = i+1. On the output
row, d tests whether the new r_j is at least i, since exactly j−d
particles have already been emitted before i. The control g tests
whether new r_(j−d) equals i−1, with a missing rank giving zero.

At each free split descend into the child containing rank j. If
j+1 is separated, it stays fixed as the head of the right part, so
its two tests are constant. If j−1 is separated, g can involve it
only when d = 1. New r_j is then at most i+1 by unit speed, and the
new binary gap is at least three, forcing g = 0. Thus the projection
uses one child per split. Rank and translation offsets and these
constant flags have only polynomially many values. Temporal joins
concatenate the projected words. For a temporal crop one can also
count retained records on each side and crop the projected grammar.
This gives a polynomial grammar bound and hence the substring bound.

## Reproducing the measurement

    c++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/measure
    /tmp/measure --paths 69

This literal measurement accepts an optional cap on recorded sweeps
and an optional one-based index i after the cap. On the complete
width-69 lap the peak is 74580/19 at (56,32), about 3925. At
width 78 it is 1673580/27 at (63,36), about 61984. The measurement
lists all vertices, including height n. Both maxima are unchanged
by trimming. The [particle visit measure](rank-history.md) is
smaller on both laps.
