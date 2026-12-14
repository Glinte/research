# Paying for a first hit by distinct rows at ties

The [descending jump counter](pulse-lift-dual.md) reduces a packed
lap to first hits and powers on fewer particles. Here both kinds of
requests share a single table. A long wait can be answered without
replaying the intervening sweeps.

Use the [position rule](pulse-lift-extension.md) F with m particles
and uniform positive threshold k. Set \(B=k(m-1)\). A tie at cut i
means the two adjacent positions are equal on the **output** of
a step. Take any contiguous range of at least two particles and
any nonempty interval of steps of the first packed lap such that

* neither exterior cut of the range, if present, ever has a tie,
* every internal cut has had a tie by the final step, and that
  step is the first with this property.

Keep the range's final positions, subtracting its first position.
Pool over all ranges and intervals. Let T be the number of different
lists retained.

**Theorem.** The [table](../../../pulse_lift_ties.py) computes the
packed period and parity of visits to B in
\(\operatorname{poly}(m+k)(1+T)\) bit operations. At k equal to two,
the same bound applies to the whole descending computation, including
the erasure time, all the jump endpoints, and the terminal parity
on each span. No list or hit time is needed as input.

This is a position version of the [rank merge](../../../rank-merge.md)
bound. The [clock comparison](#changing-the-clock) below shows
that T and the ordinary contact count J imply each other up to
polynomial factors at the physical thresholds. In particular the
new bound still needs a sparsity estimate.

## Strict exteriors allow an initial burst

In a step without an output tie at a cut, its right particle
either stays at a gap greater than k on the input or rises by one
at a gap below k. At input gap k the output would always tie.

Consequently, during consecutive steps without a tie at the cut,
the rises are an **initial** segment. Once the right particle
stays, the input gap decreases by at most one per step until the
first tie, since the left particle can rise by at most one. A
gap falling to k forces a tie on the following step. Thus the
initial segment lasts at most B steps. This allows strict
exteriors even when they are too close for an immediate split
into autonomous pieces.

Also every normalized endpoint in T is admissible. Over the output
interval let \(M_i\) be the maximum position of particle i.
At an internal cut before i a tie occurs at least once. Both the
input and output of a tying step are at most the corresponding
previous particle's position plus k. Between ties particle i
cannot decrease, and any increase starts at gap below k. Hence
\(M_i\le M_{i-1}+k\), including the outputs before its first tie.
The first particle of the range is nondecreasing. At the endpoint
it attains its maximum, proving all the translated rank bounds.

## Planning the table

Take any admissible row x. Start with singleton components and
join adjacent components whenever their boundary gets its first
tie. A complete cover runs through the first step leaving just
one component. The return to packed is necessarily a cover end.

At any current component boundary watch for the first **input**
gap at most k. Before this event the left component evolves
without a blocker and the right one with fixed first particle.
The horizon can therefore be tested by asking whether the last
position on the left reaches the site of the right head minus k.
At the boundary event use a single combined sweep. Join all ties.
If any surviving boundary has a head rise, restart **all**
component histories at their new rows. Otherwise keep histories
of unchanged parts and start only the newly joined ones. This
gives at most \(B+m-1\) events per cover, since an external rise
can occur only in the first B steps.

Each frame records the elapsed time, the result up to that time,
the partition, and the birth row, offset and time of every part.
A result includes the endpoint, the maximum last position over
the outputs and a parity mask of last positions over the inputs.
Each link of the completed-cover table goes to its endpoint.
Combine available links into binary powers **in number of links**
as in [rank covers](../../../rank-cover.md#computing-and-reusing-a-cover).
Time horizons in the packed algorithm have \(O(m+B)\) bits,
since a row has a stars and bars representation of length at
most \(m+B\).

Use the [certified read](../../../rank-merge.md#reading-a-certified-prefix)
on these frames and powers. Past completed links, find the last
frame up to the query time, then read the parts over the time
since their respective births. Only the final part supplies the
last-position statistics since its birth. The read tree partitions
the rank set on every descent.

To find the earliest pending event through a horizon, skip known
links and examine the parts of the latest frame recursively,
keeping the earliest pending internal event U. If U is on the
last recorded tick, it is still needed in a retained part. Return
that event. Otherwise the inputs through U are all certified,
subject to the intervening boundaries staying independent. With
no such U use the horizon instead.

1. If a surviving boundary has gap at most k on the last recorded
   row, schedule its event for the very next step when within
   the cap.
2. Otherwise search for the first input reaching a boundary
   threshold using the left child's output maximum and binary
   search up to the last needed input. That maximum can start
   at the child's birth. The right head has been fixed throughout
   its lifetime since every external rise restarts all parts.
   An earlier hit followed by a step would already have caused a
   merge or a restart.
3. Return the earliest such parent event, winning ties with U.
   If none is due, return U when present.

Commit only the event chosen from the outermost request, using
its certified input and one sweep. All continuing parts remain
certified strictly before that step. A retained internal event
on the same step can still be resolved later. This maintains the
[frame invariant](../../../rank-merge.md#finding-exactly-one-necessary-join)
because every provisional independent sweep before the first
parent event is exact. The same rank partition as in a read
bounds the work per search by a polynomial plus construction of
reusable power entries.

A power request stops when its horizon is certified. For a first
hit, check the last-position maximum on the certified prefix
**before** committing the next pending event. If the target is
already reached, binary search and stop without committing that
event. Otherwise the next committed event is no later than the
true hit. An unreachable target is certified by a horizon
\(2^{(k+1)m}\) on m ranks by the finite state bound. The direct
packed counter follows complete covers until it returns.

## Why the charge is on the requested lap

A selected internal event precedes the enclosing event strictly.
Its enclosing component has independent exteriors through the
selected tick. This holds at every level, including when a
normalized key was previously used at a different offset.
Thus each committed frame has a witness on a real packed
interval when the outer queries are taken there. Speculative
searches may read earlier table entries but create no new
component births of their own.

Any newly joined component at a frame is a T endpoint. Indeed
its exteriors have remained strict from this cover's start,
its interior has now seen every tie and at least one cut just
tied for the first time. An unchanged nonsingleton restarted on
a rise also has few possible keys. Use the T endpoint at its
last join and specify the elapsed time since that join and the
number of rises of its own head since the join. Both are at
most B. The rest of the component evolves deterministically,
since the right exterior is strict on all inputs after the join.
The head makes its rises first and then stays fixed. All these
restarted rows are admissible by the same maxima argument.

This accounts for all frame keys, apart from initial requests,
singleton parts and completed link destinations. The latter are
themselves T endpoints. Each key adds at most \(B+m-1\) frames
and \(O(m+B)\) power entries. The direct full-width starts are
distinct until return. This proves the claimed bit bound for
the direct counter.

In a descending jump the first-hit prefix has a strict exterior
and no blocker through the hit. The
[autonomous suffix blocks](pulse-lift-jumps.md#3-suffix-powers-and-visit-counting)
have fixed heads and strict exterior gaps throughout the wait.
Thus both kinds of query have the required real witnesses.
Each jump has polynomially many queries, and the number of
jumps is at most T when \(m>1\). Indeed in each
[increasing jump](pulse-lift-jumps.md#2-a-boolean-mark-and-an-increasing-sequence-of-ranks)
the last old mark must disappear. A mark disappears only by a
zero, which ties the entire prefix, or by copying a new mark
across a tie. Hence every cut has tied in the jump. The first
full-width tie cover inside each such interval gives a distinct
packed phase, by disjointness and primitivity. The
[equality of jump counts](pulse-lift-dual.md#one-jump-for-erasure-and-one-per-further-contribution)
gives the same bound for descending jumps. This finishes the
charge for their initial requests and all smaller computations.

## Changing the clock

A useful equivalent quantity counts nodes in a description of
the lap. Permit explicit steps, time concatenation, restriction
to a time interval and simultaneous composition of translated
adjacent rank ranges separated by a cut with no ties throughout.
The minimum node count S satisfies
\[
  S\le\operatorname{poly}(m+k)(1+T),\qquad
  T\le\operatorname{poly}(m+k)S .
\]

Indeed every certified read and frame in the direct algorithm
can keep this description with polynomial overhead. Between
frames the surviving boundaries have input gaps greater than k.
Restrict each component's history to the desired time window,
combine the independent intervals, and append the single actual
event step. Singleton repetitions use binary doubling.

Conversely, call a set of factors sufficient if every range and
output interval with ties at all its internal cuts has some
output on the interval whose restriction to the range is in the
set, up to translation. Here the exteriors are unrestricted.
Using all factors at time concatenation seams and explicit
steps is sufficient. Descend with the interval and range until
a seam inside the interval or a literal step is reached. A
simultaneous rank split cannot separate the range, by the tie
hypothesis. This charges polynomially many factors per node.
From a factor hitting an actual T witness, specify either that
it is the desired endpoint or a cut tying for the first time
on the final step. In the latter case specify also how many
further steps the head rises before staying fixed, at most B.
As both exterior gaps are already strict, this data determines
the output at the next tie of the chosen cut. Hence only
polynomially many T endpoints are possible per factor.

### A diagonal with bounded time displacement

At physical width n, use ordinary positions \(P_i(t)\) on the
packed lap and threshold-one positions \(x_i(t)\) on their packed
lap. The [site diagonal](pulse-lift-clock.md#2-turning-ordinary-erasure-into-a-rank-deletion)
gives
\[
             x_i(t)\le z\quad\Longleftrightarrow\quad
             P_i(t-z)\le z .
\]
This choice of origin gives \(x(0)=0\), by unit speed back
from the packed root. The inverse uses the same tests at
time \(t+z\). A tie of x at position z between ranks i and
\(i+1\) corresponds exactly to
\[
             P_{i+1}(s)=P_i(s+1)=z,\qquad s=t-z.
\]
Indeed the two threshold tests for the tie give the weak
inequalities in opposite directions, and \(P_i(s+1)\le P_{i+1}(s)\)
by the rank gate. This is precisely a J or D of the right
particle. An ordinary contact in the sense of
[rank merge](../../../rank-merge.md) can also be U. But a U
ends in a tie, so the following step of that particle cannot
be F. Within n more steps there is a J or D since a run of U
has length less than n. Thus corresponding contacts in the two
clocks are displaced by at most \(2n\) in either direction.

Here is the detail needed to transfer a sufficient set between
the two descriptions. Start with a requested range and interval
in the target clock, with a contact at each internal cut.
Enlarge the interval by \(3n\) steps on each side in the source
clock. Use enough copies of the source lap to contain this
interval, costing \(O(n)\) extra joins. Every internal cut has
contact in the enlarged interval. Descend in the source
description as above, retaining the **whole enlarged interval**
until a seam in it is found. Choose the target time in the
original interval nearest the seam. It is at distance at most
\(3n\), and every source sample needed to recover its row
lies in the enlarged interval.

Therefore per source node only polynomially many different
target factors can be required. Specify the rank range in
the node, its translation into absolute positions, and the
bounded time offset from the seam. These determine the desired
factor by the diagonal. This argument works in either direction,
using the ordinary free-cut description and sufficient set of
[rank merge](../../../rank-merge.md#a-converse-for-decompositions-in-time-and-rank)
for the ordinary side. It gives polynomial comparisons between
the unit-threshold T and ordinary J.

### Folding even widths

For \(n=2m\), [duplication](../../../wall-returns.md) puts a
threshold-two row w at time t into the unit row at \(2t\) by
duplicating each rank. At \(2t+1\) the second member of each
pair is raised by one if the following position is larger, using
the strict final sentinel. A tie across pairs therefore comes
from a threshold-two gap zero or one. Gap one implies a tie at
that cut in the preceding \(2m\) steps. In fact if the preceding
output was also strict, getting gap one requires a right-head
rise, the previous gap at most one, and a left rise too. Trace
back through such steps until a tie is found. More than \(2m\)
rises are impossible.

Thus the same enlarged-interval argument applies after scaling
time by two, with padding \(4n\) on both sides. A unit range
uses all pairs it meets, and the last odd-time split needs at
most one additional bit if the following pair lies outside.
In the reverse direction use complete pairs. All within-pair
cuts have ties at even times and the cross cuts receive the
ties of the smaller system. Integer rounding and the parity of
the selected source seam cost only a constant number of choices.
This proves polynomial comparison of the paired T with J as
well. No subexponential growth bound for either statistic is
known.

## Measurements

These cold tables count literal sweeps at all sizes. Reads and
searches are additional work. The direct computation uses
complete covers at the top level, and the descending computation
uses the table only in first hits and powers.

| Physical width | Paired period | Direct keys | Direct sweeps | Descending keys | Descending sweeps |
|---:|---:|---:|---:|---:|---:|
| 28 | 3,760 | 245 | 740 | 166 | 916 |
| 34 | 4,460 | 233 | 751 | 202 | 846 |
| 36 | 18,793 | 994 | 3,754 | 919 | 4,236 |
| 40 | 10,803 | 1,701 | 5,322 | 1,593 | 5,878 |
| 42 | 92,722 | 13,444 | 47,007 | 13,226 | 51,530 |

At width 42 the descending computation also makes 2,227,151
certified reads. These counts do not imply a runtime advantage
over direct simulation.

    from pulse_lift_ties import Ties, count
    for n in (28, 34, 36, 40, 42):
        direct = Ties(2)
        print(direct.packed(n//2), len(direct.frames), direct.work)
        desc = Ties(2)
        print(count(n, desc), len(desc.frames), desc.work)

Run `python3 -m unittest pulse_lift_ties_tests` for comparisons
against literal first hits and powers, including a horizon over
\(2^{120}\), and checks against both packed counters. The
[tests](../../../pulse_lift_ties_tests.py) also check the strict
burst property, witnesses for every direct table key at three
thresholds, and the diagonal tie test through physical width 20.
