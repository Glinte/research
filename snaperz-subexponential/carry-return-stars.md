# Active profile visits with one group per idle interval

Combine the [sampled profiles](carry-return-profiles.md) with a
restriction to [active rank events](mass-kernel-events.md). While
a particle stays idle, its right neighbor either stays idle too or
moves on a star consisting of one profile and its children. The
counter checks such a segment from counts and last exits at the
participating nodes. It needs one word per active profile and
retains elapsed times.

**Theorem.** For any sample set R, take the words below on the
first p−1 ticks of the packed lap. Let S count nonempty words, and
Z be the maximum number of distinct length-k substrings divided
by k in a word. Round both up to at least one. The
[counter](carry_return_stars.py) computes p, epsilon and the
physical answer from n in deterministic poly(n,S,Z) bit work.

    from carry_return_stars import ActiveProfiles
    table = ActiveProfiles()
    print(table.packed(13, samples=range(0, 13, 2)))

With o(n) samples the number of possible nodes is subexponential.
As in the profile theorem it would suffice that **some** such choice
has Z=exp(o(n)). One can dovetail all choices ordered by increasing
cardinality. The growth estimate remains open.

## Events

Use zero-based ranks, depth i minus the position at rank i, and
the [profile tree](carry-return-profiles.md#a-tree-instead-of-a-line).
Write L for the node of a particle X. The first entry is its depth
a. The other entries are running minima through the sampled ranks
on the right. A U increases depth to a+1, taking child b, where b
is the number of sampled ranks before the first later depth at most
a. A D decreases depth by one and goes to the parent. Both J and F
stay at L. Only F is inactive.

At rank i>=1 emit a letter at L on each active departure. It gives

* the motion, gap to the right before and after the tick truncated
  at two, branch number b and elapsed field of the ordinary profile
  record,
* the number h of consecutive F ticks immediately **before** this
  departure, and one bit indicating the start of a group at this node,
* the group of the right neighbor's events since the previous active
  tick of X, described below.

For the elapsed field use the previous active departure at L. If
that was a U from a far right gap, give the time from that U to
its matching D **inclusive**. Any h ticks between the D and this
letter are excluded. In all other cases use zero.

The first particle, rank zero, is stationary and has no words.
Rank one is active at every tick and uses start bit zero. Use zero
gap and branch fields and empty groups at the last rank. At the
first tick all ranks above zero are active with h zero and empty
groups. At n=1 take period one and epsilon zero directly.

## The star in a group

Consider a consecutive pair X,Y with X of rank i>=1. Every active X
tick starts a group, including that tick and all following X ticks
of type F up to the next active X tick, excluded. The summary of
this group is attached to the **next** X letter. There is one final
group still pending at a positive time horizon.

Throughout a group X has a fixed **output** profile L. Use s for its
gap to Y after the starting tick. For s far, Y is inactive throughout,
so the summary is empty. Otherwise Y is active throughout. It stays
in contact with a stationary X on the later ticks.

For a node B at Y, define L(B) by duplicating its first coordinate
if Y's rank is sampled, leaving it unchanged otherwise. Write e for
this sampling bit. Each active Y event has a base B given by

* its departure node on U,
* the parent of its departure node on D or J.

The new X node is L(B) in all cases. Indeed a U of Y goes from gap
one relative to the updated X to a tie. A D or J acts from a tie.
At gap one Y has node B, and at a tie with X marker b it is at
child b−e of B. These are the [sampled minima identities](carry-return-profiles.md#matching-motions-on-a-pair-of-trees),
which apply at the intermediate stage too. Thus Y takes a walk on
the star at B for this entire group. The center emits U to a child.
A child emits J to stay or D back to the center.

The start bit on a Y letter says that it is the **first** departure
at this Y node in its current X group. Equivalently X has been active
strictly after the preceding Y departure at this node through the
present tick, counting a first departure as marked.

For each vertex visited as a source in the group, store its first
and last steps and its count of each kind of step, including the
selected child on U. Also store the type of its first step from the
following table. The other departures there must have type SAME.

| Type | Y event | Previous base relative to B |
|---|---|---|
| RISE | U after U or J | parent |
| FALL | D or J after D | the departing child |
| RESUME | U after a positive idle interval | same |
| SAME | all other events | same |

Use the preceding **active** motion at Y. Initially use J. A positive
idle interval is allowed only after D and before U. The previous base
column follows by looking at the two steps at their common vertex.
Inside a group X is fixed, so the base is unchanged and no Y event
resumes. All the counts together and the clock fields take polynomially
many bits since p<4^n.

## Reading the proposed words

Each rank follows its profile tree on active departures alone.
Give a letter weight 1+h. Find the longest offered prefix fitting
the requested duration T, by binary search on the number of active
events. The [tree reader](carry-return-profiles.md#a-tree-instead-of-a-line)
returns the per-node lengths for such a count, so weights can be
summed independently. Treat any time left over as an idle tail.
Require a first event for T>0, no initial idle tick and no idle time
at rank one.

Check the endpoint positions and the entire endpoint profile array.
Append at each endpoint a virtual arrival with its actual gap, branch
and idle tail, and with the pending group recovered as follows.

At each Y node the previous departure identifies the previous active
motion on arrival, including the packed first-arrival convention.
Compute the types in the table. Read separate projections onto U
and onto D,J, each split into chunks by the start bit. Require the
first letter of each nonempty projection marked. Reject any unmarked
type other than SAME. Summarize each chunk as above. On the X word
at L(B), take the list of summaries at the corresponding vertex,
omitting appearances with no departure there. Require equality with
the Y chunk list. At X's endpoint alone there can be one additional
chunk per vertex. Together these additional chunks supply the
pending group. No first or final entry requires guessing.

## Checking the intended star segments

Use the [ordinary motion table](rank-history.md#checking-the-gap-fields)
on every active X departure. Retain the comparisons on directed
profile edges, matching an outgoing gap to the gap immediately
after the corresponding arrival, **before** the ensuing h idle
ticks. That gap is far for an empty group. For a nonempty group it
is one if the first Y event is D and zero otherwise.

As usual, previous departure at this node identifies the arriving
motion. An actual idle run can follow only a D arrival, and its
next active departure must be U. If the preceding departure here
was U, require the incoming D to obey the following rules.

| Right gap on that U | Input and output of the returning D |
|---|---|
| Tie | one to tie or one |
| One | far to tie |
| Far | far to far |

Use a fictitious U from a tie with the maximum branch for first
arrivals by D. First arrivals from the parent are by U. At the
packed starting node require an initial tie with maximum branch.

Each nonempty group has to start at a specified vertex and with a
specified type. Use the incoming motion of X and its **input** gap.

| Incoming X motion | Starting Y vertex | Type |
|---|---|---|
| U from tie | center | RISE |
| D from one | child b−e where X arrived from child b | FALL |
| D from far ending tied | center | RESUME |
| J | child b−e given by the preceding J marker | SAME |

Indeed a returning D from one follows a U from a tie. The Y child
index is retained since Y could not descend to the center while
X stayed above the starting depth. The other entries follow directly
from the motions. For U from a positive gap and D ending far require
an empty group.

Require a nonempty group to have length h+1 and to end at the
center for current gap one, or at child b−e for a current tie.
An empty group after an actual arrival requires current gap far.
In the nonempty case check flow balance from start to end and
require the last exit at every other participating vertex to point
towards the end. At all vertices except the start the first type
must also be SAME. These checks force a walk consuming precisely
the supplied ordered chunks. Indeed stopping early leaves balanced
unused edges. Their last exits towards the endpoint would force
an unused departure there, contradicting the stop.

## Why these are the chronological events

Fix a base B. In Y's actual active walk reconstructed from its own
words, projection to that base is itself a walk on the star. Excursions
off the star return to the same vertex before the next projected
event. Start at the child towards the packed origin if B is a strict
ancestor of that origin, and at the center otherwise. Thus the
ordered step lists at the vertices determine the projection uniquely.

The nonempty X groups at L(B) concatenate to just such a walk.
At a packed ancestor the first arrival by D uses the packed child.
At the packed node itself the first X motion is J when Y exists.
Off the packed branch the first arrival uses U and starts the star
at its center if active. For continuation, an X departure with a
tie is J or U, and in both cases the next segment starts at the same
child. A departure from gap one is U or D. The next nonempty segment
starts at the center. Any intervening empty segments have far right
gaps and can only be followed here by another empty segment or an
entrance at the center by U. This proves concatenation, including
an initial string of empty segments. The per-vertex comparisons and
uniqueness now identify the entire projection to B.

There remains an order across bases. List the intended Y events on
the X timeline, with target L(B) the output X node. The four allowed
types of starting step give the previous target in this list. RISE
comes from the parent, FALL from the corresponding child, and J
retains the target. For RESUME the previous target is identical:
the entire Y wait is one X excursion out of this node and back.
To see this using only X's checks, a U from one opens a far gap.
Each deeper U starts far and its matched D keeps the gap far.
Immediate stays are idle, and the original returning D alone ends
the wait. The same description holds up to the horizon in the
absence of that D. The initial previous target is the packed X
node. Within a group every preceding target is unchanged.

By the previous-base column, mapping each base B to L(B) gives
the same lists of previous targets in Y's own active chronology.
This uses that parent truncation commutes with L and child h of B
maps to child h+e of L(B). For each target the two lists are equal
in order, by the already matched star projections. These lists
determine the target sequence. From the initial target and counts
of outgoing and incoming transitions compute the final target, then
read the previous-target lists backwards from there. This is the
[edge ordering argument](mass-kernel-positions.md#recovering-the-order-across-target-positions)
on a tree. Hence every Y event has the correct ordinal, including
the ones during X's idle runs.

## Synchronizing elapsed time

Each RESUME must follow exactly the idle interval computed at its
partner X. Use the [profile duration check](carry-return-profiles.md#wait-lengths-and-construction).
On child zero of an X node, sum h plus the elapsed fields between D
exits, including the closing D letter. At a D from far add two to this
sum. These are the opening U and the closing D. While the right gap
is far, X's only other visits to this child are idle stays or openings
of inner excursions. The stays are counted by the h entries, and
each inner excursion contributes once, on return. A D from far is
forbidden at nonzero child indices.

For a D from far ending far, compare that sum including the two
with the elapsed field on the next active visit to the parent. Allow
one completed duration without such a field if the parent is the
endpoint awaiting its next departure. For a D from far ending tied,
compare instead with the idle length plus one on the resuming U
of Y at center B. As before compare ordered lists for each base
separately. Induction on inner excursions makes all these sums exact.

The two timelines now agree. Each completed idle interval is matched
by event number and duration. Any remaining idle time is fixed by T.
This proves synchronization for each pair independently, so the
motion table gives precisely the deterministic sweep. It also
justifies the provisional idle tails and the interpretation of
each group boundary.

## Compressed evaluation and discovery

The checks use single-letter or adjacent-letter projections, sums
and projections of groups between markers. For the last operation
keep the summary of the first and last chunks, a grammar for all
interior summaries, and whether the first letter is marked. Joining
two pieces either separates their adjacent chunks or adds their
counts and retains the outermost steps. Each summary has O(n)
counts with O(n) bits each. Thus the checks and the ordered word
comparisons take polynomial work on the supplied grammars.

Use one online predictor per word with the [ordinary search and
charging proof](rank-history.md#compressed-evaluation-and-discovery).
The total offered length at rank one bounds a proposed extension.
Forbid a second departure at the packed last node and a return in
the endpoint. Each positive return has an active departure there
on the next tick. To produce a literal letter, recover the pending
groups as above. Summed weights give each rank's latest active time.
The weighted prefix through the prior departure here gives the time
needed for the elapsed field and the start bit. Each predictor has
O(Z log²(p+1)) phrases. The search therefore takes poly(n,S,Z)
work including discovery. Read the midpoint if p is even.

## Measurements

    g++ -std=c++17 -O3 local_history_measure.cpp -o /tmp/snaperz-measure
    /tmp/snaperz-measure --stars 35 8

Use the [profile sampling convention](carry-return-profiles.md#checks-and-measurements).
The [scanner](local_history_measure.cpp) measures complete nonreturning
prefixes or accepts a cap and optional one-based rank. Here the
ordinary column uses the original position visit record.

| n | Ordinary Z | Step 8 S | Step 8 Z | All S | All Z |
|---:|---:|---:|---:|---:|---:|
| 31 | 7657/9 | 1722 | 5535/6 | 14592 | 1788/4 |
| 35 | 12003/9 | 4479 | 20872/24 | 29977 | 10901/20 |
| 50 | 25510/13 | 23433 | 49649/45 | 75136 | 49706/45 |
| 69 | 42178/13 | 63242 | 82523/49 | 194490 | 82646/49 |

In the last three rows both choices attain their maximum at one-based
rank 18, position 16, one rank beyond the corresponding maxima of
the version keeping all F visits. The smaller Z comes with more words.
These ratios alone give no speed ordering of the counters.

The [movement counter](carry-return-stills.md) also skips J ticks.
It compares threshold words for the lengths of tie runs and uses
per-child counts for the runs inside idle groups.

The [tests](test_carry_return_stars.py) compare prefixes at three
sampling choices against ordinary sweeps, perturb each record at
widths two through five, check explicit timing and flow errors, and
read a compressed history longer than 2^22 laps. The first letter
after a return carries the pending group at the packed row, so the
long test repeats the second lap after an initial first lap. The
[measurement tests](test_local_history_measure.py) independently
compare counts and maxima with sets of substrings through width 15.

## Comparison with rank decompositions

Let J count [first rank endpoints](rank-merge.md). For any fixed
sample set the two profile ratios, keeping every visit or only the
active ones, satisfy

    Z_all, Z_active <= poly(n,J,S_active).

In particular for o(n) samples a subexponential J estimate implies
both profile criteria. This argument leaves open a bound for all
samples on S_active itself.

First, the number of nodes with ordinary visits is at most S_active+n.
A visit word with no active departure consists entirely of stays. Its
node must therefore persist from its first appearance through the
end of the observed prefix. There is at most one such node per rank.

Use a [description in time and rank](rank-merge.md#a-converse-for-decompositions-in-time-and-rank)
with polynomially many nodes in n,J, and restrict to the observed
prefix. We can assume every used piece has a full occurrence in
that prefix. To see this, push interval restrictions down to their
children, memoizing by piece and pair of time endpoints. Every
interior endpoint comes from a restriction boundary somewhere
above it. One specified boundary descends at a time split into at
most one child as an interior point. At a rank split it descends
on disjoint rank ranges. Thus at any depth it has at most n copies.
The depth and number of originating boundaries are polynomial, so
the numbers of endpoints and pairs are polynomial as well. This
eliminates the restrictions without a superpolynomial cost.

Give each remaining piece variants for the actual rank and site
translations, and for the profile of the first external particle
on its right if present. All exterior cuts are free on the output
ticks. That external particle uses F and its profile is constant,
including the first input. This one profile supplies every sampled
minimum extending beyond the piece. It also specifies the external
particle's position, so it gives the initial boundary gap even on a
first input with contact. At a rank split the initial row of the
right child and the external profile give the context for the
left child. The right child's first particle is inactive throughout.
Thus the active groups across the split are empty. The bit requiring
a preceding active neighbor is never queried on the first particle
of the right child. In particular no history of the entire exterior
is needed. The number of variants is polynomial in n,S_active.

Within each variant construct grammars for the nonempty visit lists
with the first records provisionally initialized at the start of the
piece. Rank splits simply take the children with the indicated
contexts. At a time join, concatenate the lists. Only the following
updates are needed.

* Record first and last visit times per node and first and last
  active times per rank. On all-visit lists the first elapsed field
  on the right can now be supplied from the last visit on the left.
* On active lists also keep, at the first event of each node, the
  time of this particle's most recent active event strictly earlier
  in the piece, if any. This gives the end of a crossing inner
  excursion. If absent there, take the last active event on the
  left. The beginning is the previous departure at this node.
  The h field changes only at the first active event of each rank.
* For the start bit at each node, record whether the preceding
  particle has been active through this node's first active event
  of the piece. At a join also check if its last active time on the
  left is later than the previous visit to the node on the left.
  Only the first event at the node on the right can need a change.
* Keep the summary of Y's active events strictly before the first
  X activity and from the last X activity onwards. If X has none,
  retain a single summary for the whole interval. These are parts
  of single groups. Their vertex counts add and their first and last
  steps combine in order. The types can be computed at single ticks
  from the two motions and input gap. An X motion U gives RISE,
  a D from far gives RESUME, a D from one gives FALL, and a stay
  gives SAME. Only the first X activity on the right can need the
  combined group.

These summaries update by translating times and taking the available
earlier or later entry as appropriate. The changes use single-letter
patches and joins, hence polynomial grammar size. The substring
bound follows by counting substrings crossing grammar rule seams.
