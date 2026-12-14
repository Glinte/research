# Particle visits separated by sampled suffix minima

The [rank visit counter](rank-history.md) can split the visits of a
particle to one position according to selected particles on its right.
The split uses [median graph coordinates](rank-geometry.md). It takes
one extra integer between zero and n on a tie. The counter keeps no
word specifying the interleaving of the split lists.

Use zero-based ranks and sites. Choose a set R of sampled ranks. For
positions p_i put d_i=i−p_i. At rank i the node is

    L_i = (d_i, min(d_i,...,d_r) for r in R with r>i in increasing order).

For each rank and node take one word, in order of departures from that
node on the first p−1 sweeps of the packed lap. Each letter gives

1. the ordinary [rank record](rank-history.md) consisting of the motion,
   right gap before and after the sweep truncated at two, and elapsed
   time after a previous U starting far at this node,
2. the number b of sampled minima in the node strictly raised on
   replacing the initial d_i in those minima by d_i+1. Exclude the
   first coordinate d_i itself from this count.

Thus b is the number of sampled ranks r>i such that **every** depth
strictly after i through r exceeds d_i. It vanishes unless i and i+1
occupy the same site.

**Theorem.** Write S for the number of nonempty words and Z for the
largest ratio of distinct length-k substrings to k in a word, taking
both quantities at least one. The [counter](carry_return_profiles.py)
computes p, the pulse bit and the physical count in deterministic
poly(n,S,Z) bit work. The sample set is the only parameter besides n.

    from carry_return_profiles import ProfileHistories
    counter = ProfileHistories()
    print(counter.packed(15, samples=range(0, 15, 2)))

Taking no samples recovers the original position visit words. Taking
all ranks gives the complete median labels, except for depth zero
where the node consists of zeros. The growth of S and Z for this
choice is open. If |R|=o(n), then S is subexponential automatically,
since every node is a weakly decreasing list, giving at most

    n binom(n+|R|+1, |R|+1)

possibilities. It would even suffice that some sequence of sample
sets with |R|=o(n) has Z=exp(o(n)). Enumerate subsets by increasing
size. At stage h give the first 2^h counters 2^h steps each. A
favorable subset has index exp(o(n)), so the first completed counter
gives the answer in exp(o(n)) total work.

## A tree instead of a line

Use U for a move one site left, D one right and F,J for stays as in
the [rank motion table](rank-history.md#checking-the-gap-fields).
In a node L=(a,l_1,...,l_m) the first coordinate is the depth. Its
parent at a>0 decreases a by one and clips each l_j to at most a−1.
Its possible children increase a by one and change the first b of
the entries l_j from a to a+1, with b ranging from zero to the
number of l_j equal to a.

A D goes to the parent and a U to child b. Stays preserve the node.
Indeed a change at an earlier rank does not yet touch these minima.
A change at a later rank toggles the depth between its updated
predecessor's depth and one more. Every sampled minimum using that
changed rank already includes the predecessor, so is unaffected.
In particular a previous U starting far returns to the same node
on the first return to its old position.

To read T departures from offered words, use the [last-exit
test](rank-history.md#reading-the-walks) on this tree. At a proposed
endpoint v with k departures, select these k letters. Traverse away
from v. Across each edge require as many departures towards v as
selected in the other direction, plus one if the edge separates v
from the origin. At each new node select the shortest prefix supplying
the required count, with zero meaning the empty prefix. Check for
shortages. These prefixes have the correct balance. After walking
from the origin until stuck one is at v. The unused edges balance,
and the last unused exit at any other node with leftovers points
towards v. Following such exits forces an unused departure at v,
which is impossible.

The length so obtained is strictly increasing with k until the
first failure. Start v at the origin. Binary search for the latest
visit to v through time T. If it is earlier than T, the next departure
identifies the neighbor of v towards the endpoint. Continue at that
neighbor. The search follows a simple path. Even a final node with
no offers can be found. Each reached node with positive departures
must have an offered word. Testing its possible edges takes only
O(n) counts, so the procedure never needs to build the full tree.

## Matching motions on a pair of trees

Take neighboring particles X,Y with X on the left. If Y has node B,
write L(B) for the node obtained by duplicating its first coordinate
if Y's rank is sampled, and leaving it unchanged otherwise. Put e=1
in the first case, zero in the second.

* At gap one with Y at B, X must be at L(B).
* At a tie with Y at child h of B, X must be at L(B) with b=h+e.

Both statements follow by taking the minima. In the first case the
depths agree. In the second, X has depth one below Y. Conversely
X's node, gap zero or one and b determine Y's node. For this
reconstruction, if Y's rank is sampled a near or tied node at X
must have first sampled value equal to X's depth. A tie must have
b>=e. Require these local checks.

Use the same [local motion table](rank-history.md#checking-the-gap-fields)
and comparisons on stays, U departures and D returns as on the
position line, with each directed edge tested separately. The
previous departure at a node specifies the arriving edge, since
a tree walk must return from that same side. At a first visit use
the edge towards the packed origin, whose entries are all i at rank
i. In particular every first D arrival is from the packed branch.
Give every walk its final arrival computed from all endpoints,
checking the endpoints themselves against the minima formula.

At each X node L(B), compare the sequence of predicted Y motions
from gap one with Y's departures at B arriving at gap one. Compare
the predicted Y motions on ties with b=h+e to Y's departures at
child h of B arriving in a tie. Y knows its arriving left gap from
its own previous motion, exactly as on the position line. Any
unmatched list must be empty.

One more test is needed. The independently supplied tie markers must
pick the **actual** Y child in chronological order.

## Reading new ties

At X's node L(B), compare the list of b−e on arrivals from a Y
move U with the branch numbers of U departures at Y's node B.
The arrivals can be identified in the X word alone. Among arrivals
with gap zero take precisely those following a D departure at this
node or a departure here with right gap one. Use the same rule for
the final arrival. At a first arrival from the parent, count it if
tied. At the packed origin and a first arrival from a child, a tie
uses the maximum possible b and is not counted.

To verify this test, a U into X from its parent landing on a tie
also moves Y by U. On a stay the new tie occurs precisely for F
from gap one. For a return from a child, the matching departure
here was U. If its gap was one then Y waits until moving U on the
return. If the gap was far, no tie results. If the gap was zero,
Y comes back with the **same** child when tied. Indeed throughout
the excursion X's depth is above a, so Y cannot move down to depth
a before the final tick. The child at depth a+1 remains an ancestor.
This reasoning applies also at a first D arrival from the packed
branch. On a stay retaining the tie the child likewise stays fixed.
Require equality of b on every retained tie of these two kinds.

Conversely, during synchronized replay every U of Y from B lands
with X at L(B), on a new tie. The list comparison therefore identifies
the child on the two sides at the same ordinal. On a retained tie,
the comparison with the previous departure fixes it. This prevents
an incorrect marker from redirecting the replay into a different
Y word.

## Wait lengths and construction

A U of X from gap one or far leaves all sampled minima unchanged.
In particular the only child used for these openings is child zero.
Every completed wait of Y at B is measured on X's word at child
zero of L(B). Group there by D exits. At D from far ending at gap
zero, take two plus the intervening stays and the elapsed fields
on inner returns, as in the [wait calculation](rank-history.md#comparing-the-two-clocks-of-a-wait).
Match the result to the length of the F run at B plus the closing
Y motion U. At D from far ending far, match it instead to the elapsed
field on the next visit to the parent. Allow one unmatched duration
if that next visit is the final arrival without departure. At all
other children a D from far is impossible.

These tests synchronize each pair by induction through ordinary
ticks and whole waits. At a contact, both walks agree on the nodes
and gap, and on the marker if tied. The projected motion tests
therefore use the same ordinal. At a completed wait the duration
comparison gives a common next contact time. A wait unfinished on
one side cannot be complete on the other, since the total counts
of completed waits at the two matching nodes agree. During a wait
Y's node is stationary. At the next contact the new-tie test or
the retained marker identifies the two nodes again. This proves
exactness of replay. In particular every successful prefix has
the unique deterministic motions and per-node records.

The comparisons use one- and two-letter projections and sums between
separators. The [grammar operations](local-history.md#5-compressed-operations-and-total-work)
apply with polynomial overhead in n and S. Use one online predictor
per visited word. Discover a new word at the first literal visit.
For an elapsed time, the tree prefix test with endpoint and departure
count specified gives the time of the prior visit. Detect the return
by forbidding a second visit by the last particle to position zero.
Each candidate prefix independently determines its visited nodes and
their word lengths. At the last rank, visits to node (0) count the
occupied terminal, including the input to the final returning sweep.
At width one take the pulse bit zero. This uses precisely the
[rank discovery argument](rank-history.md#compressed-evaluation-and-discovery)
with S predictors and polynomial verification cost, proving the bound.

## Checks and measurements

The [tree tests](test_carry_return_profiles.py) compare node updates
against every Catalan row through width eight. They also check
shortages, prescribed prefixes, tampered markers, a compressed replay
of 2^32 laps less three ticks at width seven, and discovered records
against ordinary sweeps. For literal measurements, use

    g++ -std=c++17 -O3 local_history_measure.cpp -o /tmp/snaperz-measure
    /tmp/snaperz-measure --profiles 35 8

A positive step s samples zero-based ranks divisible by s. Step zero
selects none. An optional row cap and one-based rank restrict the run.
For each one-based rank the [measurement](local_history_measure.cpp)
reports its number of nonempty nodes, then the zero-based particle
position and the numerator and denominator at a maximizing node.
The [checks](test_local_history_measure.py) compare with explicit sets
of substrings at steps 0,1,3 through width 15.

| n | No samples S | No samples Z | Step 8 S | Step 8 Z | All S | All Z |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | 496 | 7657/9 | 1723 | 7657/9 | 14593 | 26019/36 |
| 35 | 630 | 12003/9 | 4480 | 53086/46 | 29978 | 50547/40 |
| 50 | 1275 | 25510/13 | 23434 | 153797/90 | 75137 | 154704/90 |
| 69 | 2415 | 42178/13 | 63243 | 277191/83 | 194491 | 278176/83 |

For the last three widths at step eight the maximizing node is at
rank 17, position 16, just after the [sixteen-cell section](section-prefix-recognizer.md).
Its depth is zero, so every sampled minimum vanishes. No sample set
can split those visits. The markers themselves can still change their
substring complexity. At width 69, for example, Z increased.
