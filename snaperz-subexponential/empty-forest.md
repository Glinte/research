# The shape of empty runs determines the packed lap

Keep **only the ordered forest**, with no masses or times, of the
[physical pulls](wall-schedule.md) on a packed lap. Its shape and
the width n determine every support bit and hence the whole lap.
One can recover the pulse count from the explicit shape in linear
many arithmetic operations. A reflection recovers which last
children have smaller mass.

There is also a construction bound starting from n. For this
bound mark one bit at each node, indicating the smaller final
child. Write the marked ordered forest as parentheses with the
bit on the opening parenthesis. If this **one word** has a binary
concatenation grammar of size G, the packed period and physical
count are computable in \(\operatorname{poly}(n,G)\) bit
operations. The grammar need not be supplied. The bound also
holds with G the size of a dictionary of marked tree types with
grammars of their child lists and of the root list.

These two conclusions have different scopes. An explicit unmarked
forest is sufficient to decode. The compression theorem uses the
marks. The [implementation](empty_forest.py) decodes compressed
marked forests and accepts explicit unmarked ones. Its physical
encoder can take a full lap. The counting theorem uses the
[support counter](support-mirror.md) for discovery. The growth
of G remains open. On individual wall returns, even
[one bare chain](wall-unary.md) has exponentially many possible
markings at a common mass. A bound on the packed forest could
still exploit which returns its orbit visits.

## A forest in inverse time

Use sites \(0,\ldots,n-1\) and inverse time beginning at the
packed root. At each site \(1\le h<n\), make one node for each
maximal nonempty run of **zeros** of the occupancy. Number them
from zero in cyclic order, with node zero containing the root.
On the integer time axis it starts at \(1-h\) and has length
\(2h-1\) by the forward and inverse ramps. For width one the
forest is empty and the period is one.

Consider the pair (L,S) of support bits at \(h-1,h\).
As in the [increment transfer](gap-transfer.md), one node spans
a block consisting of

* k empty ticks at S, \(k\ge1\),
* a ticks of 01, \(a\ge0\),
* b ticks of 11, \(1\le b\le n\).

Indeed when both sites are positive the left remains positive,
and the right can only turn off with the left positive. A pair
stays positive for at most n ticks, by erosion of the positive
run to its right. At the terminal site \(b=1\). Every site
is active sometime by contact, and no internal site can be
perpetually positive by the prefix increments. The head is
always positive.

Attach the nodes at \(h-1\) to their parent at h, using the
onsets of the lower empty runs in this block. Those contained
in the k ticks are the **inside children**. There is also
one **after child** of length a exactly when \(a>0\). The k
ticks start and end at 10. Consequently these are whole runs,
and the block and child orders are compatible across the
chosen origins. The roots are the nodes at \(n-1\) in order.

### The two lengths determined from below

Write \(1,\ldots,f\) for the inside children, using subscripts
for their lengths. Then
\[
  k=1+\sum_{j=1}^f(k_j+1)+\sum_{j=1}^{f-1}a_j,\qquad
  a=\begin{cases}
       k_{\rm after} &\text{if the after child exists},\\
       0 &\text{otherwise}.
     \end{cases}                                               \tag{1}
\]
The inside children start at offsets
\(1+\sum_{r<j}(k_r+1+a_r)\), the after child at offset k.

For proof, if \(k>1\), the left site has pile one on the first
tick. A larger pile would activate S immediately. On the preceding
tick both sites were positive. Hence that left pile was already
one with its own left neighbor positive. The latter remains
positive through the first empty tick, making L zero on the
second. At the other end the left pile has at least two on the
last empty tick. Its preceding value must be zero since a
positive pile facing an empty site resets to at most one.
Between consecutive inside children L is positive but its pile
must stay one. At its first tick with its own left neighbor
positive it vanishes on the next step. This gives exactly
\(a_j+1\) intervening ticks. It also proves \(k=1\) when
there are no inside children, including the head boundary.

Thus the root list alone, after (1), yields
\[
       p=\sum_{\rm roots}(k+a+1),\qquad
       \text{terminal visits}=\sum_{\rm roots}(a+1).
\]
Terminal visit parity gives epsilon for \(n>1\).

## Recovering the mark from the shape

At a fixed level let \(f_j\) be the inside count and
\(r_j=[a_j>0]\), using the node index j at this level.
The bare child count is \(c_j=f_j+r_j\). Then
\[
         f_{-j}=f_j,\qquad r_{-1-j}=r_j.
\]
To see this use the [walk at cut h](gap-walks.md).
Ticks other than 11 give its peaks. The k ticks give a
cluster of peaks shared with the next walk, with consecutive
members two layer ticks apart at the same height. A break
between empty runs cannot join two such clusters, since at
least one intervening tick is 11 and a positive transfer
ends the first empty run. Equivalently, two shared peaks of
equal height two layer ticks apart differ by exactly one
ordinary tick. The \(a_j\) remaining peaks before the next
cluster are precisely those not shared upwards.

Reflection about layer time zero fixes the cluster containing
the packed root and reverses the order. The number of peaks
in each intervening gap is preserved, giving
\(a_j=a_{-1-j}\). Within a cluster, a peak is shared with the
lower walk exactly when L is zero. Indeed the prefix masses at
the two cuts are then equal at this tick, and a shared peak
requires the same ordinary time and height. The inside count
is the number of runs of these lower shared peaks. It too
is preserved by reversal.

At \(h\ge2\) the initial cluster contains just the one lower
empty run about the root. Hence \(f_0=1\). Recover all marks by
\[
      r_0=c_0-1,\qquad r_j=r_{j-1}+c_j-c_{-j}
                          \quad(1\le j<\#\text{nodes at h}).
\]
Nodes at \(h=1\) have no children. The calculation works
level by level in linear total work on explicit lists.

### Agreement with the forward pull trees

Index forward pulls at cut h from phase \(-h\). An active pull
is exactly a birth at h under inverse time. Thus the pull
with index j is the end of empty interval \(-j\), using
the exclusive endpoint in inverse time. Its
[forward duration D](wall-schedule.md) until the site becomes
positive again equals \(k_{-j}+1\).

By the forward child rule all full-mass children occur inside
this empty interval, and precisely those lower pulls are
full-mass children. Equivalently the site h is then empty
and all the mass through h remains strictly before it.
Their number is \(f_{-j}=f_j\). The possible reduced child
occurs after the spills, strictly before the next pull. In
inverse time it ends the lower zero run beginning at the
birth of the **next** forward pull, so its existence bit is
\(r_{-j-1}=r_j\). At every level the two arity lists and
marks therefore agree in their specified orders. Both forests
start with the first child of the first parent at each
nontrivial level. Hence the marked ordered forests coincide,
even though the interpretations of a node refer to opposite
time directions.

## Why a compressed marked forest suffices

Two statements about compression need justification. First,
the usual child list representation and the marked parenthesis
word can be converted in polynomial work in the width and
description size. Replacing each reference by its bracketed
definition gives the word. Conversely fix a binary concatenation
grammar. Each nonempty occurrence of an entire tree either
straddles a rule seam or lies in one child. Descending to the
first case gives at most n distinct whole trees per rule,
since trees crossing one seam are nested. The following
construction also recovers their child lists.

Parse each grammar fragment into a list of unmatched closing and
opening parentheses, with maximal balanced forests between and
outside them. At most \(2n\) parentheses remain unmatched because
the full nesting height is at most n. Joining two fragments
concatenates the adjacent forests. Match each newly joined pair
of opposite parentheses in order from the seam outwards,
introducing a node with that enclosed forest as its child list.
The open parenthesis carries the bit. Use a single grammar
letter for the new node when assembling the next list. Thus even
without identifying equivalent definitions only \(O(n)\)
additional symbols and list operations are needed per rule.
Splitting off an after child takes one substring operation.

Second, do not expand all descendants or charge a separate
product of grammar sizes at each level. The following construction
uses one table indexed by a list rule and a depth. The durations
in (1) are computed first by sums on child lists with a correction
at the last child. In particular a list X has weight
\[
                        W(X)=\sum_{j\in X}(k_j+1+a_j).
\]

### Recover every b from differences of starts

Place the nodes of a list at the successive partial sums of W
before their letters, starting at zero. This places the roots
correctly relative to the first one since the terminal b is one.
It places inside children correctly after a translation by one
relative to their parent. Place an after child separately at k.
These placements use the same list grammar no matter how deep
the requested descendants are.

For a node or list and a requested descendant depth, store
the following summary of the nodes at that depth.

* The first and last starts relative to the local origin.
* The last node type, left pending.
* A grammar of all earlier node types with their b values.

Empty summaries are allowed. A single node at depth zero has
both starts zero and an empty grammar. Use the child placements
to reduce positive depth by one. At a list concatenation translate
the right summary by the left weight. For any two consecutive
nonempty summaries with the starts in the same coordinates
the missing b on the last node of the left one is
\[
             \text{first right}-\text{last left}-k-a .
\]
Finish this one record and concatenate. Close the final record
on a level using the first start plus p. Every start, difference
and length uses \(O(n)\) bits on a packed lap. This gives
polynomial-size grammars for the node types **jointly** with
the b values on each individual level.

### Adjacent supports, with one run annotation

From a parent at h output the pair \((s_{h-1},s_h)\) in inverse
time. For the first k ticks start with 10. For each inside child
j append \(k_j\) copies of 00 then one 10 and, except after the
last child, another \(a_j\) copies of 10. Next append a copies
of 01 and b copies of 11. Formula (1) proves the lengths. Mark
the first 10 after each child zero run by its \(a_j\). With an
after child mark the first 11 by that child's corresponding a.
All other marks are zero. Thus every positive run of the lower
site begins with a mark giving its own duration without a positive
left neighbor. At the last site use its \((k,a,b)\) record
directly with an empty right exterior. Rotate each stream from
its known start \(1-h\) to time zero.

For every nonhead site, split each positive run at this mark
length. This recovers the [three support bits](support-mirror.md)
\(S,U,LS\) used by the counter. At the head the last bit is
zero. Long annotation lengths require no table of possible
counter values. For each rule keep its unfinished positive
prefix and suffix, and the converted middle. At a join finishing
a run, take its initial mark, slice at that offset and apply the
two letter maps. A wholly positive fragment is held as one
unfinished run. Substrings, letter maps, concatenations and
binary doubling for repeated letters all have polynomial cost.
This proves the claimed grammar bound and hence the counting
theorem. The uncompressed words also recover the whole physical
lap by iterating the local rule from the given packed start.

## Checks and measurements

Run `python3 -m unittest test_empty_forest test_wall_interior`.
The [decoder tests](test_empty_forest.py) compare both encodings
with the three bits at every time through width 24. They also
use a root list repeated by 71 doublings for random access
to compressed histories. The repeated test returns the duration
of the supplied list. Read a primitive period only from a single
primitive lap.

The [reverse sweep scanner](wall_schedule_measure.cpp) identifies
equal subtrees separately per level. In marked mode flags are
computed from the masses, which are then discarded. The runs column
counts runs of identical symbols over one child list per distinct
marked type and the root list. These counts give upper bounds on
grammar sizes up to a polynomial factor in n.

| n | Period | Marked types | Marked list runs | Unmarked types |
|---:|---:|---:|---:|---:|
| 16 | 466 | 109 | 199 | 90 |
| 24 | 942 | 140 | 305 | 120 |
| 31 | 115,318 | 7,458 | 26,217 | 6,270 |
| 34 | 8,920 | 445 | 1,576 | 376 |
| 35 | 201,661 | 16,288 | 46,673 | 13,913 |
| 43 | 2,232,314 | 323,697 | 878,920 | 281,993 |
| 47 | 21,589,350 | 2,780,181 | 8,193,740 | 2,461,433 |
| 50 | 439,822 | 55,727 | 221,778 | 46,708 |
| 69 | 1,125,011 | 149,174 | 695,118 | 126,435 |
| 70 | 72,898,596 | 4,877,592 | 14,541,874 | 4,218,284 |

    g++ -O3 -std=c++17 wall_schedule_measure.cpp -o /tmp/snaperz-forest
    /tmp/snaperz-forest --shape 16 24 31 34 35 43 47 50 69 70
    /tmp/snaperz-forest --bare 16 24 31 34 35 43 47 50 69 70

Add output columns three and four for the type count. Column six
is the run count. The [scanner tests](test_wall_interior.py)
compare all its fields with a separate physical construction
through width 22 and at widths 26, 30 and 34.
