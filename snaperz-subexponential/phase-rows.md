# Discovering the phase of a state from its possible endings

The [counter](phase_rows.py) constructs a table of the canonical
states with their exact times. It reads a **state** as its input,
one cell after another. It can count without listing the states
or stepping through the times.

Use inverse time. Put \(F(x)=t\) if \(x=I^t R_n\) with
\(0\le t<p_n\), and \(F(x)=\infty\) otherwise. At each cut, for
each prefix \(a\) which occurs on the lap, set

\[
      m(a)=\min_b F(ab),\qquad R_a(b)=F(ab)-m(a).
\]

A row \(R_a\) lists all possible endings with their **relative**
times. Take \(d_i\) to be the number of different rows at prefix
length \(i\) and \(d=\max_i d_i\). In particular
\(d_0=d_n=1\).

**Theorem.** From \(n\) alone one can construct \(F\), find
\(p_n\), count terminal visits and compute the physical pulse
count in deterministic \(\operatorname{poly}(n,d)\) bit work.
The construction needs at most

\[
                 \sum_{i=0}^{n-1} (n+1)d_i d_{i+1}
\]

first-error corrections. The growth of \(d\) remains open.

This allows a different transition table at each depth. Even the
table sizes and the set of possible values of each cell on the lap
are discovered during the computation. A bound on the width of
a supplied deterministic additive representation would suffice
without a separate bound on the cost of finding it.

## Weighted diagrams

A path from the source to the sink reads all cells once, in order.
Each node has at most one outgoing arc per letter. The function
value is the sum of costs on the path, or infinity if the path is
missing. Use a single sink, remove dead nodes and pull the minimum
remaining cost back from each node to its incoming arcs, including
an initial cost at the source. Thus costs on arcs are nonnegative
and the minimum suffix cost at every node is zero.

In this form two prefixes at the same node have the same normalized
row. Conversely the exact rows give a diagram with one node per
row at each level. The arc for \(c\) at \(a\) has cost
\(m(ac)-m(a)\) and points to \(R_{ac}\) if \(ac\) occurs.
Both are determined by \(R_a\). Consequently \(d_i\) counts the
minimum possible number of live nodes at depth \(i\).

For normalized nodes \(u,v\) on the same level define

\[
 D(u,v)=\min_{b:u(b)\ne v(b)}\min(u(b),v(b)).
\]

An empty minimum is infinity. This table is easy to compute from
the sink up. For a letter present at only one node use its arc cost.
When two arc costs differ, take the smaller one. Some ending achieves
that cost and the other side cannot achieve it there. For identical
costs add the cost to the distance of the two destination nodes.
Take the minimum over letters. This also compares whole diagrams
by treating their initial costs as a single extra arc.

## Learning from an initial segment

Suppose a diagram \(G\) agrees with \(F\) below time \(T\). This
means that all entries of cost strictly below \(T\) on **either**
side coincide. They need not be the only finite entries of \(G\).
Call a prefix visible if \(m(a)<T\). Its exact minimum and its row
below \(T-m(a)\) are known from \(G\).

At each depth order visible prefixes by their first times. There
are no ties, since only one state occurs at each time. Keep a prefix
\(a\) as a representative if no earlier prefix agrees with its row
below \(T-m(a)\). Otherwise send it to the **earliest** agreeing
prefix. That prefix is itself kept. If an earlier one agreed with it
at its own longer horizon, transitivity at the shorter horizon
would contradict the choice.

These decisions have three useful properties.

1. Every kept prefix is the earliest of its true row type. It stays
   kept at every later horizon because each earlier prefix already
   has a distinguishing witness.
2. A kept prefix has a kept parent. If \(a\) is sent to \(a'\),
   then for any visible \(ac\) one has
   \(m(a'c)-m(a')=m(ac)-m(a)\). The row at \(a'c\) agrees with
   that at \(ac\) below \(T-m(ac)\), and \(a'c\) is earlier.
3. For any prefix, its destination can only move **later** in the
   order of first times as \(T\) increases. Every earlier rejected
   candidate remains rejected. This applies also to the final
   choice of itself as a representative.

Thus the algorithm needs only one-letter extensions of already
kept parents. From each such parent, using its original node in
\(G\), take all arcs giving first time less than \(T\).
Consider these extensions in order of first times, comparing each
against the previously kept nodes on its level by the table \(D\).
The earliest agreeing prefix is present by properties 1 and 2.
Copy the arc with its original cost and the chosen new destination.

The result \(H\) agrees with \(F\) below \(T\). Prove this from
the sink upwards. At a kept parent each outgoing letter has the
correct minimum if visible and cannot produce an entry below the
threshold otherwise. On a copied arc the destination gives the
correct row below \(T-m(ac)\), by induction at the destination's
own, at least as long, horizon and the comparison accepting the
arc. This proves the claim at the source.

## Getting the next correction without knowing any times

Start from the all-infinite function \(H\). Given the current
prediction form

\[
     G(R_n)=0,\qquad G(x)=1+H(Ax)\quad(x\ne R_n).
\]

The unique solution of \(G=H\) is \(F\). On the canonical orbit
this follows by induction from the packed state. A finite value
on another cycle would have to increase strictly around that cycle.
One may work on all nonnegative length-\(n\) words, since the sweep
is a permutation on each finite mass shell.

Construct \(G\) by composing the diagram with one sweep. For each
node of \(H\), group completions by the incoming value \(c\) at
the next gate. If the required output is \(a\) and the next
incoming value is \(d'\), recover \((c,b)=g^{-1}(a,d')\).
Make an arc for the unread letter \(b\) into the corresponding
child diagram. This is deterministic since \(g(c,b)\) is unique.
At the last cell the carrier itself is the required output.
At the top the initial carrier is the first input letter.
Normalize, add one, and replace the value at the packed state
with zero by copying its path. Every carrier is at most \(n\).
Indeed the predictions have total mass \(n\) on every finite
path. This holds initially and is preserved by the sweep. When
two prefixes are identified in the learning step, their common
first ending proves they have the same mass, preserving the claim.

If \(H=G\), stop. Otherwise let \(t=D(H,G)\), with the initial
costs included. Then **\(G\) agrees with \(F\) up to and including
time \(t\)**. In fact if the first error of \(H\) against \(F\)
is at \(s\), applying the displayed rule makes every error occur
at time at least \(s+1\), since \(F\) satisfies that same rule.
Hence \(s=t\). Use \(G\) at threshold \(t+1\) for the next learning
step. This handles spurious entries, even if several have the same
time or if the first error is later than the entire lap.

## Work and checks

A correction must change a copied arc or insert a new one, since
it corrects an actual error. The initial step inserts the path of
the packed state. Each kept parent and letter has a fixed cost on
first insertion. Its destination moves through at most \(d_{i+1}\)
true representatives by property 3. This proves the correction
bound. Every cost copied is a difference of actual first times,
so even before certification a path costs at most \(np_n\), with
\(O(n)\) bits. Table sizes, comparisons, normalization and the
construction of \(G\) are polynomial in \(n,d\). Finally count
paths in the certified graph and those with final letter one.
The [terminal parity identity](canonical-membership-counting.md)
gives the pulse count.

The [tests](test_phase_rows.py) compare the table with every
Catalan state through width 13 and check the learned widths
against direct minima. In a separate test the binary counter
on 96 bits, with the most significant digit read first, gives
just one row per level. Feeding the learner only through the
first error on each round recovers all \(2^{96}\) times in
97 corrections. Its full table is used as the error oracle in
that test. The Snaperz counter uses the one-sweep equation.

At Snaperz width 16 the period is 466, the largest level has
120 nodes and 440 corrections are used. At width 13 the period
is 129 and the learner makes 135 corrections, including one at
time 214. Small examples do not show a large saving.

## Choosing the best interval tree during discovery

The [tree counter](phase_trees.py) can decide which variables to
combine first, using only the verified part of the current prediction.
For any nonempty interval \(S\) of sites, take assignments \(a\) to
\(S\) and put the whole complement on the columns. Define
\(m_S(a),R_{S,a},d_S\) as for prefixes. Write

\[
      d_*=\min_{\text{ordered binary trees on the sites}}
             \ \max_{\text{nodes }S} d_S .
\]

**Theorem.** From \(n\) alone one can find the packed counts and
an optimal tree for \(F\) in \(\operatorname{poly}(n,d_*)\) bit
work. The predictor uses \(O(n^3 d_*^3+n^2 d_*)\) corrections.
The tree may change on every correction.

The model is a deterministic calculation from leaves to root.
At a leaf use the cell value. At a join use the two child labels.
Each table entry supplies one label and one nonnegative cost.
A missing entry rejects the state. Successful paths sum the costs
at all nodes. A node with one possible live label can still contribute
different costs through its different entries.

Two assignments to \(S\) producing the same label have the same
possible contexts and their total times differ by a constant over
these contexts. So at least \(d_S\) live labels are necessary.
We prove sufficiency even when the time function has to be learned.

### Tables for a fixed tree

Use the visible representatives as before at **each interval**
separately. At a leaf try all \(n+1\) letters. At a join try just
the pairs \(a,b\) of kept child assignments. Indeed, if \(a\) is
sent to an earlier \(a'\), any visible assignment \(ab\) matches
the earlier \(a'b\) to its whole visible horizon, by fixing \(b\)
in their corresponding contexts. The first times differ by
\(m(a)-m(a')\), just as for one-letter extension. The same holds
for the other child. Thus every kept parent is in the grid tested.
The list of kept representatives and their order depend only on
the interval and the threshold. In particular they are independent
of the split and of all lower choices.

If \(ab\) has first time \(t<T\), send this table entry to the
earliest agreeing representative \(c\) of first time \(s\) at the
parent. Charge cost \(t-s\). Leaves charge the analogous difference
for a letter. In a context \(z\) this substitution changes

\[
           F(ab,z)\quad\text{to}\quad t-s+F(c,z).
\]

These agree below \(T\) on either side by the row test. An invisible
entry can be rejected outright. Apply substitutions up the tree,
keeping all earlier costs. Since these costs are nonnegative the
agreements still hold at the original threshold. The sole kept
assignment at the root has first time zero. Hence the prediction
is correct below \(T\). With all times visible this construction
also proves sufficiency of \(d_S\) labels per node.

### Changing the tree

Start with the exact packed singleton and bound one. At each new
threshold try to build a table within the width bound for every
interval, shortest first. For an internal interval choose a feasible
split minimizing the larger child-tree width. If no split is
feasible discard this interval. At any chosen split stop if the
number of kept representatives exceeds the bound. Split independence
shows that this gives the minimum feasible width. If the root fails,
double the bound and retry. Never decrease the bound, which stays
below \(2d_*\).

At a first error consider the **old** tree rebuilt at the new
threshold, even if the algorithm ultimately chooses another one.
Its prediction through the error must change. If a node exceeds
the current width bound, charge this to an increase in the number
of kept representatives at that interval. Otherwise a table for
an old split must change. Name labels by their actual representative
assignments so inserting a new label does not rename old ones.
Each leaf letter and each pair of kept children at a split is
inserted at most once and moves only to later destinations.
Its cost is completely determined by its destination and the
first times, which are fixed. Across increasing thresholds with
an interval still feasible there can be at most \(2d_*\) kept
representatives there in total. Once the number exceeds the final
bound that interval never appears again. There are \(O(n^3)\)
splits with \(O(d_*^2)\) possible child pairs each and \(n(n+1)\)
leaf inputs. This gives the stated correction bound. At termination
the chosen tree minimizes true width, since even the visible lower
bounds it minimizes are attained by an exact diagram.

### Making all queries against the previous tree

As before use \(G\) from a single sweep applied to \(H\).
The old tree suffices during an entire new prediction, including
queries for intervals crossing any of its splits. The queries are

* the minimum of \(G\) over all completions of a fixed assignment,
* the earliest difference between two such functions after
  subtracting their respective minima, on the **same** exterior,
* the earliest difference between \(H\) and \(G\) on the same input.

Evaluate one or two copies on the old tree. In the first two
queries fix the requested letters at their leaves. For the other
leaves use every common input value. The sequential gates for
\(G\) have a message between adjacent sites. It is zero for no
action, one for an incoming push or \(-1-b\) for a pull that
requires the next site to have value \(b\). Guess a pull's amount
at the sending site and check it at the receiving one. A receiving
site produces output zero after a pull. In the other two cases
use its value plus the message as the current pile. Zero stays
zero, one pulls, and a larger pile pushes. At the final site use
the current pile unchanged. Both exterior messages are zero.
For a fixed input this gives exactly one valid sweep. A copy for
\(H\) uses the input unchanged with all messages zero.

At each interval in the old tree group evaluations by the two
boundary messages per copy, the resulting labels including rejection,
and flags for matching the packed input on that interval.
Join by matching the internal messages and applying the old table.
Rejection is absorbing. Keep the sum of costs even in a rejecting
copy, using zero for a missing rule. The root alone finally sets
a rejection to infinity, adds one in a swept copy and overrides
that copy by zero at a packed input.

For a minimum keep just the cheapest cost in each group. For
comparisons keep at most four pairs of costs. For each of the
two cost directions keep a cheapest pair and a cheapest pair
with a **different difference** between the two costs, if any.
For any fixed exterior, each final cost, unless rejected or
overridden, is the local cost plus a constant. If both are of
this form a mismatch excludes just one local difference.
Thus the cheapest remaining cost in each direction is retained.
For a rejected or overridden value a single minimum suffices here.
In the override case the matching packed flag fixes a whole input
on the interval, which also fixes the other input because the two
copies differ only on prescribed letters. With boundary messages
fixed the partial computation on each is unique. The argument
applies at every pruning step, with the sibling included in the
exterior, so it remains valid at a join of two pruned tables.
This proves polynomial cost in the previous width and \(n\).
The code also keeps a first minimizing exterior with the minimum,
to skip comparisons already distinguished at offset zero.

### Other cuts

An interval tree can improve exponentially over a specified
prefix order, even on a simple finite list. Use words
\(xx^{\mathrm{rev}}\) with \(x\) of length \(k\) and time equal
to its binary value. At the central prefix cut there are \(2^k\)
different rows. Grow an interval from the middle, adding the two
matched bits in succession. A complete centered interval has one
live row and an unmatched bit raises this to at most two.
The [tests](test_phase_trees.py) include this example, a comparison
with direct optimization on packed laps through width seven and
queries with non-Catalan completions. No asymptotic bound on
\(d_*\) for the packed start follows.

More generally allow any node to be a union of at most \(k\)
intervals and minimize width \(d_*(k)\) over these trees. There
are \(\exp(O(k\log(1+n/k)))\) such subsets and at most the square
of that many joins. Keep messages only at their boundaries in
the query calculation. Pull messages at different edges specify
values of different input cells, so on a mass-\(n\) input the sum
of their amounts is at most \(n\). Impose this bound locally
and keep the total mass in each copy at every subset, requiring
\(n\) at the root. When comparing two assignments of different
mass their visible rows are already distinguished at zero.
Otherwise all common contexts worth checking have the prescribed
mass, since the finite predictions preserve mass by the first
ending argument. Thus these restrictions preserve every query.
The number of message tuples is at most
\(3^{O(k)}\binom{n+O(k)}{O(k)}\) by weak composition.
The proof gives bit work

\[
       \operatorname{poly}(n,d_*(k))\,
           \exp(O(k\log(1+n/k))).
\]

The implementation uses \(k=1\). Dovetailing the algorithms for
\(1\le k\le n\) costs a polynomial overhead, so even the choice
of \(k\) need not be supplied. A sublinear \(k\) with
subexponential \(d_*(k)\) would suffice.

## Searching all fixed gate orders at once

The [layout search](phase_layout.py) optimizes both the tree and
the sweep schedule. Number the gates by proper cuts \(1,\ldots,n-1\).
A schedule uses each gate once. Write

\[
      h_1=0,\qquad h_{i+1}-h_i=
      [\text{gate }i+1\text{ precedes gate }i].
\]

Extend by dummy heights \(h_0=h_n=0\). Every string of these
increments is possible, since any orientation of a path is acyclic.
For each profile the [fixed-order conjugacy](gate-history-retiming.md)
gives the phase function \(F_h\) on the rows retimed to read prefix
mass at cut \(i\) at ordinary time \(-h_i\) relative to the original
row. The packed root is unchanged. The period and full-lap terminal
count are unchanged, since the last site sees only a cyclic shift.

**Theorem.** Minimize the maximum number of normalized rows over
all fixed gate orders and all ordered binary trees, giving \(d_{**}\).
The period, visit count, pulses, an optimal order and an optimal
tree can be computed in \(\operatorname{poly}(n,d_{**})\) bit work.
No layout or width bound is required as input.

### Excluding many layouts with one failure

For \(S=[i,j)\) the number \(d_S\) for \(F_h\) depends on the
profile only through \(h_i,h_j\).

Indeed two profiles agreeing there can both be raised to their
pointwise maximum, leaving these cuts fixed. In a profile still
below the target choose a cut \(v\) needing increase at minimum
current height, breaking ties towards the right. Its left neighbor
has the same height. A lower neighbor would also need increase.
Its right neighbor, if proper, is one higher, since an equal one
would also need increase. In particular \(v\ne1\). One inverse
gate at \(v\) raises its height by one. The left prefix mass is
sampled at the old time and the right prefix mass at the new
time, exactly the inputs of that inverse gate. This is also the
[cut transformation](cut-time.md) specialized to decreasing
time offsets. No gate crosses either boundary. Hence the two
retimings differ by one permutation on \(S\) and another on its
complement. The full phase tables differ only by row and column
permutations at this cut, proving the assertion. This argument
also works with more components when all their boundary heights
are fixed.

Search at trial bound \(B\), starting with \(n\), since the head
takes every value from one to \(n\) and these have distinct masses.
Keep a list of forbidden tuples \((i,j,h_i,h_j)\). Find any
tree and profile avoiding these tuples by an interval calculation.
For each interval and choice of endpoints, allow a leaf precisely
when its step is legal, and a join when some split has two allowed
children with matching height at the shared cut. Remove all forbidden
tuples. Reconstruct any root witness if one exists.

Run the learner on just that tree and order. The ordinary sweep
query needs only one modification. At a site with the right gate
earlier, compute the right transfer on the initial cell, then
receive the left gate's transfer on the result. The pull equality
is checked at the receiving gate's actual input. Thus the same
two-message table applies. For mass \(n\) every message involves
at most \(n\) particles.

As soon as a node needs \(B+1\) visible representatives, forbid
its tuple and restart the trial. A disagreement already observed
cannot be repaired by any continuation. Thus the tuple really
needs more than \(B\) labels in **all** the excluded layouts.
Each trial takes polynomial work even when it fails. Before the
first oversized node all its kept labels and their destinations
obey the correction bound with \(B\) in place of the true width,
with at most one final unsuccessful update. There are \(O(n^4)\)
possible exclusions per bound. If no root witness remains,
increment \(B\) and restart. The first successful bound is exactly
\(d_{**}\).

The [tests](test_phase_layout.py) check every gate order at width
five, the independence of interval counts from interior and exterior
choices through all 64 profiles at width eight, and the optimum
against direct enumeration through width six. At width seven
the optimal width is ten, reached in 153 trials. In fact for
widths three through nine a literal check gives the same optimum
with the ordinary gate order as with the best profile, respectively
3, 4, 6, 7, 10, 12 and 13. Whether changing the gate order gives
a large saving in this particular problem is open.

## Measurements by literal enumeration

The [measurement](phase_measure.cpp) lists all states of a lap.
It can calculate \(d_{**}\) without enumerating all the profiles.
Use this only to study the growth parameter. The discovery
algorithms above do not require these data.

For a fixed interval \([i,j)\) at two proper cuts, set \(d=h_j-h_i\).
Take the first \(d\) steps inside the interval to increase the height,
the remaining ones flat, and take flat profiles outside the interval.
Measure all phases relative to the left endpoint's height \(h_i\).
The left exterior therefore comes from time \(t\), the right exterior
from time \(t+d\). For intervals reaching an end use a flat profile
and measure time relative to the sole proper endpoint. These choices
are valid because the independent exterior permutations can be
performed with the head offset free, after rotating time accordingly.
In detail, extend the proof of raising a profile to permit raising
cut one too, using the fixed zero mass on its left. Compare with
the profile constant at \(h_i\) to the left and at \(h_j\) to the
right before subtracting the common offset. This comparison still
fixes both boundaries.

For each assignment to the interval make the chronological list
of exterior values paired with the cyclic gaps to the next entry.
Equality of these lists, starting at their first visits, is exactly
equality of normalized rows. Shifting the origin one step rotates
just the list containing that time. A rolling hash selects candidate
matches and all matches are checked entry by entry. In particular
the number of distinct rows changes by at most one per unit of
common shift. For a prefix or suffix there is only one exposed
endpoint, so the change from the ordinary order is at most \(n-2\)
for \(n\ge2\). For a general interval the relative shift \(d\)
may also change.

| Width | Period | Prefix | Suffix | Best interval tree | Best with gate order |
|---:|---:|---:|---:|---:|---:|
| 11 | 64 | 23 | 25 | 21 | 20 |
| 16 | 466 | 120 | 121 | 71 | 71 |
| 19 | 936 | 181 | 283 | 99 | 94 |
| 24 | 942 | 234 | 336 | 114 | 114 |
| 28 | 7520 | 1725 | 1645 | 432 | 424 |
| 31 | 115318 | 35705 | 31814 | 8786 | 8782 |
| 35 | 201661 | 76299 | 74963 | 24964 | |
| 37 | 386156 | 200714 | 199143 | 66444 | |
| 45 | 729889 | 569634 | 570857 | 281947 | |
| 50 | 439822 | 197433 | 205906 | 73498 | |
| 69 | 1125011 | 557615 | 568820 | 329456 | |

At width eleven the optimal tree width decreases from 21 to
20 after the first four gate heights zero are followed by
1, 2, 2, 2, 2, 2. Thus gate order can help. The difference is
small in these examples. A blank entry means unmeasured.

Compile with C++17 and give a cap on the number of states.
For example,

    g++ -O3 -std=c++17 phase_measure.cpp -o /tmp/phase_measure
    /tmp/phase_measure 31 120000 --orders
    /tmp/phase_measure 69 1200000

The program retains the lap, prefix and suffix classes and working
arrays in memory. Width 69 used about 840 MiB. The [checks](test_phase_measure.py)
include direct enumeration of all 512 order profiles at width 11.
The measured widths concern exact additive phase tables. They give
no lower bound for membership alone or for counting without phases.
