# When can complementary paired columns lift to saturation?

A doubling on the [singleton cycle tree](height-rows.md) has old
period d if a column of primitive period d has a lift of period 2d.
A saturated column has every positive value immediately followed by
its predecessor integer. These are precisely the levels where the next
lift splits or doubles.

**Computer-assisted theorem.** After a doubling of old period d>=8,
the next **saturated** column on any branch is at least 106 levels
later. In particular successive doublings are separated by at least
106 levels from then on. This strengthens the [34-level bound](clock-lift-doublings.md)
and delays even the first opportunity for a split.

[Section 6](#6-using-the-same-gap-bound-for-all-branches-together)
bounds the **total** number of cyclic words on all branches by
2^(t/106+o(t)). [Section 7](#7-a-finite-bound-by-comparing-two-windows)
makes the error O(t/log t). Both use the exchange test of
Section 3. [Section 5](#5-counting-every-cyclic-word)
gives the earlier O(2^(t/45)) bound by finite gap exclusions.

[Section 8](#8-counting-the-first-period-loss-on-a-binary-ring)
counts exactly when a binary ring first loses spatial period.
It distinguishes lifts that must close on their given circumference.
[Section 9](#9-what-exponential-growth-would-force-on-these-rings)
shows that exponential growth requires one fixed time of first
period loss for primitive widths divisible by arbitrarily large
powers of two. [Section 10](#10-a-dyadic-test-for-the-packed-period)
relates a version at pure powers of two to the ordinary packed
period.

The [single-vertex conversion](#11-one-vertical-list-is-one-box-history)
connects the two graphs directly. The
[first-return test](#12-loss-at-the-first-binary-return) partitions
all complementary words by their unique first lift duration.
[Sections 13–15](#13-splitting-at-ranks-that-stay-zero) give a
second count using the number of lifts that have a long interval
with no rank staying zero.
[Section 17](#17-exact-first-returns-from-the-reduced-graphs)
counts exact first visits from the reduced graphs and classifies
their primitive growth through tick 104.

There are extra cases at distances 50 and 64 outside this tree. For a finite
cyclic binary word y with complementary halves, form the column

    C(y)_(2i) = 2 y_i,        C(y)_(2i+1) = 1.

Consider arbitrary successive lifts, allowing the period to increase.
For 1<=g<=52, there is a saturated column after exactly 2g-2 lifts from
C(y) precisely in the following cases, up to rotation and repetition
consistent with complementary halves.

| g | Primitive y |
| ---: | --- |
| 2 | 01 |
| 5 | 0011 |
| 7 | 01 |
| 25 | 000111 |
| 32 | 00001111 |

The algorithm also recognizes the complete binary language at each
given gap, before imposing complementarity. No circumference cutoff
is used. The result gives a smaller exponential rate for the spatial
period as a function of the bit horizon. To give a subexponential
rate by this method one still needs a result for unbounded g.

## 1. Why this is the relevant column

At a positive doubling level s the saturated column has its zeros
at even phases. The binary lift b at s+1 has b_(2i+1)=b_(2i+2);
write y_i for this bit. By the [pairing proof](height-rows.md),
s is odd. The word y has primitive period d and complementary halves,
since b has primitive period 2d and complementary halves. The unique
lift of b is C(y) up to rotation by two. Indeed the height 1 at
phase 2i+1 becomes 2 y_i on the flat step of b and then returns to
1 for either next bit. Consequently a saturation at s+2g gives the
test in the theorem. The odd gaps are already excluded by pairing.
The first three rows have primitive periods below eight. The row
at g=7 revisits saturation after the one at g=2. The fourth row
has period six, excluded by dyadicity.

The fifth row has primitive period eight but cannot occur in
the singleton tree. In the [rank representation](cyclic-fuss.md#4-the-binary-box-calculation)
C(y) is the height column of the binary profile y at threshold
two. Indeed its mass at site 2j−1 is 2y_j and at 2j is 2−2y_j.
Every profile in this tree must descend by the forward rank
sweep to the all-zero root up to phase and repetition. Successive
positive binary returns of this y give

    00001111 → 01000100 → 10111011 → 10111011,

each taking seven sweeps. Thus the root is never reached.

For example, the first doublings are at levels 0,1,5,15.
Counting from 15 the [bulk period](erasure-bulk.md) at horizon t>=16
therefore satisfies

    d_t <= 16 * 2^floor((t-16)/106).

This is a per-branch assertion and does not require identifying which
split choices the all-one orbit takes.

## 2. A finite graph with height labels

Regard a graph as the set of all periodic height sequences read along
closed walks. A walk can have length a multiple of the primitive
period of its labels. Three reductions preserve this set exactly.

* Remove vertices of indegree or outdegree zero.
* Merge vertices with equal labels and **identical sets** of successor
  vertices.
* Use the same merge on the reversed graph.

For the forward merge, a path through a merged vertex can choose
the incoming edge's original endpoint. It still has every requested
outgoing edge. On a closed walk one can also repeat the walk and
choose a cycle in this finite lift. Multiple merges of disjoint
classes with identical successor sets amount to successive merges.
The backward case follows by reversal. No claim that these reductions
minimize the graph is needed.

Begin with three heights 1,0,2 and edges in both directions between
1 and each of 0,2. These are exactly the rows C(y) up to phase,
provisionally including the all-one y. Take 2g-2 steps of the following
construction. At a vertex of height b attach each possible lift
height c in [0,b+1]. On an edge b to z connect this new vertex to
the new vertex at z with height

    min(c,b)       if z<b,
    b+1-[c=b+1]    otherwise.

This is the [height lift equation](height-rows.md). Keep only c as
vertex label. The constraints on closed walks express exactly the
lift equations, since taking common multiples synchronizes any
different walk periods. Source trimming and both merges are used
after each step. Sinks cannot arise because every old vertex had a
successor and each outgoing edge admits a continuation. Heights
at distance j from the bottom are bounded by j+2.

At the top remove edges from b>0 unless the target height is b-1.
This enforces saturation. To see the possible **bottom** words,
pass back down the strip. To recover level j attach candidate
predecessor heights in [0,j+2]. On an edge with current heights
a,z and candidate predecessor heights b,c require

    b = c+1          if a=z,
        z-[a<z]      otherwise.

This implements the unique column predecessor. To verify applicability,
the lift equations never give a constant word from a cyclic height
word with drops of at most one. A constant output would require
the input to fall on every step. The output also has drops of at
most one. The predecessor equation follows from the lift equation
on each step. A saturated top has minimum zero and the predecessor
preserves minimum zero at every step, so the extra all-one y never
survives. Each reconstructed predecessor is the very row required
by the upward construction, even though the graph no longer stores
the earlier vertex labels. This justifies reducing graphs throughout
both traversals.

## 3. Complementary paths

At the bottom erase the intervening 1s and halve heights 0,2 to
read y. It is important to handle a periodic y whose walk has a
**larger** period, for example 01 at g=7. Apply a subset construction
first. Use as starting sets all vertices with label zero and all with
label one, omitting empty sets. From a set and a bit take all its
successors of the specified label. Keep the nonempty sets reached
this way, each with its common bit label.

Every supported periodic y now has a closed walk of its own primitive
period d. At each phase take all possible vertices given its last
l bits, ending with the current bit. These sets are nonempty,
decreasing in l and periodic in the phase. Thus they stabilize
simultaneously. At the limit the set at the next phase is exactly
the successor set for the next bit. Conversely any closed walk of
sets has arbitrarily long paths underneath it on the repeated word,
by following predecessors backwards. Finiteness then gives a closed
walk with the indicated periodic labels in the original graph.

Now take the product graph of two simultaneous paths, keeping
opposite bits at every vertex. Pair a length-d walk with its
translation by d/2. For complementary halves the result is in this
product and the two vertices exchange after d/2 steps. Keep only the
strongly connected components in which a vertex and its exchange
belong to the same component. As a filter before building this
graph, require matching complemented words of length eight in both
the past and the future. This holds on every doubly infinite product
path. For every g in the range, what remains is empty or consists of
a single directed cycle. Reading the first label around this cycle
gives the table. Each reported word really does have complementary
halves and gives a path in the bottom graph. Thus the necessary
test suffices here too.

## 4. Verification

The [C++ constructor](height_window.cpp) emits the reduced graphs at
the bottom, before halving. The header for each g gives g and three
pairs of vertex and edge counts, respectively before the saturation
test, just after that test and reduction, and back at the bottom.
There follows one line per vertex giving its height and the list
of zero-based successors. For example, at g=31 the upward graph has
nearly six million vertices, but the reduced bottom graph has 510.

The [saved graphs](results/height-window.txt) can be regenerated with

    g++ -O3 -std=c++17 height_window.cpp -o /tmp/height-window
    /tmp/height-window 31 > /tmp/height-window.txt
    cmp /tmp/height-window.txt results/height-window.txt

The [Python check](height_window.py) reads these graphs, constructs
the subset and product graphs, and prints the counts and cycles.
Run

    python3 height_window.py
    python3 -m unittest test_height_window

The [tests](test_height_window.py) compare every language through g=31
on all binary words of lengths up to eight with direct lifts, rerun
the product calculation with a shorter filter, and verify the first
14 regenerated graphs. The [longer strips](#16-starting-the-strip-at-the-saturation)
through g=52 use a second construction. Both proofs use the
full finite graphs and hold at all circumferences.

## 5. Counting every cyclic word

**Theorem.** Let N_t be the number of t-bit words lying on cycles
of singleton insertion, summed over all cycles and all their phases.
Then

    N_t = O(2^(t/45)).

The [queue constructor](queue-cycles.md) can enumerate the full tree
through depth t in O(2^(t/45)) coordinate operations, plus the cost
of writing any explicit bit strings. On each individual branch, at
most t/37 + O(1) levels through depth t are saturated. Both estimates
allow all choices at splits. Neither gives a subexponential bound.

### Joint exclusions

Consider a saturated column of primitive period d>=32. Regard its
two binary lifts as two choices, counting both phases over each old
phase in case of doubling. Follow each choice up to the next
saturation, calling the two continuations siblings. There is always
a next saturation. Otherwise the period would stay bounded forever,
impossible by the [ring bijection](queue-cycles.md) and finiteness
of the ring at bounded width.

Write g for half the distance in levels to the next saturation.
Call g short if g<=31. The following finite tests hold uniformly in d.

1. The least possible g is at least 3. Values 4,5,6 are excluded.
2. Two successive short values along a path must be 7,21.
3. Two short sibling values must be 7,7 or 7,28, in either order.
4. For g=3 the sibling value and the next value on this path are
   both at least 34. For siblings 7,7 the next value after each 7
   is at least 38.

Here is the verification. As in section 1 the two choices give
C(y) and C(1-y) up to phase two levels above the saturation. This
holds also for splits by the same pairing proof. The primitive
period of y is d/2 for a split and d for a doubling. In both cases
it is at least 16. The period never decreases in further lifts.

Use X_g for the [saved graph](results/height-window.txt) of paired
words y from section 2 after halving. On any binary-labelled graph X
form J_g(X) by the following construction.

* Substitute 2y,1 for each vertex label y to form C.
* Use the forward lift of section 2 exactly 2g-2 times. Keep only
  edges compatible with saturation, then lift twice more.
* Remove the intervening 1s and halve the remaining labels.

Thus J_g(X) describes the possible next paired words z, whenever
the previous word belongs to X and a saturation occurs at distance
2g. Additional intermediate saturations are allowed. Sibling gaps
g,j require opposite labels on simultaneous walks in X_g and X_j.
Successive gaps g,j require equal labels on simultaneous walks in
J_g(X_g) and X_j. These two product tests only require a common
multiple of the two walk lengths. No exchange or determinization
is needed. The past and future filters of section 3 also work here
with equal or opposite labels, respectively as required by the test.

Keep the edges within strongly connected components, since these
are the only edges on closed walks. Use the two merges in section 2
to control intermediate graph sizes. A component with a closed walk
and just one internal successor per vertex is a simple cycle. For
g=1,2,4,5,6 all components in X_g with closed walks are simple
cycles of length at most 13. For the other g,j through 31 every
product component with closed walks is again a simple cycle of
length at most 13, with the following exceptions.

| Product | Pairs admitting a branching component |
| --- | --- |
| Siblings, unordered | (7,7), (7,28) |
| Successive | (7,21), (15,15), (15,30), (17,17), (18,18), (21,21), (30,15), (30,30) |

Every branching component in the successive row except the first
pair has an additional obstruction. Write H for the
[column predecessor](height-rows.md) and S for the one-phase left
shift. All its compatible periodic labels z satisfy

    H^(2l) C(z) = S^(2l) C(z),      l = g for g<=21, l = 15 for g=30.

This would repeat a nonconstant column up to rotation in the
descent, which must instead reach the initial constant zero. To
check the equation, form C(z) on each component, retaining these
original labels on a second track. Perform 2l predecessor steps
as in section 2. At step i cap the recovered heights at 2g+2-i,
since C(y) initially had height at most two and there were 2g
upward lifts. Thus every actual pair of gaps survives. On the final
graph compare the recovered label at each vertex with all original
labels reachable exactly 2l edges later. All comparisons agree.

For item 4 repeat the saturation tests through half-gap 33 starting
at the paired words of J_3(X_3), and also at the complement of X_3.
For the 7,7 test take the sibling product at 7 with its first labels,
apply J_7 and test through half-gap 37. In all three computations the
saturated height graphs have only simple cycles of length at most
16 among components with closed walks. The required height periods
are at least 32. This completes the joint exclusions.

To get the path bound, group each short g with its following long
value, except that a pair 7,21 takes the following long value as a
triple. The shortest possible pair costs at least 2(3+34)=74
levels, and a triple costs at least 2(7+21+32)=120. Each remaining
long value costs at least 64 levels on its own. At most two short
values are left over at the end. There are uniformly only finitely
many levels with period below 32 by the ring bijection.

### Summing over phases and branches

Contract the lifts between consecutive saturated levels. Each
saturated cycle of length d supplies d nodes, one per phase. Each
node has two children. They represent either the two lifts at a
split or the two phases above this one at a doubling. Every child
has just one parent by projection. Begin at the first saturation
of period at least 32 on each path. This gives a finite set of roots
because there are only finitely many smaller-period cycles.

Put r=2^(1/45), a=r^(-64). Give each node weight F according to
its incoming g.

| Incoming half-gap | F |
| --- | --- |
| Root or long | 1 |
| 3 | 2 r^(-68) |
| 7 with sibling 7 | 2 r^(-76) |
| Other 7 | a + 2 r^(-106) |
| Other short | 2a |

At every node, summing over the outgoing half-gaps j of its two
children gives

    sum r^(-2j) F_child <= F.

Indeed after 3 or paired 7, item 4 gives exactly the stated bound.
For another 7 the only short continuation is 21 and there can be
at most one such child by item 3. It contributes at most 2a r^(-42)
and the other child at most a. Every remaining short incoming value
has only long continuations.

At a root or a node with long incoming value, two long children
contribute at most 2a<1. Two children at 7 contribute exactly
4 r^(-90)=1. The other cases are bounded as follows.

| Outgoing values | Upper bound on the sum |
| --- | --- |
| 3 and a value at least 34 | 2 r^(-74) + r^(-68) |
| 7 and a long value or 28 | r^(-14) (a + 2 r^(-106)) + a |
| A short value at least 8 and a long value | 2 r^(-80) + a |

Here 28 contributes at most 2a r^(-56) <= a. Each displayed sum
is less than one even on replacing r everywhere by the smaller
rational 2031/2000.

Multiply F by r^(-s) at level s. The inequality bounds the sum
of these normalized weights on any finite set of mutually
nonancestral nodes by the fixed sum at the roots. In particular
the number of saturated phases at level s is O(r^s), since the
weights F have a positive lower bound. Under the
[height conjugacy](height-queue.md) every nonsaturated phase has
one next phase and every saturated phase has two. Hence N_(s+1)-N_s
is exactly the number of saturated phases there. Summing the
geometric bound gives the theorem. The queue construction charges
O(d) work per cycle, so summing N_s over the same levels proves
the running time.

Reproduce the [joint tests](mass_kernel_saturation.py) and the
[checks against direct descent](mass_kernel_saturation_test.py) with

    python3 mass_kernel_saturation.py
    python3 -m unittest mass_kernel_saturation_test

## 6. Using the same gap bound for all branches together

Let N_t count all cyclic words as in Section 5.

**Theorem.** In base two,

    λ = limsup_(t→∞) (log N_t)/t ≤ 1/106.

Thus for every ε>0 one can construct the complete singleton
cycle tree through depth t in O_ε(2^((1/106+ε)t)) bit work,
including explicit words if desired. This follows by the same
level costs as in Section 5, allowing polynomial factors in t.
The result leaves open whether λ=0.

More generally, if λ>0, the
[stationary law of the height rows](height-rows.md#5-a-stationary-law-forced-by-exponential-growth)
exists with mean marker gap at most 1/λ, even if the number of
doublings on every individual branch is sublinear. Its markers
are the independent choices in the limiting law. A finite
branch can contribute through both splits and doublings.

### Weighing all choices

Choose a uniform cyclic t-bit word. By the
[height conjugacy](height-queue.md) this gives a uniform cyclic
T state through level t, with phase distinguished. Write its
whole periodic trajectories as X_i(s) at levels 0 through t.
At each level i≥2 mark i if the height column just below it
is saturated. Let b_t be the mean number of marks. Write L_i
for all trajectories strictly below i.

The complete trajectories have entropy log N_t. The first
positive level needs at most one bit. Each further trajectory
is determined by L_i and its bit X_i(0) at a mark, and just
by L_i elsewhere. This is the cyclic lift rule. The marks
themselves are determined from L_i. Hence

    log N_t − 1 ≤ sum_(i=2)^t Pr(i marked)
                       H(X_i(0) | L_i, i marked) ≤ b_t.       (1)

Suppose λ>0. Pass to a sequence with (log N_t)/t tending
to λ and b_t/t tending to b≥λ. Sample **uniform pairs**
of a cyclic state and one of its marks. Recenter at that mark,
giving it index zero. The laws are phase stationary since the
mark set is constant over a cycle. The right side of the
first inequality of (1) divided by b_t is the conditional
entropy of the bit at the center given its earlier trajectories
and its original index.

Take a limit as in the
[stationary construction](height-rows.md#construction). For
clarity, at most 2r/b_t of the pairs lie within r marks of an
end. Each particular gap measured from the center has expected
length at most t/b_t+o(1), since summing over centers uses
each available gap at most once. Thus all fixed gap windows
are tight, and so are the heights by bounded growth above a
binary column. The limit ν is invariant under moving to the
next mark, with mean gap g≤1/b. Every displayed mark is a
binary lift of a saturation. Extra saturations in the limit
cause no problem.

The central bit has conditional entropy at least λ/b given
all strictly lower trajectories in ν. Indeed first retain
just a finite window of these trajectories as conditioning,
forgetting the original index. This can only increase the
conditional entropy in (1). The bound passes to the limit
for the finite window, since the bit is binary and one can
truncate the conditioning alphabet at arbitrarily small
probability cost. Then increase the windows.

### Intrinsic markers

Take the law stationary under single level shifts by averaging
the g-normalized sum over the gap following the center, as in
[Section 12 of the height rows](height-rows.md#12-detecting-the-independent-choices-from-the-height-law).
Forget the marks. Use U_i equal to the lift bit at level i
if the preceding column is saturated, and zero otherwise.
In this unmarked law,

    H(U_0 | L_0) ≥ λ/(bg) ≥ λ.

Indeed further supplying whether zero was an original mark
can only decrease this entropy. With probability 1/g it was,
and on that event the law is ν before forgetting the marks.

The proof of Section 12 applies here. Its equality of the
two zero-entropy factors uses just the two local reconstructions
and stationarity. Its classification of conditional probabilities
uses only that equality and the flip rule. In particular neither
requires fairness at the supplied marks. Let P be the common
zero-entropy factor and call i an **intrinsic marker** if the
level below it is saturated and the conditional bit given L_i
is fair. Every other contribution to H(U_i | L_i) vanishes,
so the probability q of an intrinsic marker is at least λ.
The bit remains fair given both P and L_i. The locations of
all intrinsic markers and all saturations belong to P.

### A short gap would reveal the bit

Suppose with positive probability there is an intrinsic marker
at zero and another saturation 2h levels above its underlying
saturation, with 1≤h≤52. The parity rule excludes odd distances
even for additional saturations in the limit. A saturated column
has a rise out of zero, giving a flat step of its predecessor,
which is impossible on the levels of alternating phase parity.
Condition also on an orientation of phase parity, taking odd
phases as in Section 1. These events are invariant under two
phase steps, hence belong to P.

Read the paired bits y of marker zero. Their conditional law
given P and L_0 is unchanged by complementing **all** of y,
since the bit at one phase fixes the column using the lower
trajectory. The word y lies on a doubly infinite walk in the
Section 3 graph at h. Indeed the height strip gives such a walk
before reductions, and every reduction preserves an existing
walk. Consequently the complement lies on a walk there too,
almost surely.

Use the subset construction of Section 3 on both words. At
each position take the intersection of the possible vertex
sets over longer and longer pasts. They stabilize at that
position by finiteness. This gives a **canonical** product walk,
equivariant under shifts and with the two coordinates exchanged
on complementing y. Its law is stationary under paired phase
shifts. Almost surely it stays in one strongly connected
component, since a walk can change components only finitely
many times and the law is stationary.

The identity of this component is therefore invariant under
two phase steps, so is known in P. Conditional complement
symmetry forces the exchanged walk to belong to that very
component. The finite result of Section 3 now makes y periodic,
with period bounded by the table there. The bit at the origin
on the stated event, extended by zero off the event, would then
have zero phase entropy. It would belong to P, contradicting
its conditional fairness. This rules out the short gap.

Thus intrinsic markers are spaced at least 106 levels apart.
Stationarity gives λ≤q≤1/106. Finally condition on an intrinsic
marker at the origin. Recentering at the next such marker
preserves this law by counting each marker once. The mean gap
is at most 1/q, since the consecutive intervals are disjoint.
The bit at each marker is still fair given the entire gap
sequence and lower trajectories, by the conditional statement
with P. This proves the claimed stationary construction.

## 7. A finite bound by comparing two windows

The same graph calculation gives

    log N_t ≤ t/106 + O(t/log t).

There is a stronger statement for any phase-stationary distribution
on cyclic T states through level t, including a uniform choice from
any collection of cycles. Consider the choices i≥2 just above
saturated levels, as in Section 6. Call a choice **short** if at
least one of the two bit values admits another saturation at
distance at most 104 from the old saturation, allowing any further
lifts. This is decided by L_i, the trajectories strictly below i.
Include possible continuations past level t in the test. The sum
of conditional entropies of all short choices is O(t/log t).

All other choices are spaced at least 106 levels apart by the
parity rule. Each costs at most one bit. This proves the displayed
bound by the chain rule, since the first positive level also costs
at most one bit.

### A local bit distinguishing the two children

At any level i read the sequence w_j = X_i(2j), writing ? for
heights above one. At a choice this is the paired binary word
of Section 1 up to translation, whichever way phase parity was
oriented. The other child gives its complement.

Fix a half-gap g from 1 to 52. Use the binary graph G at the
bottom of the strip in Section 3, before the subset construction.
At position j test whether the window [j−k,j+k] is the label
sequence on a path in G, and do the same for its complement.
A ? in the window fails both tests. Also compute the two sets
of possible vertices at j by reading just [j−k,j] in the two
orientations, starting anywhere in G. The two test results and
the two sets form the record at radius k.

From the record define a symbol as follows.

* If neither orientation passes, write ?.
* If exactly one passes, write 0 for the given orientation and 1
  for its complement.
* If both pass, the pair of sets is a vertex of the opposite-bit
  product of Section 3, without the length-eight filter. If its
  strongly connected component differs from the component with
  coordinates exchanged, write 0 or 1 according to their order
  in a fixed ordering. Otherwise write w_j.

Complementation interchanges 0 and 1 and fixes ?. Collect the 52
symbols as a vector Z_i^k(j). At a short choice some g admits one
of the two whole words on G. For this g the symbol always
distinguishes the children. Thus the sum we wish to bound is at
most

    sum_(i=2)^t H(Z_i^k(0) | L_i)                              (2)

for **every** k. Each term costs at most one bit, since the
entire column has at most two possibilities given L_i.

### Few disagreements across scales

Put p=12k and let δ_(i,k) be the probability that Z_i^k(0)
differs from Z_i^k(p). Uniformly in i and t,

    sum_(k dyadic) δ_(i,k) = O(1).                            (3)

The term k=1 costs at most one. For k≥2 work with one g.
At a fixed center the tests can only
change from success to failure as the radius increases, and
each prefix set can only shrink. Hence the number of changes
of the record is at most 2+2|G|, with |G| the vertex count.
Call the comparison bad if the record at either center changes
between radii k and 13k. A change at a fixed center is charged
at most four times over dyadic k. The second center moves with k,
but has the same probabilities as the first by phase stationarity.
So the sum of bad probabilities is at most 8(2+2|G|).

On a good comparison the two test results at radius k match
between centers, since each large window contains both small
ones. If both orientations pass, the two subset pairs are
joined by a product path of length p. Indeed start reading at
−k and stop first at 0, then at p. The latter prefix sets at
radius p+k are unchanged from radius k.

Order the product components topologically, assigning integer
ranks starting at one. Use rank zero when at least one test
fails. On good comparisons the rank cannot decrease.
Equal ranks imply equal symbols. In particular inside a component
fixed by exchange the path is periodic in labels with period
dividing 24 by Section 3, hence dividing p for k≥2. The
length-eight filter there preserves
every edge internal to such a component, as each lies on a cycle.

By stationarity the two ranks at radius k have the same mean.
Their expected positive difference thus equals their expected
negative difference in magnitude, at most the maximum rank
times the bad probability. A disagreement on a good comparison
requires an increase of at least one. This proves (3) after
summing over g. The bound is effective, for instance one may
use 4^|G| for the maximum rank.

### Entropy cost of a disagreement

For finite random variables A,B in the same alphabet, write
d=Pr(A=B). Then

    d H(A | A=B) ≤ 2 I(A;B) + 2(1−d).                       (4)

To see this take p,q as their marginal laws. On their supports
the function

    f(a,b) = (1 + [a=b]/sqrt(p(a)q(b))) / 2

has mean at most one under the product law by Cauchy-Schwarz.
Thus E log f(A,B) ≤ I(A;B) by Jensen applied to f times the
product density divided by the joint density. Off the diagonal
log f is −1. On the diagonal it is at least
−(log p(a)+log q(a))/4 by the arithmetic-geometric mean
inequality. Each conditional mean of −log p or −log q on
the diagonal is at least H(A | A=B). This proves (4),
with zero left side when d=0.

Take a block of levels i=j−k+1,...,j with i≥2. Write A_i
and B_i for the two vectors in (3), and A,B for the blocks.
Crucially, the event A_i=B_i is known given L_i. At a choice,
changing the bit applies the same permutation to both vectors.
Elsewhere the whole trajectory is known. Also all earlier
A entries are known given L_i. Thus on disagreement we can
charge one bit, and on agreement we can forget all conditioning
except the earlier A entries and the agreement event. Applying
(4) conditionally on the earlier entries gives

    H(A_i | L_i) ≤ 2 I(A_i;B_i | A_(<i)) + 3 δ_(i,k).

By the chain rule the sum over the block is at most

    2 I(A;B) + 3 sum_(i=j−k+1)^j δ_(i,k).                    (5)

### Adjacent windows of one column

The vector A is read from the length-24k window of X_j
beginning at phase −2k. Indeed to get a clipped entry at
distance u≤k−1 below j one needs at most 2u+2 consecutive
heights starting at the requested phase, by the
[short right windows](height-rows.md#3-short-right-windows).
An unfinished recovery means the entry exceeds one. The
requested phases run from −2k to 2k. The vector B is read in
the same way from the next adjacent window since 2p=24k.

Let h_j(l) denote the entropy of l consecutive heights at
level j. By stationarity and data processing,

    I(A;B) ≤ 2h_j(24k) − h_j(48k) = D_(j,k).

We have h_j(l) ≤ log(t+1)+2l. The first entry is at most t,
and each subsequent increment plus one is a nonnegative
integer of mean one by stationarity. Its entropy is at most
two by comparison with the geometric law 2^(−m−1), m≥0.
Consequently, starting with the first dyadic k≥log(t+1),
the sum of D_(j,k)/k over dyadic k is at most 50 by telescoping.

Sum (5) over j=k+1,...,t and divide by k. All but at most
2k boundary terms in (2) are covered k times. Thus the
short-choice entropy is at most

    2k + 2 sum_(j=1)^t D_(j,k)/k + 3 sum_(i=2)^t δ_(i,k).

Sum this over dyadic k from log(t+1) to t. The right side
sums to O(t) by (3), the telescoping bound and the geometric
sum of boundary costs. The left side counts the same quantity
Ω(log t) times. This proves the result.

The argument works for any fixed gap cutoff whenever the
components fixed by exchange have uniformly periodic labels.
One can take p/k to be a sufficiently large common multiple of
the corresponding periods. Proving this criterion for arbitrarily
large cutoffs would give log N_t=o(t).

### An explicit constant from smaller graphs

For dyadic k≥32 the bound can use a single ternary symbol at
each level and windows one quarter as long. Let R_t be the number
of powers of two in [max(32,log(t+1)),t]. When R_t>0 we obtain

    log N_t ≤ 2 + t/106 + 165 t/R_t.

The constant illustrates the dependence on the finite test.
For practical sizes the exponential bounds of Section 5 are
stronger.

Take the product of G with itself on opposite bits, **before**
the subset construction. Require each vertex to admit a path
of length l into it and a path of length l out of it, with
l=15 through g=31 and l=18 thereafter. Any opposed reading
thus survives except possibly for its first and last l
vertices. The [finite check](mass_kernel_saturation.py)
finds these nonempty graphs.

| g | Vertices left | Local symbol | Period |
|---:|---:|---|---:|
| 2 | 2 | Current bit | 12 |
| 5 | 4 | Current bit | 12 |
| 7 | 10 | Vote | 2 |
| 25 | 6 | Current bit | 12 |
| 31 | 12 | Current bit | 12 |
| 32 | 8 | Current bit | 8 |

Here a period need not be minimal. For g=7 compare the four
bits starting at the current position with 0101 and 1010.
Vote for the first bit of the strictly nearer word in Hamming
distance. The check verifies each period p on all
(p+1)-letter paths for the current bit. For the vote it verifies on every
six-letter path that the two votes starting at positions zero
and two exist and agree. All remaining vertices have at least
one outgoing edge. Reproduce this with

    python3 -c 'from mass_kernel_saturation import local_signs; print(local_signs(extra=True))'
    python3 -m unittest mass_kernel_saturation_test

Choose a uniformly random ordering of the 52 half-gaps,
independently of the array and shared over all observations.
For each fixed ordering, replace the vector in (2) by the
symbol for the first g in that order where at least one test
passes. Use ? if none passes. When only one orientation passes,
use its sign as before. When both pass use the local symbol
in the table. Complementation still interchanges signs and
the bound (2) still applies since at a short choice the set of
eligible g is always nonempty.

Put p=3k. Call an endpoint bad if its selected g loses at least
one passing orientation when increasing its radius from k to 4k.
If neither endpoint is bad the symbols agree. Indeed the
selected g at either endpoint passes somewhere at the other
endpoint by inclusion of the small window in the large one.
Thus the selected g is the same at both, with the same passing
orientations. This includes simultaneous empty sets. In case
both orientations pass, the whole path between the centers
and three further positions fits inside the surviving part of
the larger window, since 18+3≤k. Since p is divisible by 24,
the table gives equal symbols.

At a fixed center split the powers k into two lists of common
ratio four. Along either list the set of eligible g decreases.
Order its initially eligible members by when they cease to be
eligible, breaking ties arbitrarily and putting those that never
leave last. If g has rank r counting from the **end**, whenever
it is still eligible it has probability at most 1/r of being
selected. It can lose passing orientations at most twice. Thus
the sum of bad probabilities at that center over one list is
at most twice the harmonic number H_52. This argument fixes
the whole array and averages over the random ordering.
Stationarity gives the same bound in expectation at the moving
second center. Hence the sum in (3) averaged over orderings
is at most 8 H_52.

Now the adjacent windows have length 6k. This suffices since
the latest inspected index is at most 2k+2(k−1)+1=4k−1.
The telescoping bound becomes 26. Averaging (5) over orderings
and summing as before bounds R_t times the short-choice
entropy by

    t (4 + 2·26 + 3·8 H_52) < 165 t.

This gives the explicit bound after adding back the remaining
choices and the first positive level.

## 8. Counting the first period loss on a binary ring

Use the [critical flow](orbit-lift-flow.md) on 2m boxes. Start at
the binary row with box j equal to (1−e_j,e_j), where e is a
labelled bit word. A tick applies the physical inverse rule and
shifts one site to the left. Let

* P_g(m) count primitive e whose first decrease of spatial period
  occurs at tick 2g,
* B_g(m) count all e with binary output at tick 2g consisting of
  two equal m-bit halves, each of **odd weight**.

Earlier binary visits are allowed. The
[counter](mass_kernel_exchange.py) computes B_g(m) modulo M in

    exp(O(g)) poly(log(m+1), log(M+1))

bit work. Both counts are available exactly in exp(O(g)) poly(m)
bit work, hence subexponentially in width for g=o(m). For m a
power of two, P_g(m)=B_g(m), including in the modular algorithm.

### Why the odd halves detect a first loss

Every step preserves spatial period except possibly on arriving
at a binary word f. At a nonbinary output the inverse is unique.
At a binary output the inverse bit flips exactly at the ones of
f. On one lap of its primitive period d, even weight gives two
solutions of period d. Odd weight gives two of period 2d that
are exchanged on going around once. This follows from the
[one-bit inverse](orbit-lift-flow.md#1-one-queue-and-a-one-bit-inverse).
Thus a loss always halves the period. From a nonconstant binary
source the first loss, if any, occurs at an even tick by the
binary return theorem there. A constant box row cannot occur
before the first loss.

For a word counted in B_g(m), the final primitive d divides m,
its block has odd weight and m/d is odd. The incoming period
is 2d. Every earlier period is a power of two times 2d and
divides 2m, hence equals 2d. Conversely repeating a primitive
source counted in P_g(d) an odd number m/d of times gives one
such word. Consequently

    B_g(m) = sum_(d divides m with m/d odd) P_g(d).           (6)

The primitive count follows by Möbius inversion on odd divisors.

### Requiring a lift on the given circumference

For a binary source shift the physical origin so the two sites
of box j are at 2j−1 and 2j. Its physical pair is
(1−e_j,1+e_j). When e is nonzero this gives a concatenation of
shallow primes, with cuts at positions 2j for e_j=1. The
[contact conjugator](cyclic-fuss.md#4-the-binary-box-calculation)
turns these into packed piles. Equivalently the contact heights
are saturated with zeros at precisely those cuts. Conversely
any saturated height word with this alternating parity gives
one such binary row.

By the [circular conjugacy](cyclic-fuss.md#3-contact-conjugacy-on-a-circle),
each tick applies H to the contact heights. All rows here avoid
the all-one physical exit because the terminal f is nonzero.
At the last tick the height column just before the terminal
saturation is binary. Write its entries at 2j−1,2j as y_j.
The lift rule gives

    f_j = y_j XOR y_(j+1).

Thus the condition on f in B_g(m) is equivalent to complementary
halves of y. One tick earlier the column is C(y), with value
2y_j at 2j and 1 at 2j+1. Therefore B_g(m) counts exactly the
height strips of Section 2 from C(y) to saturation at distance
2g−2, with y having complementary halves of length m and **every
column on 4m phases**. Indeed descending from the saturation
fixes every intermediate column. This counts different upper
saturations separately even if they give the same y.

### A trace for the count

Use the upward construction of Section 2 with no vertex merges.
Retain the bottom labels instead of reconstructing them on a
downward pass. Edges between distinct strongly connected
components can be removed after each step, since all walks being
counted are closed. After enforcing the top saturation, erase
odd phases and halve bottom heights to read y. Call the result
G*. Each vertex before erasure records the entire column of
heights across the strip at one phase. At an even phase there
is at most one possible next vertex. At an odd phase there is
at most one for each prescribed bottom bit of the next phase.
These claims hold initially and persist by the deterministic
lift rule on edges. Thus erased vertices are uniquely recoverable,
and in G* outgoing edges have distinct destination bits.

Form the product of G* with itself on opposite bits, let A be its
adjacency matrix and J the permutation exchanging coordinates.
Then

    B_g(m) = tr(A^m J).

Indeed pair each closed walk with its translation by m. Conversely
a path of length m to the exchanged vertex determines the second
half by exchanging the two tracks. The spatial origin is labelled,
so no rotation quotient is taken. One can filter by length-eight
pasts and futures as in Section 3. For example y=01 at g=7
admits the repetitions of Section 1 but gives no walk closing on
the four specified phases.

The number of unmerged vertices is at most exponential in g.
The initial height is at most two and each of the 2g−2 increments
is at most one. Replacing each increment by one minus itself
gives nonnegative integers of total at most 2g, so this follows
by counting weak compositions. The product graph has the same
exponential bound. Binary matrix powering gives the claimed costs
since row sums of A are at most two. Exact powering uses O(m+1)
bits per entry. Trial division suffices for (6) within the
polynomial-in-m bound.

For example, the following call counts primitive labelled words.

    from mass_kernel_exchange import halving_count
    assert halving_count(5, 2, primitive=True) == 4

The [tests](mass_kernel_exchange_test.py) check direct flow
through fourteen ticks on every binary source of even box width
through ten, and separately compare both versions of the strip
with literal lifts. Run

    python3 -m unittest mass_kernel_exchange_test

## 9. What exponential growth would force on these rings

**Theorem.** Suppose λ>0 as defined in Section 6. Put
u(d)=6+2 ceil(log₂((d−8)/6)) for d≥106. There exists one 53≤g≤1/(2λ)
such that

    lim_(n→∞) log(1+P_g(n!)) / n! ≥ 2/(2/λ−2−u(2g))
                                  ≥ λ/(1−9λ) > 0.            (7)

In particular there are primitive binary sources of widths 2m
with arbitrarily large powers of two dividing m, all losing period
for the first time at the **same** tick 2g. Their number is
exponential in m on all sufficiently large multiples of a fixed
integer. Proving bounded divisibility by powers of two at every
fixed g would therefore give subexponential growth for **all**
cyclic singleton words together. No such general bound is known.

There is a second criterion using sets of distances without
requiring the strips to close on their given circumference.
Let W_g(m) count m-bit words w such that y consisting of w
followed by its complement passes the test of Section 1 at g.
Repetition in the lifts is allowed here. Define

    c_g = lim_(n→∞) log(1+W_g(n!)) / n!.

For any finite set A of at least two integers put c equal to
the largest c_g over positive differences of members of A.
Then

    λ ≤ max(1/(2|A|), c/(1+9c)).                             (8)

This would suffice for subexponential growth if one could take
|A| arbitrarily large and c arbitrarily small at the same time.
For example one could use A={0,r,...,(k−1)r}, allowing r to vary
with k. Taking A={0,...,52} recovers λ≤1/106.

### Measuring only components where the cyclic classes match

Use the opposite-bit product from Section 3 for W_g, and the one
from Section 8 for B_g. Each is a finite labelled graph with
distinct outgoing labels and a fixed-point-free exchange J.
In each strongly connected component C with directed cycles
let d be the gcd of their lengths. The cyclic classes are the
residues modulo d of the path lengths from a fixed vertex.
These are well defined by closing paths to that vertex.
Every edge within C advances the class by one.

Keep C only if J takes it to itself **and preserves its cyclic
classes**. For each kept component let h_C be the limit of
log(number of length-n paths in C) divided by n. The limit
exists by submultiplicativity. Write a_g for the maximum h_C
in the Section 8 test and use zero for an empty maximum. Then

    a_g = lim_(n→∞) log(1+B_g(n!)) / n!
        = lim_(n→∞) log(1+P_g(n!)) / n!.

Likewise the Section 3 maximum equals c_g.

Indeed a path of length m to its exchange lies in a single
component, since its exchanged path leads back. The exchange
acts on the cyclic classes by adding a constant because it
preserves edges. Since it squares to the identity, this constant
is zero or d/2. The latter is possible only for even d, and
requires the largest power of two dividing m to be exactly half
the largest one dividing d. Thus at sufficiently high divisibility
only the kept components can contribute.

Conversely for any kept C and every sufficiently large multiple
m of d, the number of paths from vertices to their exchanges
has exponential rate h_C. To see this, there is a fixed positive
multiple L of d that connects any two vertices of the same class
by a path of length L. At a fixed vertex the lengths of closed
walks have gcd d, by inserting excursions to and around other
cycles. Finitely many such lengths already give this gcd.
After dividing by d, sums of them realize every residue modulo
the first length and hence every sufficiently large integer.
Adding a fixed connecting path proves the assertion, uniformly
by finiteness. Now take paths of length m−L with the most common
pair of endpoints, losing at most a factor |C|². Each can be
completed to its exchange using L further steps. Distinct paths
from that fixed start give distinct words, since the outgoing
labels are distinct. These facts give both path and word rates.

In (6) proper divisors involve widths at most m/3 with the same
divisibility by powers of two. At positive a_g the sum of all
such terms is bounded by

    m · O_ε(2^((a_g+ε)m/3))

when m is sufficiently divisible by powers of two. This does
not affect the rate on multiples of a common period of the kept
components with this divisibility. At zero rate the conclusion
for P_g follows already from P_g≤B_g. In fact no kept component
can have zero rate. A simple cycle has singleton cyclic classes,
and two outgoing edges in one component give two different
closed walks of the same length by concatenating returning
loops in the two orders. Thus a_g=0 is equivalent to bounded
divisibility by powers of two in the first-loss test.

The [implementation](mass_kernel_exchange.py) finds cyclic
classes by assigning path lengths from one vertex and taking
the gcd of the discrepancies along edges. It also gives upper
bounds from the maximum count of paths of a given length from
a single vertex. For the W_g graphs through g=52 there are
no kept components. Run

    python3 mass_kernel_exchange.py

### The two tests seen by the stationary law

Use the intrinsic markers of Section 6, with a marker at the
origin and recentering at the next marker. Let D be their gap
sequence, in ordinary levels. Write h(D) for the phase entropy
per ordinary phase of the binary marker column at fixed gaps.
It is the same at all the markers almost surely. By
[Section 17 of the height rows](height-rows.md#17-first-times-that-the-high-ranks-fall-to-one),

    E(1/h(D)) ≤ 2 E D_0 − 2 − E u(D_0),    E D_0 ≤ 1/λ.     (9)

The first inequality also holds under conditioning on any
positive-probability event of D invariant under recentering.
The hypotheses there follow from Section 6, including fairness
given the gaps and all earlier trajectories. The parity
orientation can be supplied for free in the entropy rate.
The two orientations are exchanged by one phase step, so the
paired sequence has entropy per letter 2h(D) at either
orientation.

Almost surely the following inequalities hold at all markers.

* If two markers are 2g levels apart, then 2h(D)≤c_g.
* If they are consecutive intrinsic markers, then 2h(D)≤a_g.

For the first assertion use the canonical product walk in
Section 6. Its component is constant along the walk almost
surely. The class of its vertex at the origin is invariant
under 2d ordinary phase steps within that component. Thus both
the component and the class are known in the zero-entropy
factor P of Section 6. Complementing the first marker column
conditionally on P and the lower trajectories exchanges the
two tracks and must preserve both the component and the cyclic
class. Hence the paired word lies on a kept component.
The number of possible blocks bounds its entropy rate by c_g.

For the second assertion we can use **actual simultaneous
lifts** in place of the subset construction. Fix the lower
trajectories and the initial bit at the first marker. These
determine the whole strip up to and including the saturation
just below the next marker, almost surely. Indeed the lift
at a nonsaturation is unique. At any intervening saturation
the bit is almost surely determined by the lower trajectories
because it is not an intrinsic choice, by
[Section 12 of the height rows](height-rows.md#12-detecting-the-independent-choices-from-the-height-law).
Thus both values of the initial bit yield well-defined strips
on a common set of full measure by conditional fairness. Both
give the same location of the next marker because D belongs
to P. These assignments respect phase shifts almost surely,
by uniqueness given the entire first column and all lower
trajectories. One can intersect the full-measure sets over
the countably many shifts.

Read the actual strip and the one obtained with the other bit
as the two tracks in the Section 8 product. Each track records
all the intermediate heights. Removing edges outside cycles
during construction preserves this walk almost surely by
stationarity at each intermediate level. The same stationarity and
conditioning argument applies to the component and the cyclic
class of this walk. This proves the second inequality. Merely
knowing that both words admit some lifts would not justify
using this graph.

### Spacing and entropy

Condition on the minimum gap min_j D_j=2g. This is invariant
under recentering. At least one value with positive probability
has conditional mean gap at most 1/λ by (9). For this value
53≤g≤1/(2λ), using Section 6 for the lower bound. On this
event 2h(D)≤a_g since the minimum occurs somewhere. So

    2/a_g ≤ E(1/h(D) | min_j D_j=2g) ≤ 2/λ−2−u(2g).

Since u(106)=16, this proves (7).

For (8) condition first on 2h(D)>c whenever this event has
positive probability. The sets M_j+2A at the successive marker
locations M_j are disjoint by the first of the two tests.
Counting k such translates in their enclosing interval of
even sites gives

    k |A| ≤ (M_(k−1)−M_0)/2 + max A − min A + 1.

Taking conditional expectations and letting k grow shows
E D_0≥2|A| under this conditioning. On the other event of
positive probability, (9) gives E D_0≥1/c+9. If c=0 that
event has probability zero. The unconditional mean is at least
the smaller bound, and is at most 1/λ, proving (8).

## 10. A dyadic test for the packed period

Use the base-two growth rate of the Section 8 counts on pure
powers of two,

    b_g = lim_(k→∞) 2^(−k) log(1+P_g(2^k)).

It is the maximum component rate in the exact test of Section 9
after additionally requiring a power of two for the component
period d. Indeed at large k only kept components with d dividing
2^k contribute, and all kept components with d a power of two
contribute at their full rate by the path argument. The
[checker](mass_kernel_exchange.py) applies this filter with
`preserving(x, swap, dyadic=True)`.

**Theorem.** Let p_n be the ordinary packed period and H_n the
all-one erasure time. If either of the following liminfs L is
finite,

    liminf (H_n−n)/log n,       liminf (p_n−2n)/log n,

then for some integer 53≤g≤L−1,

    b_g ≥ 2/(4L−6−u(2g)) ≥ 1/(2L−11).

Thus proving b_g=0 for every fixed g would make both excesses
grow faster than log n. The same condition would bound the
periods of **individual** singleton branches subexponentially
in depth. Section 9 uses arbitrary multiples of powers of two
to address the number of cycles as well. This result gives a
test for lower bounds on the packed period. A counting algorithm
for it would still be needed.

### Reading a pair of successive doublings

Suppose a positive saturated level s with primitive period d
doubles, and the next doubling is at s+2g. The latter saturation
has primitive period 2d, even if intervening saturations split.
The [binary box correspondence](cyclic-fuss.md#4-the-binary-box-calculation)
gives a primitive binary row on d boxes. The flow sends it
after 2g ticks to the binary row at level s, of primitive
period d/2 with an odd number of ones per primitive period.
This follows from the odd count of zeros causing the doubling.
By Section 8 the source is counted in P_g(d/2).

Both d and d/2 are powers of two. At any fixed g and large
enough d the paired word of the first marker is therefore on
a kept component for b_g. In particular b_g=0 rules out that
gap at every sufficiently large period. Since periods double at
each new doubling, applying this to all gaps through any fixed
cutoff proves the assertion for individual branches.

### Which gaps a small excess would require

It suffices to treat the first liminf because p_n≥n−1+H_n
for n≥5, and the conclusion weakens as L increases. Take widths
tending to infinity attaining the first liminf. In the
[synchronization estimate](clock-lift-growth.md#all-widths)
put B=H_n−n−244978 and d_T=64·2^J. There,

    n−5376 < d_T (2B+J+7),              J≤(B+40)/54.

Hence L≥54 and J≥log n−O(log log n). Let s be the last
doubling level through the visible depth T. The surviving
queue used there has head two at s. It has had at most B idle
ticks and at least 2(J−1) in reset sum since depth 246317.
The head formula gives

    s+1 ≤ 2B−2J+O(1).

Consequently through depth s+1 there are at least J markers,
with liminf marker density at least 1/(2L−2). Use the
[stationary law from these actual doublings](height-rows.md#5-a-stationary-law-forced-by-exponential-growth).
Its mean ordinary gap satisfies E D_0≤2L−2.

For any fixed g only boundedly many initial doublings can
have period too small for the component test above. These
disappear when choosing a uniform marker. Membership of the
paired sequence in the finite graph passes to the limit, since
arbitrarily long windows on paths give a doubly infinite path
by finiteness. Thus almost surely on D_0=2g the paired entropy
obeys 2h(D)≤b_g.

As in Section 9 choose a minimum gap 2g of positive probability
for which the conditional mean gap is at most 2L−2. This gives
53≤g≤L−1. By recentering, 2h(D)≤b_g on this event. Applying
the first inequality in (9) conditionally gives
2/b_g≤4L−6−u(2g), as required.

## 11. One vertical list is one box history

The unmerged graph G* of Section 8 is isomorphic to the
**reverse** of the [binary return graph](orbit-lift-returns.md)
before excluding earlier visits. Retain the height lists at the
vertices of G*. Both conversions read one vertex at a time,
without the circumference or neighboring vertices. Each uses
O(g²) operations on O(log(g+1))-bit numbers. The correspondence
also gives the binary visit tests at every earlier layer.

Put N=2g. Write h_t for the physical heights after t flow ticks,
in the shifted frame. The raw update is

    h_(t+1)(r) = J(h_t(r), h_t(r+1), h_t(r+2)),
    J(x,y,z) = y if x=y+1, else x if y=z+1, else y+1.

Here J is the local height rule, distinct from the graph involution.
Take an even site s=2j and the box at s−1,s. Write X_t for the
contact heights of h_t. The data to be converted are

    a_t = X_t(s) for 0≤t≤N−2,               the G* vertex,
    w   = times of the g units sent by box j, with multiplicity.

The [current identity](orbit-lift-flow.md#5-the-critical-binary-return)
gives an equivalent form of w,

    b_t = h_t(s−1) = 1−t+2 #{i : w_i<t},       0≤t≤N.        (10)

Thus b_0=b_N=1 and b_t alternates parity.

### The boundary of the two graph descriptions

On either graph keep only edges on closed walks. A binary
source reaching a nonzero binary row at N supplies one closed
walk on each graph, by the construction of Section 8 and
(10). For G* read y at the bottom without the requirement of
complementary halves. If y is nonconstant the terminal row
is nonzero as required. The constant y=1 is impossible since
downward steps preserve minimum zero.

One boundary case needs the raw heights. If y is all zero then
X_(N−2) alternates 0,1. The source at that time is the constant
binary word of ones. It reaches the all-one physical exit at
N−1. Use height zero then and height one everywhere at N.
This keeps the update and (10) valid. Conversely this is the only
possible exit among the balanced walks of the temporal graph.
An initial zero binary word sends a unit at every tick and is
unbalanced. Otherwise an exit must be from the constant binary
word of ones at some even tick 2k. Up to then each box sent k
units by (10), then none on the exit tick and one per tick
thereafter. The total is g only when k=g−1. This accounts also
for g=1. In all cases the earlier contact heights obey the
strip equations through N−2.

### Computing w from a

We have

    b_t ≤ 1 + min(t,N−t).

Indeed the initial maximum is one and each tick increases the
maximum by at most one. Also J(x,y,z)≥x−1 since y≥x−1, and
b_N=1. For 1≤q≤min(t,N−t), the
[threshold identity](height-particles.md) gives

    b_t > q   iff   X_(t−q)(s+q−1) > q.                      (11)

Here the q ticks of physical evolution shift the comparison
site by q. The right side needs only a_(t−q) through a_(t+q−2).
Indeed successively replace a list by J applied to each triple
of consecutive entries. This advances one phase of the triangular
rule. At iteration q−1 the entry at index t−q is exactly the
one in (11). The inequalities and the parity of b_t specify it
uniquely. Recover w by (10). In particular

    w_(g−1) < N−1    iff    a_(N−2) = 2,
    w_k ≥ 2k         iff    a_(2k−1) ≤ 1,      1≤k<g.          (12)

These are (11) at q=1 with t=N−1 and t=2k respectively.
The first reads the paired bit. The second detects that exactly
k units have departed before tick 2k.

### Computing a from w

Use (10). The adjacent physical height is known as well,

    h_t(s) = max(b_t,b_(t+1))−1,          0≤t<N.

Indeed the second branch of J would make b_t flat, impossible
by parity. The other two give the displayed identity. This
determines the zero test for a_t. For all remaining thresholds
use a_t≤N−t by the upward strip bound, and

    a_t > q   iff   h_(t+q)(s−q) > q,      1≤q<N−t.           (13)

This is the same threshold identity in the opposite direction.
To get farther left, knowing the histories at s−q+1 and s−q+2,
start the history at s−q at zero and apply J chronologically.
At q=1 keep the known b instead. All the tests (13) are exact
even though some initial heights were guessed.

For the proof, at offset q the computed and actual heights
are either equal or both at most q. This holds initially by
the shallow starting row. The computed histories are exactly
those obtained by setting all initial heights strictly left of
s−1 to zero. The update only uses sites on or to the right,
so histories at s−1 and s remain unchanged. This initialization
preserves the unit drop bound and J preserves it thereafter.
In a step J(x,y,z) at this offset,
if the middle values are both below q the outputs are at most
q. Otherwise y is common and at least q by induction. The
test z=y−1 then agrees since differing z values are at most
q−2. If x differs, both values are at most q and cannot
equal y+1. Hence the outputs agree or are again at most q.
Induction proves the claim.

Every retained edge occurs on a closed walk, so the two
single-vertex conversions give inverse maps on the graphs.
The temporal graph reads from a box into its left neighbor,
whereas the strip is read to the right. This proves the claimed
edge reversal. The [functions](mass_kernel_exchange.py)
`departures` and `heights` implement the conversions. The
[tests](mass_kernel_exchange_test.py) check every vertex,
edge and intermediate test on the independently constructed
graphs through g=9.

## 12. Loss at the first binary return

Let Q_g(m) count the sources in B_g(m) which first return to
**any** binary row at tick 2g. Use the same
[counter](mass_kernel_exchange.py), for example

    halving_count(5, 2, first=True)

The time bounds in Section 8 are unchanged, including with
`primitive=True`. The words counted by Q_g(m) admit a simpler
description. For every m≥1,

    sum_(g≥1) Q_g(m) = 2^m.                                  (14)

Each possible m-bit word w contributes once, at the smallest g
for which y consisting of w and its complement passes Section 1.
In particular there is no circumference increase in this first
successful test.

### The counter

Use the unmerged vertices a of Section 11. At tick 2k, for
1≤k<g, the trajectory is binary exactly when a_(2k−1)≤1
at **every** vertex on the closed walk. Indeed (12) then
gives k departures at each box, or equivalently one unit left
in each box by conservation and (10). The first binary return
has even time on the nonconstant sources being counted.

Apply inclusion-exclusion over these g−1 earlier tests in
the trace of Section 8. To impose visits for a given subset,
restrict to product vertices where both tracks meet the
corresponding inequalities. This restriction is closed under
exchange. The factor at most 2^(g−1) preserves the stated
cost. Repetition preserves all earlier visits, so the odd-divisor
inversion remains valid.

### The partition

Start at C(y) and lift until the first saturation. Before it
every lift is unique on the given circumference, by the
[lift rule](height-rows.md#2-forward-lifting). This process
terminates. Otherwise two columns would agree by finiteness
at fixed period, since a minimum of zero and unit downward
steps bound all heights. Apply H repeatedly to move the earlier
one down to the binary column immediately below C(y). The
later one would give another binary column, forcing saturation
just below it. This is impossible by construction.

The first saturation is at distance 2g−2 from C(y) by the
parity rule. It gives one source counted by B_g(m). An earlier
binary visit in its flow would give another saturation between
the endpoints, so it contributes to Q_g(m). Conversely every
source in Q_g(m) gives one such first strip by Section 8.
This proves (14). Its primitive version keeps precisely the
words where y itself is primitive. Their count is

    sum_(d dividing m, d odd) μ(d) 2^(m/d),

by (6) and Möbius inversion.

### Equivalent rate tests through a cutoff

The rate of Q_g on factorial half-widths is computed like a_g,
retaining only components in which **each** earlier test at
2k fails at some vertex on at least one track. In the lower
bound of Section 9 the fixed-length completion can be required
to visit all those witnesses. Indeed from each possible endpoint
choose a tour covering them and returning to that endpoint,
then pad the connecting path to one common large length as
before. Thus the same rate exists also for the primitive count.
The analogous restriction to components with power-of-two
period gives the rate on dyadic half-widths.

On either sequence of half-widths the running maxima through
any cutoff of the rates for Q_g, B_g and W_g are equal. Indeed
at any m and g,

    Q_g(m) ≤ B_g(m) ≤ 2^(2g) W_g(m),
    W_g(m) ≤ sum_(1≤h≤g) Q_h(m).

The first line uses at most two choices at each lift. The second
uses the partition. For W_g at dyadic half-widths the existence
of a rate follows exactly as for B_g in Section 10, using the
subset graph.

In particular (7) holds for the primitive Q_g count at some
53≤g≤1/(2λ). The quantitative packed-period implication in
Section 10 also holds with the dyadic rate of Q_g. Indeed
replacing g by a smaller index can only decrease the required
rate in either bound, and rates below index 53 vanish. Equivalently,
for subexponential growth of all cyclic singleton words it
suffices that the minimum first lift duration in (14) tend
to infinity as the power of two dividing m tends to infinity.

## 13. Splitting at ranks that stay zero

Use the [circular Fuss ranks](cyclic-fuss.md) at threshold two.
The lift from C(y) to the next saturation starts with the binary
profile y and takes g−1 inverse rank sweeps. Include y as time 1,
so saturation is at time g. All rank labels in this section use
the circular convention of that note, removing the phase shift in
its equation (4). In particular **fixed** means at the same rank,
without requiring a fixed physical phase.

Call a rank fixed at zero if its value is zero at all times 1
through g. When such ranks exist, split y immediately before
each one. Write K for the maximum permitted distance between
successive fixed zeros. If none exist the test fails.

**Finite reduction.** For every K an algorithm using exp(O(K))
bit work constructs a finite list of durations g and dictionaries
of blocks of length at most K. Every nonconstant y passing the
test and **not periodic under forward G** has a listed duration.
All its blocks belong to the dictionary for g. Conversely one
can recognize the exact products by intersecting sets of times
as described below. There is no cutoff on g or on the number of
blocks.

This applies to every binary profile visited above the singleton
root, since it descends under G to the all-zero exit. It also
applies to any primitive y with complementary halves, since its
very first G step reduces primitive period.

### The finite orbit of one block

For each binary word w beginning with a zero, of length 2 through
K, start the [finite sweep](fuss-sweep.md) at positions 2j−w_j.
Iterate its inverse until one of two events occurs.

* The last depth becomes zero. Call this a leak and exclude
  that instant and everything later.
* The initial state returns. Repeat this finite list forever.

The finite sweep is a permutation, so the procedure terminates.
On the retained part record all times g≥2 at which the state is
saturated, meaning every positive depth equals the preceding
depth plus two. Record also the first time at which every
noninitial rank has been positive at least once.

To see why this works, consider a circular forward sweep with
a zero at rank i both before and after the sweep. The preceding
input rank must be positive. Otherwise equality would make the
output at i at least two. Thus the cut before i is a strict drop,
and zero does not trigger a copy at the preceding rank. Both
statements hold at every fixed cut. In particular no block of
length one occurs. All the forward steps in the strip restrict
to the finite sweeps on the separate blocks. Reading backwards
proves that a genuine block never leaks through the required
inverse steps. Every rank internal to that block must have been
positive by g since the split uses **all** fixed zeros.

Conversely concatenate any such finite lists through a common
time g of saturation. On every forward step the positive last
depths give the required strict drops. Hence the circular rule
agrees throughout. For a nonconstant product y the first
saturation occurs at g precisely when the lists have no earlier
common saturation. This uses all the individual saturation
times, including times before the last internal rank was first
positive. The fixed cuts are exactly the prescribed ones if
every internal rank was positive at some time through g.

If every block comes from a repeating list, using a common
multiple of its periods gives a forward cycle through y.
At least one block must therefore leak eventually in the finite
reduction. Its retained times supply a finite list of possible
g. For each of these g add all the other eligible blocks, testing
repeating lists by remainders. There are fewer than 2^K words
to examine and at most binom(3K,K) finite states per orbit by
counting weakly increasing position lists. This proves the
work bound.

The [implementation](mass_kernel_seams.py) includes a direct check
of the cuts. For example the primitive complementary word

    100110111011001000

has g=216 and splits into 011 and 001000100110111. Both fixed
zeros survive even though the two halves complement each other.
There need not be a fixed zero at all, as seen at 000111 and
g=25. Run `python3 -m unittest mass_kernel_seams_test` for direct
comparisons on small rings.

## 14. Three successive lifts require a long gap between fixed zeros

On any singleton branch call the interval from a binary rank
profile y to the first saturation above it an ascent. Use the
duration convention g of Section 13, including y itself. In
this section the spacing test uses **K=18**.

**Computer-assisted theorem.** Once the primitive period in ranks
is at least 32, the following hold with no limit on duration.

* Of every three consecutive ascents, at least one fails the
  spacing test.
* When the two complementary choices after a saturation both
  pass, their durations are both 7. Neither choice then has a
  further child passing the test.
* An ascent entered by a doubling fails the test.

At any depth t the total number of labelled cyclic singleton
words on branches with at most B completed ascents failing the
test is

    O(4^B).

On any one branch of this family the period is O(2^B).
These bounds are uniform in t. They give subexponential counts
when B=o(t). Controlling B in the full tree is open.

### Matching blocks

The [calculation](mass_kernel_seams.py) uses the dictionaries
of Section 13. For siblings, meaning complementary choices after
the same saturation, match the words of one dictionary with the
bitwise complements of words of another. The dictionaries can
have different durations g,h.

For successive ascents, let e be the indicator of zero depth
at the end of the first ascent. The next binary profile x
satisfies

    e_i = x_i XOR x_(i−1).

Indeed the changes mark the starts of the ramps of the
saturated profile. Thus match the following two concatenations.

* For each block of y use its final e word, dropping the first
  bit and appending 1.
* For each block of x take its XOR with the same block shifted
  left one place, using a trailing 0.

Every e block starts with 1 and every x block with 0. Hence
these operations perform the desired shifts even at the joins.
If x doubled, read the first concatenation twice. Each code
determines its block. In the first code e recovers the ramp
profile, and forward sweeps recover the original block. In
the second code one can start with zero and integrate.

In either test compare the two streams of blocks by keeping
the unmatched suffix and the side it belongs to. Append a
block on the other side. Require agreement through the shorter
string, keeping the leftover suffix. At a simultaneous boundary
first read a block on side zero. Give the edge weight equal to
the number of newly compared bits, zero on this last preparatory
step. This finite graph handles starting at any boundary of
either side, including walks never reaching a simultaneous one.
A matched cyclic product of length n gives a closed walk of
weight n. In fact one returns to exactly the same parsing
position on both sides after one lap. Fixed zero positions are
determined by the profiles, so no further repetition is needed
for the parsing.

### Removing components

For each strongly connected component supporting a closed walk,
take the gcd d of the weights of closed walks. Compute it from
path lengths to the vertices as in Section 9, using the edge
weights instead of unit steps. A dyadic n requires d a power
of two. For a simple cycle each block sequence repeats every
d bits, so d<32 then excludes it.

Collect the block names on the internal edges on each side.
The actual product can use a subset. The following conditions
are necessary even on the full sets.

1. There are at least two distinct blocks on each side, since
   one alone gives period at most 18. The gcd of the lengths
   on each side must divide the dyadic n.
2. Both sides include a block that leaks eventually.
3. There is no common earlier saturation of all the blocks
   on either side. Check the times of one leaking block
   against all the others.

The last tests can also be used before building the graph.
All these computations still cost exp(O(K)) when performed
at other fixed bounds K with a period threshold greater than K.

### Complete certificate

Run the [finite orbit generator](mass_kernel_seams.cpp) followed
by the comparison program.

    g++ -std=c++20 -O3 mass_kernel_seams.cpp -o /tmp/mass_kernel_seams
    /tmp/mass_kernel_seams 18 | python3 mass_kernel_seams.py

There are 387 durations before the component tests, the largest
14287. The complete remaining components are below, listing
the siblings once up to exchange.

| Comparison | g | h | d | First blocks | Second blocks |
|---|---:|---:|---:|---|---|
| Siblings | 7 | 7 | 4 | 0100, 0101 | 0101, 0111 |
| Successive | 3 | 54 | 1 | 00, 011 | 0011011, 011 |
| Successive | 7 | 21 | 4 | 00010011, 0101, 0111 | 000101, 001011, 0111 |
| Successive | 469 | 21 | 1 | 0001001000101, 0111 | 000101, 011, 0111 |

No second duration for successive ascents occurs as a first
duration, proving the three-ascent assertion. Rerunning the
successive comparison with the first dictionary restricted
to either of the sibling lists leaves no components. At a
doubling the complementary choices are rotations and hence have
identical block sets if they pass. The sibling row permits
only 0101 in common, which would give period at most four.
This proves the remaining two assertions. The
[tests](mass_kernel_seams_test.py) include circular witnesses
for the three successive rows, without requiring that those
witnesses descend to the singleton root.

### Counting labelled words

Only a bounded initial part of a branch can have rank period
below 32. Indeed the circular profiles of any one such period
form a finite set and there is no repetition along a path to
the all-zero exit. From then on, encode one bit at each binary
choice, counting both phases of a doubling separately.
This counts labelled words by the lift rule. The final partial
ascent, if present, costs at most one more bit. The assertion
about individual periods follows because a doubling charges
a failed ascent unless it is this final one.

Group the choices through each next failed ascent. From any
given saturation there are at most four possible groups.
If both choices fail there are only two. If both pass,
the next choice on either branch must fail. If just one
passes, there is one immediate failure. On the passing side
there cannot be two passing children, since these would have
duration 7 and no successive pair ends in 7. At most one such
child therefore leads to a third choice, which must fail.
This gives at most 1+1+2 groups in this case too. At the end
there are at most two completed passing ascents left and a
possible partial one. Summing over the number of groups
through B proves the count.

## 15. Long lifts have many ranks in long gaps

Here K≥2 can be arbitrary. Let T_K be the largest duration in
the list of Section 13, using 1 for an empty list. Suppose y
has complementary halves and its first ascent has g>T_K.
A long block lies between successive fixed zeros at distance
strictly greater than K. If there are no fixed zeros, count
all ranks as belonging to long blocks.

**Theorem.** There is an integer R_K≤2^(K−2) computed below.
Put S_K=K(1+floor(R_K/2)). The fraction of ranks belonging
to long blocks is at least

    (K+1) / (2(K+1+S_K)).

For instance T_18=14287 and R_18=42 in the calculation of
Section 14. Thus for g>14287 at least 19/830 of the ranks
are in long blocks. At least 1/830 of all starting positions
give an interval of 18 ranks in which every rank becomes
positive at some time. The times can differ.

In general T_K≤binom(3K,K)≤(27/4)^K, using the binomial
expansion of (1+1/2)^(3K) for the second bound. With
K=floor(log_(27/4)(g−1)) this gives a fraction
Ω(g^(−log_(27/4) 2)) of ranks in blocks of length Ω(log g).

### Comparing two periodic continuations

Call a block permanent when its finite list repeats with no leak.
All blocks of length at most K here are permanent by g>T_K.
Their first rank stays zero and their last rank stays positive
under all forward finite sweeps. Thus any finite string of them
can be repeated to give a periodic circular G evolution.

Consider a common interval of y and its complement in which **both**
tracks are covered by permanent blocks of length at most K.
Extend the covering blocks on each track separately to periodic
evolutions. Give the initial binary profiles time zero for
these forward sweeps. Consider every block start c in the
common interval except at its very first rank. In one track
the bits at c−1,c are 1,0, so they are 0,1 in the other.
In particular c cannot be a block start in both. At time one
both ranks labelled c are zero. Subsequently c stays zero
in the first track. In the other track it first becomes positive
again at a finite time t_c by periodicity.

These times are **strictly increasing** in c. For two starts
c<d, the depth profiles agree from c through d at time one.
Indeed the first binary sweep puts zeros at the changes
and ramps between them, starting with a zero at c. While
c and d both stay zero on both tracks this agreement persists.
The rule reads at most one rank ahead, and both endpoint
values are prescribed. At the first step of disagreement at
either endpoint, d cannot open. Its old value is zero and
its new value is positive exactly when its left neighbor
was zero, a test with the same result on both tracks. Thus
t_c<t_d.

### Counting times

In a permanent block w and at an internal change 01, let u
be the prefix ending just before the 1. Its last bit is zero.
The time to reopen the position of the 1 is one plus the
first positive return time of the last rank of u to zero
under the finite forward sweep. The first step on u ignores
the following 1 since that depth is too small to trigger a
copy. The following rank then stays zero through this return
time, so all these steps on u really are finite sweeps.

Let R_K count the different times so obtained on all permanent
blocks of length at most K retained by Section 13, requiring
each internal rank to have been positive at least once.
The function `openings` computes them. Each u starts and
ends in zero and has length less than K. The number of
possibilities is at most 1+sum_(j=2)^(K−1) 2^(j−2)=2^(K−2).
An interval of length L covered as above has at least
ceil(L/K)−1 counted starts on each track. Hence L≤S_K.

Finally let N be the full circumference and A the number of
ranks of y in long blocks. The opposite track is a translate
and has the same A. Their long blocks cover at most 2A ranks
in at most 2A/(K+1) pieces. They cannot be absent since the
common interval could then be arbitrarily long by repetition.
Their complement consists of at most as many intervals, each
of length at most S_K. This proves the claimed bound on A/N.
A long block of length r contributes r−K≥r/(K+1) starts of
K consecutive ranks without a fixed zero, proving the second
numerical claim too.

## 16. Starting the strip at the saturation

The `--down` mode of the [graph constructor](height_window.cpp)
computes the same periodic word test as Section 2. Number the
levels z=2,...,2g starting at C(y). The first improvement is
the bound

    height ≤ 1 + floor(z/2).

Indeed C(y) has maximum at most two and every even z has the
[alternating parity](height-rows.md#4-pairing-in-the-phase-coordinate)
of an odd level in the original tree. At such a z, whenever
the height attains its upper bound it must drop at the next
phase by parity. On a drop the next lift cannot exceed the
current height. At any smaller value even an increment by
one meets the same bound. The following lift then increases
the bound by at most one. This argument also applies on
bi-infinite paths with the required parity.

At z=2g start with every saturated column satisfying these
conditions. Connect zero to every odd height through g+1,
and each positive height to the preceding integer. Take
2g−2 predecessor steps down the strip, imposing the height
bound at each level.

To save space use one mask at each current vertex i. Along
an edge from height a to a different height b insert
b−[a<b] into the mask at i. Along a flat edge from i to j
insert at i the values in the mask of j increased by one.
Propagate to a fixed point, ignoring values exceeding the
new level's bound. Every actual predecessor value occurs
in these masks. A string of flat steps must end because
its length is bounded by the initial predecessor height.
The first nonflat step determines one mask entry, and the
propagation then supplies all the rest. Expand only these
vertices in the ordinary descent of Section 2. Keep the same
edge requirements, source and sink removals and merges.

There is a second filter. Build the unrestricted upward
graphs in Section 2 just through z=46 or 2g−2, whichever
is smaller. Save the length-12 strings of vertex heights
in each such graph at even z. During descent, on reaching
such a level, delete every edge that cannot start a reading
of one of the saved strings. The filter cannot lose a lift
of C(y), since the upward graphs contain every such path.
This only uses a local necessary test, and the downward
edges still enforce the complete strip. At z=2 the filter
in particular forces the pattern of bits doubled in height
and separated by 1. For g=1 the starting saturation already
has this form. Thus the closed walks at the end read precisely
the required words, still allowing repetition as in Section 2.

The output uses the same format as Section 4. In this mode
the three pairs of counts are for the initial saturation,
the maxima of vertex and edge counts over the descending
graphs just before window filtering including the initial
one, and the final reduced graph. The [test](test_height_window.py)
compares both constructors by checking equality of all finite
path languages within strongly connected components through
g=18. For this, start with both sets of vertices of each label
and follow pairs of subsets on the same successive bits.
Neither set can empty without the other emptying as well.

The [additional graphs](results/height-window-extra.txt)
give the remaining cases of the table in Section 1. At g=52
the largest intermediate graph counted has 1,453,074 vertices
and 1,929,017 edges, and the final one has 575 vertices. The
only nonempty exchange graph for 32≤g≤52 is the 8-cycle at
g=32. To regenerate and verify these results use

    g++ -O3 -std=c++17 height_window.cpp -o /tmp/height-window
    /tmp/height-window --down 32 52 > /tmp/height-window-extra.txt
    cmp /tmp/height-window-extra.txt results/height-window-extra.txt
    python3 height_window.py --down
    python3 -m unittest test_height_window mass_kernel_saturation_test mass_kernel_exchange_test

The tests repeat the exchange calculation with a length-six
filter in place of length eight. They also compare all these
graphs with direct lifts for words through length five, check
the binary returns at g=32, and verify the local signs of
Section 7 and the cyclic classes of Section 9.

## 17. Exact first returns from the reduced graphs

The [reduced counter](mass_kernel_first.py) works directly on
the files of Sections 4 and 16. The graph before subset
determinization still counts **actual strips of the specified
circumference**, with their multiplicities. This gives another
method for both the [binary first-return series](orbit-lift-returns.md)
and the ring counts of Sections 8 and 12.

**Theorem.** For 1≤g≤52, the numbers N_(2g)(d) of labelled
binary sources on d boxes making their first positive binary
visit at tick 2g are bounded in d in precisely these cases.

| g | N_(2g)(d) |
| ---: | --- |
| 1, 6 | 0 |
| 2 | 2 [2 divides d] |
| 4 | 3 [3 divides d] |
| 5 | 4 [4 divides d] |
| 47 | 9 [9 divides d] + 17 [17 divides d] + 20 [20 divides d] |

At each other g in this range even the number of sources of
**primitive period d** grows exponentially on all large
multiples of some integer depending on g. In particular,
branching of these unrestricted first returns is common even
where the exchange test of Section 3 excludes every period loss.

### Why multiplicity survives

Count closed walks with a specified label word and with a fixed
origin. Suppose the count has a bound independent of repetitions
of that word. Merging equally labelled vertices with identical
successor sets preserves the count. Indeed, each transition
between two new classes can choose any representative of the
target class reached from the source class. This choice works
from every representative of the source. Thus on a closed walk
each incoming transition can choose its endpoint independently,
even across the origin. If any of these choices had multiplicity
at least two, repeating the new walk k times would give at least
2^k old walks with the repeated label, a contradiction. This
also proves the reversed merge by reversal. Removing sources,
sinks or edges between strongly connected components cannot
change any of the counts.

Initially in the upward construction every cyclic height reading
has at most one walk. A new height reading determines its old
one by H, and on a fixed old walk it prescribes exactly which
vertices to attach. Thus the bound one persists, using the
merge argument at each stage. The saturation restriction keeps
precisely the walks with saturated labels. In the constructor of
Section 16 the initial saturated graph likewise has at most one
walk per reading.

On descent a fixed new height reading permits at most two old
readings. Indeed a predecessor has minimum zero, and its lift
is fixed by the bit at any zero. A constant upper column cannot
have a cyclic predecessor by the flat-step equation. For all
other columns the converse in
[the cyclic column rule](height-rows.md#1-cyclic-column-rule)
verifies the lift equation. Each fixed old walk has at most
one attachment with those new labels. This multiplies the bound
by at most two at each step. The masks and window restrictions
of Section 16 delete no genuine strip. Finally erasing the
intervening odd phases with label 1 also preserves counts,
since any ambiguity at one erased position could again be chosen
independently on every repetition.

Write G_g for this reduced graph on bits and c_g(y) for its
closed-walk count on y. It is the number of strips from C(y)
to saturation at distance 2g−2, on exactly 2|y| phases, and is
at most 2^(2g−2). By Section 11 the trace of the d-th power of
its adjacency matrix counts precisely the binary sources on d
boxes reaching a binary row at tick 2g with g departures per
box. The exchange trace of Section 8 on G_g gives B_g(m)
without ever constructing the unmerged graph.

### Excluding earlier visits

For each y with any successful strip the *earliest* compatible
index h is the same with or without permission to repeat y.
Indeed up to the first saturation each lift is unique and keeps
the specified circumference. In particular c_h(y)=1. For
g≥2 a source contributes to N_(2g) precisely when its strip
is the earliest one for its y. An intermediate saturation would
give another binary visit by Section 11, and every earlier first
visit on a nonconstant source has even time and gives such a
saturation. The special all-zero y is already successful at
h=1 and cannot contribute here. This proves

    N_(2g)(d) = sum_(|y|=d) c_g(y) product_(1≤h<g) (1−c_h(y)).

Even if some later c_h(y) exceeds one, the earliest factor
kills the entire product for g>h. The same formula restricted
to complementary halves counts Q_g(m) when d=2m. At g=1 both
constants first visit at tick one, so N_2 and Q_1 are zero.

Expand the product in decreasing index order. Multiplication
of two walk counts on y uses the graph product synchronized
on equal bits. The multiplicity bound multiplies as well, so
the same reductions are valid after each product. Split the
result into strongly connected components. For a component
that is a single directed cycle, every walk reads repetitions
of its cyclic word. If any remaining earlier graph supports
that periodic word, the earliest one closes on the original
cycle and its repetitions. Thus discard the component in this
case and otherwise include it with its current sign, without
expanding any further factors. For Q_g use the exchange trace
on each resulting signed component. The odd-divisor inversion
of Section 8 still applies.

For ordinary visits a signed component with adjacency A
contributes the logarithmic derivative −zD'(z)/D(z) with
D(z)=det(I−zA), times its sign. Start with polynomial edge
weights z. Eliminate a vertex v without a self-loop by adding
the product of the weights on i→v and v→j to the weight on
i→j for every such pair. The pivot of I minus the weight
matrix is one, so this preserves D by the Schur complement.
On at most twelve remaining vertices the implementation sums
signed determinant terms by subsets of used columns. Otherwise
it uses Newton identities on the original component. Through
g=52 at most ten signed components per duration are needed,
the largest with 928 vertices and determinant degree 420 at
g=44. For unrestricted g the simultaneous products can be
large. The separate single-exponential construction bounds in
[the temporal transfer](orbit-lift-returns.md) and Section 8
do not require these products.

### Proving exponential primitive growth

Suppose G_g has a branching strongly connected component with
a closed walk reading w which no earlier graph supports even
allowing repetitions. A sufficiently long fixed repetition
of w cannot occur even as a path in any earlier graph.
Otherwise some vertex would recur at a boundary between copies
and permit a closed walk on a repetition. Work from a vertex
on the chosen circuit. After the fixed repetition, insert a
path to a branching vertex. There choose two return walks
starting with different edges, run both in either order and
return to the starting vertex by a fixed path.

This gives two distinct walks of the same length K.
Concatenating n of them freely gives 2^n distinct first visits
on width nK. Indeed the fixed path exclusion makes every such
walk earliest, and the walk is unique for its labels. The
source determines the labels by Section 11. If the source
has period k<nK dividing nK, the labels and hence the walk
have period k by equivariance and uniqueness. Specifying k
and the first ceil(n/2) choices then determines it. At most
nK 2^ceil(n/2) of these walks can be imprimitive.

The [tests](mass_kernel_first_test.py) check the bounded entries
by their exact signed series. For every other g through 52,
`growth_witness` finds a suitable w by taking an outgoing edge
at a branching vertex and a shortest return. These checks cover
all widths. Independent finite checks compare balanced and first
counts with the actual flow on all 510 binary sources of widths
one through eight through tick 104. Run

    python3 -m unittest mass_kernel_first_test

## 18. Reading a lower bit across a short strip

Suppose a saturated column is followed by its binary lift,
C(y), then a further 2g−2 lifts ending at a saturation. At any
phase, observe the **next** phase of the first min(28,2g)
levels starting with the binary lift. For 1≤g≤52 other than
g=3 this determines the old bit at the binary level. It holds
even across different strips with the same g and with arbitrary
periods. Also, two phases of the stationary array can both have
no reset anywhere at positive distance at most 104 only at
distance six. This extends the [two-phase test](height-rows.md#8-testing-simultaneous-rows-with-no-reset).
The gap bound in Section 1 already puts sufficiently late
doublings outside the range of this finite recovery test.

### A marked phase

Suppose two old bits differ and their next observations agree.
The parity of the old phase is known from C(y) at the next
phase. The old phase must be even, since on an odd phase the
bit is unchanged. Across a common window of 2k sites the old
profiles then have to be

    P(z) = (z_0, 2z_0, ..., z_(k−1), 2z_(k−1))

and P of its complement, by the
[carry induction](height-rows.md#from-one-ambiguous-marker-to-eleven-pairs).
That induction uses just the binary initial level, the pairing
and the triangular rule, so applies to any k here.

Starting with G_g from Section 17, restore the odd phases of
C(y) and allow any even phases to be marked. At a marked phase
of height 2b remember the one-letter word b. Lift as in Section 2,
retaining the remembered word as part of the label in all
reductions. At a marked phase require the next lift height
to be a bit c and the subsequent one to be 2c. Append c to
the word at this second step. Continue in pairs, finally
imposing saturation. One can stop as soon as the remembered
words at vertices on closed walks contain no complementary
pair. Indeed every actual P(z) would survive on the walk with
the specified phase marked, taking common multiples of the
periods as needed.

Through g=52 this [test](mass_kernel_first.py) stops by k=14
except for g=3, where the complete words 001 and 110 survive.
At g=42 it needs all fourteen pairs. A surviving pair need
not by itself give two equal next-phase observations.

### A second reading of the same graph

The [no-reset transfer](carry_return_resets.py) of length N=2g
uses the heights (10) of precisely the temporal vertices of
Section 11, on retaining closed walks reachable from saturated
vertices. To see the rule, let a be the height (10) of the box
on the right. With state (u,v) of its left neighbor define
intermediate height b and left height c at each tick by

    b = a−2v+[u=0],       c = a+2−2(u+v).

The initial b is 1−e for the initial left bit e, and c=1.
By conservation c is (10) for the left box. With r arriving
from the right, a changes to a+2r−1. The
[flow rule](orbit-lift-flow.md#1-one-queue-and-a-one-bit-inverse)
gives the following updates.

| Condition | Next b | Next c |
| --- | --- | --- |
| u+v=0 | a | a+1 |
| u+v>0, r>0 | a+1 | a+1−2v |
| u=0, v>0, r=0 | b | b |
| u>0, r=0 | b | b+1 |

These are exactly two triangular lifts, first b from a,
then c from b. Conversely, c ending at one enforces a binary
end state with b again a bit. The alternating parity of a and c
and the bound on drops allow (10) to be inverted throughout.
On a closed walk all the resulting departure lists are realized
by the actual flow by chronological induction.

At a saturated a both choices of b at the start give binary
b throughout, complementary to each other. In each choice put
z_j=b_(2j)=b_(2j+1). The left column satisfies

    c_(2j)=1,      c_(2j+1)=2z_j,       c_N=1.

Indeed a can have zeros only at odd indices. Its binary lift
flips at each such zero and otherwise stays fixed, and the
second lift gives the stated values starting at one. Thus
the j-th left departure occurs at 2j+1−z_j. In Section 11
its strip list in top-to-bottom order is exactly

    2z_0, z_0, 2z_1, z_1, ..., 2z_(g−1).

For this, (12) bounds the odd entries by one, so even entries
are at most two. The zero test from (13)'s preceding formula
gives the odd entries, and (11) at q=1 distinguishes zero
and two at each even entry. Reversing the list and adjoining
the paired bit therefore gives P of the reversed word z.

If both outgoing edges return to this saturation in the
no-reset graph, both complementary P profiles must occur
in the strip test. This excludes every g through 52 except
three. There the surviving saturation is (1,0,3,2,1,0,1)
as in the earlier two-phase result. The spacing argument of
that result now gives 1/106 in place of 1/30 in its (8).
The later [inverse result](height-rows.md#9-a-marker-resolves-the-inverse-with-probability-at-least-one-half)
already eliminates the common no-reset event from that entropy
bound. Run `python3 -m unittest mass_kernel_first_test` for the
marked calculation and the checks against temporal edges.
