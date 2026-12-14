# When can complementary paired columns lift to saturation?

A doubling on the [singleton cycle tree](height-rows.md) has old
period d if a column of primitive period d has a lift of period 2d.
A saturated column has every positive value immediately followed by
its predecessor integer. These are precisely the levels where the next
lift splits or doubles.

**Computer-assisted theorem.** After a doubling of old period d>=8,
the next **saturated** column on any branch is at least 64 levels
later. In particular successive doublings are separated by at least
64 levels from then on. This strengthens the [34-level bound](clock-lift-doublings.md)
and delays even the first opportunity for a split.

[Section 5](#5-counting-every-cyclic-word) bounds the **total**
number of cyclic words on all branches by O(2^(t/45)). It uses
simultaneous tests at successive saturations and across siblings.

There is an extra case at 50 outside the dyadic tree. For a finite
cyclic binary word y with complementary halves, form the column

    C(y)_(2i) = 2 y_i,        C(y)_(2i+1) = 1.

Consider arbitrary successive lifts, allowing the period to increase.
For 1<=g<=31, there is a saturated column after exactly 2g-2 lifts from
C(y) precisely in the following cases, up to rotation and repetition
consistent with complementary halves.

| g | Primitive y |
| ---: | --- |
| 2 | 01 |
| 5 | 0011 |
| 7 | 01 |
| 25 | 000111 |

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
Only the first three rows of the table have dyadic primitive periods,
all smaller than eight. The row at g=7 revisits saturation after
the one at g=2.

For example, the first doublings are at levels 0,1,5,15.
Counting from 15 the [bulk period](erasure-bulk.md) at horizon t>=16
therefore satisfies

    d_t <= 16 * 2^floor((t-16)/64).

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

The [tests](test_height_window.py) also compare every saved language
on all binary words of lengths up to eight with direct lifts, rerun
the product calculation with a shorter filter, and verify the first
14 regenerated graphs. The proof uses the full finite construction,
not an extrapolation from small circumferences.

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
