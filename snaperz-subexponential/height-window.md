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
