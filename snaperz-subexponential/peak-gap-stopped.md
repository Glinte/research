# The whole stopped root basin and the memoryless mass quotient

Let A be an ordinary sweep and P the [stopped sweep](mass_prefix.py)
through the last occupied site. For a nonempty Catalan row x write
b(x) for that site, numbered from zero. A site is permanently empty
if it has zero occupancy throughout the ordinary cycle of x.

**Theorem.** These conditions on x of width n are equivalent.

* Some P iterate reaches the packed root R_n.
* Every site from 0 through b(x) is occupied somewhere on the
  ordinary cycle, with times allowed to differ.
* There is a word in A and P sending R_n to x.

This class is closed under both operations, and under the
[contact reflection](reflection-bridge.md). In particular **every
erodible phase**, including every canonical phase, belongs to the
stopped root basin. The conclusion also holds for every projection
to the first m particles of such a phase. This answers the
[earlier question about convergence](stopped-root-basin.md) beyond
terminal-one inputs and classifies the
[memoryless ECO closure](mass-prefix-obstruction.md).

## 1. The descending marker

In a sweep from y, let c_i be the effective occupancy at site i after
all earlier gates and before gate i. Include the last site with c
equal to the final terminal bit. If c_i=1, call this a pull even if
the cell to its right is empty. With s=b(P^t x), one has

    (P^t x)[:s] = (A^t x)[:s],
    b(P^(t+1) x) = s - [s>0 and c_(s-1)=1],                  (1)

using the ordinary sweep from A^t x. Indeed the prefix agreement
makes c_(s-1) common. A pull into site s-1 empties the positive
stopped pile at s and ends agreement just before s-1. Otherwise
the gate output at s-1 is independent of the pile at s and the
stopped last site stays put. The root is fixed by P.

A permanently empty site j has effective occupancy zero at every
step since any positive effective occupancy leaves a positive output.
Its right gate is idle. Thus no marker starting to its right passes
it. Moreover the total mass on the right is fixed. It is positive
at every phase if positive at one.

Conversely, let r be the eventual value of s in (1). For r>0 the
terminal pile of the stopped row can only grow after s settles, and
any positive effective occupancy at r-1 would give either a pull or
a strict increase. Eventually none can occur. By (1) and periodicity
of the ordinary lap, site r-1 is permanently empty. Hence

    r = 1 + max {j < b(x) : site j permanently empty},       (2)

with maximum of the empty set equal to -1. This proves the first
equivalence and invariance under ordinary sweeps. Reflection
preserves the set of occupied sites over the lap since each rank's
position is read from some ordinary phase and reflection reverses
the ordinary sweep.

In the [permanent-zero tree](periodic-tree.md), the basin consists of
the trees with all nonroot vertices empty leaves. All erodible states
have no permanent zero. Equivalently a permanent zero would give
positive surplus at the preceding cut throughout the cycle, violating
the [contact theorem](periodic-contact-transfer.md). The converse
fails for the basin. The three phases of (1,2,1,0) have a permanent
last zero, yet their stopped markers all reach zero.

Projection to the first m particles starts the marker at their last
position. Its earlier sites agree with x, hence (1) applies relative
to the same ordinary lap until it reaches zero or a barrier. This
proves closure of the basin under projection. For fixed x in the
basin the stopped times of the projections are nondecreasing with m,
since the marker update in (1) is order preserving.

## 2. Every component of the two-choice graph

Contract ordinary cycles. For n>=2 a row y=A x has final particle
gap 1 exactly after a right move of its last particle, gap 0 exactly
after a left move, and a larger gap after a stay. Indeed a right
move leaves one unit in the next empty site and a positive pile in
the old site. A left move pulls the last pile onto an effective
one. The only possible stay leaves a singleton with an empty
preceding site.

The sole nontrivial choice P x different from y folds the post-move
gap 1 to 0 by returning this one unit to its former site. This is a
bijection of the gap-1 rows onto the gap-0 rows. To undo a fold put
one unit of the last pile at the next site, possible by the Catalan
bounds. On every ordinary cycle there are equally many gap-1 and
gap-0 rows by zero drift of the last particle. Thus the directed
multigraph of folds on cycles has equal indegree and outdegree at
each vertex. Every edge is reversible by directed reachability.
For instance in the acyclic graph of strong components every source
has zero outgoing edges, by summing degrees, and one can repeat
after removing that source.

The stopped basin is forward closed under A and P, and each of its
vertices reaches the root. Reversibility proves the last equivalence
in the theorem. Width one consists of a single fixed row.

More generally, at cut r given by (2), put u=x[:r] and a=sum(u).
For r=0 take u empty. The eventual stopped cycle is the ordinary
cycle of u followed by

    R_(n-a) || 0^(a-r).

In fact u always ends in a permanent zero when nonempty. The prefix
evolves autonomously under both operations, and once the marker
reaches r the rest is this fixed pile. The suffix x[r:] before
settlement is a Catalan row of mass n-a padded by a-r zeros, with
no internal permanent hole. To see the padding, a first drop below
zero of its prefix surplus must be a zero after a balanced Catalan
word. That zero is permanent since the balanced part's terminal bit
cannot push into it. By the choice of r this drop must be after all
occupied sites. There is such a drop if the suffix width exceeds
its mass. The suffix starts positive since a first zero is also
permanent.

It follows that the ordinary orbit of u is a complete component
label at fixed n. Every row with the same label runs by P to the
same cycle, and reversibility connects all of them. Different
labels cannot communicate because P iterates of each row end at
that orbit and the permanent separator isolates its prefix. More
explicitly, both choices preserve u's orbit and keep the padded
suffix in its own root basin by the theorem. This also proves
that the stopped transient is exactly the first hitting time of
the final value r.

## 3. Two nonnegative clocks and their exact refinement

For a basin row x put T(x)=min{t : P^t x=R_n}. On its ordinary
lap the integer weight at y=A x is

    v(y) = 1 + T(y) - T(x).

For x other than the root the old marker after one sweep starts at
b(P x)<=b(y). Both markers then use the same future carries. This
proves nonnegativity, with equality unless the last particle moved
right. At the root nonnegativity is immediate, and for n>=2 its
next step moves right. The weights sum to the ordinary period.

For an erodible row let H be its [erasure time](erasure-marginal-clock.md).
The eraser uses the same marker rule (1), starting at n. The active
prefix is balanced and agrees with the ordinary row. Its last
effective occupancy is a bit, so a pull there is precisely deletion,
after which all earlier sites still agree. Thus T<=H. At a terminal
visit z=u||1 one has T(z)=H(u), since the active markers start
identically. The usual erasure weight is therefore H(z)-T(z).

More precisely, if the next terminal visit after z takes q sweeps,
then

    H(z)-H(u) = sum_(j=1..q) v(A^j z).                      (3)

Indeed H(z)=q+T(A^q z) by the first deletion. This gives a splitting
of every erasure weight among the right moves in the following
terminal gap, including its endpoint.

On the packed lap write O_i for i ones. For 1<=i<n,

    T(A^i R_n) = n-i-1 + H(O_i).

The ordinary row starts with n-i then i ones. In n-i-1 stopped
sweeps the head drains into the stopped pile, leaving the balanced
prefix O_i before it. In particular for n>=2 the first weight after
R_n is n. The subsequent weights through phase n-1 are precisely
H(O_i)-H(O_(i-1)), so the [all-one plateaus](erasure-window.md)
apply to this part of every packed lap.

A positive forward jump of T(x) ordinary sweeps from a nonroot
canonical phase cannot pass the next root. At that root time the
ordinary prefix of any positive length would contain all the mass,
contradicting (1) with a still-positive stopped last site. Thus
starting with one ordinary step and repeating these jumps until
T=0 counts precisely a lap. Their endpoints, lengths and terminal
counts still have to be computed.

## Implementation and cost

[peak_gap_stopped.py](peak_gap_stopped.py) classifies a supplied
state by its stopped transient and eventual prefix period. It stores
the full stopped path up to first repetition. On a supplied ordinary
lap of length p it also evaluates both clocks at all phases in O(np)
marker updates. For each initial marker j>0, scan two copies of the
lap backward. A pull at site j-1 resets its clock to one plus the
next phase's clock for j-1. Otherwise increment the existing clock,
using infinity if no reset occurs. The second copy supplies the
wraparound. Each successful marker decrement takes at most p steps,
so finite clocks fit in O(log(np+1)) bits. These costs leave open
how to find or compress a long canonical lap.

Run `python -m unittest peak_gap_stopped_test` for component checks
through n=9, marker and clock checks through n=8, and initial packed
weights at n=17 through 25.
