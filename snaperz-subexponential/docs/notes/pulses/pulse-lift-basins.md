# Common orbit classes and the right wall placed anew

Use the [variable-threshold position rule](pulse-lift-extension.md).
Write F for the sweep on m particles, p for the final position and
F_a for the sweep at fixed wall a. Define a map H by clamping at the
final position of the input,

    H(x) = F_(p(x)) x.

This map can merge states. Each input eventually reaches a cycle
of H. Two inputs are in the same basin if they reach the same
cycle, allowing a phase difference. Write R_ell for the first
return to a final tie after adjoining a particle of threshold ell.

**Theorem.** For every ell>=1, the common orbit classes of the two
permutations R_ell and R_(ell+1) are exactly the basins of H.
The partition is independent of ell. The same classes are obtained
using just F and H, even when only forward applications are allowed.

In particular the following describe the same class L.

* The class reached from the packed root by choosing between the
  two extension permutations.
* The states eventually packed by H.
* The states for which every gap is at most its own threshold at
  some time on the ordinary F-cycle, with times allowed to differ.
* The prefixes which can become packed on an ordinary larger sweep
  after appending some number of particles.

This is a reachability statement with choices of rule or suffix.
The one prescribed canonical cycle can be strictly smaller. For
example at m=4 with threshold one, L has 14 states and the packed
F-cycle has six.

## 1. A recursive invariant

Write an m-particle state as (x,y) with prefix of length m-1
and last threshold k. In this section F,H,p refer to the prefix
maps. Let M(x) be the largest p on its F-cycle. Mark the final
gap as a permanent barrier if

    y > M(x)+k.                                                 (1)

Then the last particle cannot move, and the prefix follows F
without interference. The same remains true with any further
particles appended on the right, since the last gap in question
always exceeds its threshold.

Label a word recursively, starting at length one with the empty
label. If (1) holds use the triple consisting of rank m-1, position
y and the prefix F-cycle. Otherwise inherit the label of x.
In particular the empty label says that no prefix has such a
barrier. The rank in a nonempty label gives the last barrier.

We prove simultaneously by induction that labels are invariant
under the full sweep and that they identify exactly the basins
of the clamped map. Length one is immediate. The barrier case
is also immediate. At an active extension, consider first the
ordinary full sweep.

* When y>p(x), the prefix follows F. If the last particle rises,
  it began at y<p(x)+k so its new position is at most M(x)+k.
  It can also stay or copy the final prefix position. All these
  cases remain active with the same label.
* On a tie y=p(x), the prefix becomes H(x) and the last position
  increases to y+1. The inverse wall bound from [the extension
  proof](pulse-lift-extension.md#1-the-input-and-the-wall) gives
  p(F^(-1)H(x))>=y. Hence M(H(x))+k>=y+1. The new state is
  active and H preserves the prefix label by induction.

For the full clamped map a gap above k stays at position y
while x takes ordinary steps. Since (1) failed, the gap must
eventually become at most k. A gap in 1,...,k then copies the
new prefix end, yielding a tie. On ties the clamped map acts by

    (x,p(x)) -> (H(x),p(H(x))).

Thus its eventual cycle is the tie lift of the prefix basin's
cycle. Every cycle produced this way has a final tie throughout,
so it is distinct from the barrier cycles. This proves both
inductive assertions.

If an actual gap stays above its threshold throughout the full
ordinary cycle, all earlier ranks are independent and that gap's
right particle is fixed. The strict inequality then holds at
the maximum on the earlier prefix F-cycle. This proves (1) at
the corresponding prefix and establishes the gap interpretation.

## 2. Arbitrary suffixes and a packing witness

In a larger sweep the chosen prefix evolves by F when the next
particle lies strictly above its final position. It evolves by H
on equality, since the next position is then precisely the wall.
Consequently every label persists on every such projection. In
particular, reaching the packed prefix requires the empty label.

Conversely, if H^t x is packed, append t copies of p(x) and use
any positive new thresholds. At step one the first t-1 appended
particles copy the updated prefix end. Each has a tied particle
on its right. Thus at step j<=t the prefix follows H and retains
at least t-j further copies of its new end. The promised prefix
is packed after exactly t sweeps if t was its first clamped
packing time. This also realizes an arbitrary finite piece of
clamped evolution for any starting prefix.

The suffix need not pack simultaneously. No cheap upper bound
on t is used. Even the clamped evolution can require ordinary
prefix waits. The [witness code](../../../pulse_lift_basins.py) is
literal and can spend as much time as a full cycle search.

## 3. Two adjacent extension thresholds suffice

The [level formula](pulse-lift-extension.md) writes the tie return as

    R_ell = F D F^(ell-1) psi,
    psi(x)= F^(-p(x)) H(x),

where D preserves each individual F-cycle. In particular R_ell(x)
belongs to the F-cycle of H(x). Also

    R_(ell+1) R_ell^(-1) = (F D) F (F D)^(-1).

The conjugator F D preserves each F-cycle as a set. The quotient
therefore has exactly the F-cycles as its orbits, with a possible
reordering of phases within each one. The two extension permutations
can move around these cycles and connect each x to H(x).
This reaches the common eventual H-cycle from every input in its
basin. Since the generators are finite permutations, every such
path can also be reversed using positive powers. No edge leaves
the basin.

Every R_ell step can itself be realized by applying H once then
a nonnegative power of F, since its endpoint is in that F-cycle.
Thus forward F,H choices alone have precisely the same reachability.
The proof gives existence, without a time bound for constructing
these powers or the connecting paths.

An immediate consequence is that any autonomous state summary
for both adjacent-threshold returns, with a decoder recognizing
the unique packed state, must distinguish every state in L.
Indeed a word sending one input to the root cannot send a different
input there. A family of explicit states in L is obtained by taking
each successive gap in 0,...,k_j independently. In particular

    |L| >= product_j (k_j+1) >= 2^(m-1).

The lower bound counts distinguishable states. Binary coordinates
can encode exponentially many of them. A linear dimension bound
for a slightly richer family follows next.

## 4. A small additional wall forces the alternating group

Let U apply F_1 when p<=1 and fix the other states. Equivalently
this is the unit-threshold tie return at wall one when that input
is admissible, extended by the identity. At p=1 the tie copies
immediately. At p=0 the root first splits, then gives the same
result after the next sweep. This conditional wall permutation
has support

    S = {x_r=(0^r,1^(m-r)) : 1<=r<=m}.

All these states lie in L. On S the map U is the m-cycle sending
x_r to x_(r-1), with x_1 sent to the root x_m. Indeed the last
zero advances if possible, and all later ranks copy because they
have gap at most one with ties to the right.

**Theorem.** For m>=6 and every positive threshold list, the
group generated on L by R_1, R_2 and U contains Alt(L).

The proof uses the elementary overlap arguments from the
[rank group](../../../rank-group.md). For completeness, 3-cycles on a
connected family of triples generate the alternating group of
its union. Starting from one triple, conjugating a new overlapping
triple by the current alternating group gives any choice of its
one old point. Two such triples give a 3-cycle on two old points
and one new point. This adjoins that new point and then the other.
A triple already sharing two old points needs only the one
adjoining step. Orientations are immaterial since inverses are
available. In particular if a transitive group contains Alt(W)
and each generator sends W to a set intersecting W, it contains
the full alternating group. Indeed the translates of W are
connected by these overlaps, and each carries its own alternating
group.

The first-return rule at ell=1 gives R_1=F C, with C the disjoint
product of the positive F_a returns to p=a. Here C permutes S,
fixes its root and sends x_1 to x_(m-1). The unrestricted F sends
the root to x_(m-1). For r<m the last rank usually advances to
two. The only possible exception is r=m-1 and last threshold one,
when it copies to give x_(m-2). Thus

    R_1(S) intersect S = {x_(m-1)}       if the last threshold >1,
                          {x_(m-1), x_(m-2)} otherwise.

Also R_2 sends x_1 to x_(m-1). Indeed on the first step the
parent clears to the root and the new particle advances to two.
On the second the gap equals the appended threshold, so the new
particle copies. All three generators therefore send S to sets
meeting S.

Put V=R_1 U R_1^(-1), an m-cycle on R_1(S). If the two cycle
supports meet in one point, their commutator is a 3-cycle on
that point and its two successors. Conjugate by powers of U.
These triples contain consecutive pairs of S and a common point
outside S, giving Alt(S) with all other points fixed.

Otherwise let a=x_(m-1), b=x_(m-2). Then U sends a to b
and V sends b to a, since R_1(x_1)=b and R_1(x_m)=a.
Writing c=U(b) and e=V(a), the commutator U V U^(-1) V^(-1)
equals (a e)(b c). Conjugating this by U^3 gives another double
transposition whose support meets the first only at e, because
m>=6. Their commutator is a 3-cycle on e,a,U^3(a). All its
U-translates share e and cover S. Again the group contains
Alt(S) with all other points fixed. The overlap argument and
Section 3 prove the theorem.

**Feature consequence.** Suppose a fixed feature map on L over
any field admits a linear update for each of the three operations,
and even an arbitrary decoder of the packed indicator. Then the
dimension is at least |L|-1. For affine updates it is at least
|L|-2. Indeed the feature values must be distinct by transitivity.
Any linear relation with unequal coefficients at two states can
be subtracted from its image under a 3-cycle to produce a nonzero
relation on at most three states. A further 3-cycle moving one
of those states and two unused states would equate two feature
values, a contradiction. Thus the space of relations has dimension
at most one. For affine updates append a constant coordinate.

This concerns common features with arbitrary switching, including
the conditional wall-one operation. It leaves open a method for
one fixed return permutation, nonlinear updates or changing the
encoding between steps. It gives no growth bound on the physical
period and requires no such bound.

Run `python -m unittest pulse_lift_basins_tests`. The checks
include direct barriers, complete clamped basins, joint orbits
for adjacent small and huge thresholds, the packing witnesses
and the supports in the commutator proof.
