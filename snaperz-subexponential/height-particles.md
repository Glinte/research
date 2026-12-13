# Contact coordinates by threshold crossings

Write h for the heights of a Catalan word x, with h_i the mass of
the **first i** cells minus i. Equivalently x_i=1+h_(i+1)−h_i.
On a ring of mass equal to its circumference, integrate with minimum
zero. Let C be the [contact conjugator](reflection-bridge.md) called F
there, applied between consecutive zeros. Write a for the heights
of C(x). Let h(t) denote the heights after t inverse sweeps I, using
the [inverse ring rule](ring-parking.md) in the cyclic case.

**Theorem.** For every cut i and every j≥0,

    a_i > j   iff   h_i(j) > j.                              (1)

Thus a_i is the first time h_i(t)≤t. In particular at every level
j, the whole binary history above j is just shifted in time when
changing from I to the decreasing scan on the contact coordinates.
On the critical ring this holds up to the all-one exit, or forever
with a self-loop there.

Both C and its inverse can be computed by removing layers, each
round costing linear time in the width. The number of rounds is at
most the longest positive run in the input heights. The inverse never
has to enlarge a spatial period even when the intervening
[height lifts](height-rows.md) would double it.

## Removing a layer

At heights (l,b,r) the inverse update J gives b when l=b+1, otherwise
l when b=r+1, and b+1 in the remaining case. The finite exterior zeros
stay fixed. Use M(h)=(Jh−1)₊, with the positive part taken separately
at each cut. Then

    M^j(h) = (h(j)−j)₊.                                     (2)

Indeed J increases a height by at most one, so a coordinate already
at most j cannot exceed j+1 next. At b>j, both comparisons with
its neighbors are unchanged by subtracting j with floor zero. For
the right comparison this uses r≥b−1. The copied left value, if
already at most j, gives zero on both sides after clipping. At a
constant zero ring the normalization of J has no effect after clipping.

Write P(v) for a prime with inner Catalan word v. Its height string,
apart from the initial zero, consists of one plus the heights after
each cell of v, followed by zero. Under M, zeros persist and the
positive string becomes the heights after each cell of I(v).
This follows from the same triple rule, using the following details
at the ends.

* At the first positive cut, subtracting one makes its old left
  neighbor −1. Replacing it by zero preserves the comparison and
  gives the same clipped result.
* The last positive height is one. Its right neighbor is zero,
  and the next clipped value is zero for all possible left neighbors.

This also handles a single positive cut. A singleton prime has none.
Hence a positive run of length m disappears within m steps.
The vector of times to zero acts on separate primes independently.
On P(v) it gives the prime around the recursively computed image of
I(v). This is C, since C(P(v))=P(B C(v))=P(C(I(v))) with B the
decreasing scan. This proves (1) by (2).

## Inverting the crossing times

Let H be the height predecessor and S a one-place left shift.
The [circular conjugacy](cyclic-fuss.md#5-the-erasure-tree) gives
H a = S times the heights of C(I(x)) for nonzero a. Take any
successive lifts a⁰=a, H a^(j+1)=a^j, allowing repetitions. Apply
(1) to the row with contact heights a^j, at cut i+j. Its jth
inverse image has heights h shifted right by j. Consequently

    h_i > j   iff   a^j_(i+j) > j.                           (3)

There is no need to evaluate the full lifts. For each input a
compute z_i=(a¹_(i+1)−1)₊ in cyclic order from any zero.

    z_i = 0                              if a_i=0
          min(z_(i−1),a_i−1)             if a_(i+1)<a_i
          a_i−[z_(i−1)=a_i]              otherwise.

This is the lift formula after clipping, so it is independent of
the choice of lift. The same equation on (S^j a^j−j)₊ gives
(S^(j+1) a^(j+1)−j−1)₊. At an entry above j, a fall remains
detectable and the equality test is unchanged after subtracting
j. At or below j, the next lift value is at most j+1. Again every
positive run loses at least its final coordinate per step. By (3)
the times to zero in this computation give h exactly.

## The ordinary boundary in the height sweep

On balanced rings the [two-step correspondence](cyclic-fuss.md)
already gives the cyclic particle sweep and describes its exceptional
predecessors. For the ordinary even-width count place m marks
p_i≤2i, p_0=0, on **2m+1 sites**. Let X count the marks per site
and integrate 2X−1 to give a height a with drift −1 per lap.

The same predecessor rule applies to these heights. If e_s is one
plus the forward difference of a and f_s=(Ha)_s−a_(s+1), use

    f_s = −1                       if e_s ≥ 2
            0                       if e_s = 0
            e_(s+1) + f_(s+1)       if e_s = 1
    e'_s = e_(s+1) + f_(s+1) − f_s.

Both passes have a nonflat step since the drift is −1. Starting
with e=2X, two passes and a right shift by two give twice the mark
counts of the [ordinary F₂ sweep](fuss-sweep.md). Indeed the
decreasing-scan calculation of the circular correspondence only
uses differences and still applies. The extra site is empty before
each scan. At the gate into that site the original last site has
at most one particle, so the extra gate is inert. Now apply the
[duplication identity](orbit-lift-diagonal.md) twice in rank
coordinates. More precisely, the first scan separates the last pair
and the second gives the duplicated F₂ output. Without the extra
site the same reasoning works if p_(m−1)<2m−2.

With all marks initially at zero, twice the first return time is
p_(2m) and the parity of visits to a last mark at 2m−2 is epsilon_(2m).
The crossing formulas and the boundary identity give no bound on
the cost of iterating to that return.

Run `python3 -m unittest test_height_particles test_cyclic_fuss`.
The [implementation](height_particles.py) is checked against the
independent contact conjugator and literal inverse powers on every
critical ring and Catalan row through width eight. The sweep tests
also cover ordinary position words through seven marks and two
cycle branches through level 651.
