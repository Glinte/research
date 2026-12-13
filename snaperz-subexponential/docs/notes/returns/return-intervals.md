# An ordering-independent interval obstruction for the return clock

**Theorem.** Give the sixteen-cell section states **any numbering**
by consecutive integers. Suppose the first return is a permutation
of k interval isometries, each a translation or reflection. Suppose
its duration is given on l intervals by polynomials of total degree
budget D, the sum of the degrees of the individual polynomials.
Zero and constant pieces cost zero degree. Then

    64^r <= 1 + r (k+l-2+63D)                              (1)

for every r>=1 with n>=1784r+24. This holds even after restricting
the section to the native even sectors at even widths. It holds in
physical coordinates or in any conjugate coordinates, since the
ordering is free. The same bound with n replaced by m+16 and
1784 by 3(d+q)+386 holds for the whole [arithmetic return
family](../../../arithmetic-induction-closure.md) on m-cell words.

There are two other consequences on the ordinary sweep permutation.

* On the [sixteen-cell suspension](../../../section-prefix-recognizer.md),
  even intersected with the native sectors, in any ordering, the
  sweep and the single bit [head>=4] together require exponentially
  many pieces. The same holds for [head=1] or [head>=17].
* On the full Catalan domain, the ordinary rank scan and the scan
  with just its first gate moved to the end require exponentially
  many pieces in **any common ordering**, with no observation
  requirement at all. Each of the two scans alone has the original
  canonical period and terminal trace.

Unlike the [tower-order theorem](../../../tower-interval-obstruction.md)
there are no ordering constraints. Here the extra premise is
a clock, a readout or a second map. These bounds apply to explicit
interval realizations of the indicated maps, including factorizations
into interval permutations whose total piece count is charged.
They leave open orbit-equivalent pairings, a different weighting
with the same aggregate, one unobserved sweep in an arbitrary order,
and restrictions to the erodible or canonical domain.

## Cutting an interval by entire itineraries

On a line of N integer ranks, suppose S is a permutation of k
isometry pieces and an observation is constant on l intervals.
For r observations along S at times 0 through r-1 there are at most

    1 + (r-1)(k-1) + r(l-1)                               (2)

distinct words. Consider adjacent ranks still together after
choosing the pieces through the current time. They are still
adjacent in the image. Each new cut between adjacent image
ranks can separate at most one such pair by injectivity.
Apply this at the k-1 map cuts before each step and the l-1
readout cuts at each observation. The argument allows a different
map and readout at every time. In particular a composition of
permutations with piece counts k_j has at most 1+sum_j(k_j-1)
pieces, regardless of the intermediate numberings. The inverse
has the same isometry piece budget.

Now choose a linear order of the 64 possible clock values
c+4,c+6,...,c+130 with c=d+q. Test the value against the 63
intervening half-integer thresholds, distinguishing all 64. On a
polynomial piece of degree u there are at most 63u resulting
cuts. Indeed a change between consecutive integer ranks
requires a real root in between, and all comparisons
can be made at nonintegral thresholds since clock values are
integers. Use e.g. c+4.5 for the first threshold. The whole
observation needs at most l-1+63D cuts.

The [duration constructor](return-wire.md) realizes every one
of the 64^r lists in inverse order starting one step before its
end. Apply (2) to that start and S=F^(-1). This proves (1).
The proof uses only a linear number of return steps for each
input. No assumption on growth of primitive periods occurs.

## Reading the durations from one bit

Take c=466 and the same inputs decoded to the sixteen-zero section.
Read the first 596r+1 ordinary inverse phases from each, starting
at the decoded phase itself. At inverse times

    S_j = 466j + t_1 + ... + t_j,       1<=j<=r,

the head peaks at 16+t_j. Between S_(j-1) and S_j there is no
other peak above sixteen, with S_0=0. Indeed in forward order
the [prefix certificate](../../../section-prefix-recognizer.md) has its
autonomous part of mass sixteen. In the first fifteen response
rows the parameter has not yet reached the head. All these heads
are at most sixteen. At response row fifteen the head is 16+t_j
and it then decreases by one to reach one.

Equivalently in inverse time a head increases by one or resets to
one. It resets immediately after each peak. The runs of [head>=4]
of length greater than thirteen therefore have lengths 13+t_j
and end at the indicated peaks. Ignore the initial observation
and read the first r such runs. A run ending at the last observed
phase is counted there, since S_r<=596r. The same reading works
with the lengths t_j at threshold seventeen, or 15+t_j for runs
avoiding head one. Thus each one-bit trace distinguishes 64^r
inputs.

Consequently any ordinary invariant domain containing these
witnesses with k sweep pieces and l intervals for the bit satisfies

    64^r <= 1 + 596r(k-1) + (596r+1)(l-1).                 (3)

This includes the full domain. Either direction of time costs
the same. An arbitrary numbering optimized for the observation
or for the permutation is permitted.

## Removing the readout in a common order

Let B=H_1 A H_1 be the [other scan](../../../rank-group.md). For n>=3,

    A x = B x    iff    x_0>=4.                           (4)

Indeed the first rank gate H_1 acts on heads one and two by
exchanging (1,b+1) and (2,b), leaving higher heads fixed.
At a head of at least four it fixes both x and A x. At three
it fixes just x. On the exchanged pair, compare A H_1 with H_1 A.
For b>0 the resulting heads differ. At b=0 let v=x_2, which
is positive by the Catalan inequality. The second coordinates
differ, being 1 and 1+v in some order.

Suppose B has h pieces in the ordering used for A. On the
common refinement of at most k+h-1 intervals the two isometries
coincide everywhere, nowhere, or at one single point. Thus (4)
has l<=3(k+h-1) intervals. Equation (3) proves the common-order
bound without having to represent either a clock or the first
rank gate separately. This obstruction uses two individually
valid orders of the rank scan. A method committed to only one
of the two need not implement the other.

The [tests](../../../test_return_wire.py) include a direct comparison
of (4) with both rank scans through width nine, and the sampled
inverse phases of a three-letter duration sequence.
