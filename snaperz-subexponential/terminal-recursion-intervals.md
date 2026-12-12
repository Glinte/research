# Maximal partial periods on any lifted suffix

The [forward margin theorem](terminal-recursion-local.md#forward-margins)
makes the valid anchors on a lifted suffix orbit an interval,
including when a query starts in the middle of a stay. Two
binary searches suffice to move to either end, even for
arbitrarily many periods. A third ordered list handles the peak
test in a matching query. All tables are built on demand in
[the implementation](terminal_recursion_intervals.py).

Use the [local lift](terminal-recursion-local.md) at a digit
\(s+1\) following prefix \(p\). Thus \(g_p\) is the cap
for this anchor and \(h_p\) is the site offset. Write the
current ordinary suffix head as \(z_j\), including its final
head digit. Along its ordinary head orbit let \(t_i\) be
elapsed ticks from a chosen head zero. Extend to doubly
infinite indices, adding the period \(P\) to \(t_i\)
after every \(N\) heads. Define
\[
 R_i=t_i+T(z_i),\qquad
 L_i=t_i+T(z_i)-B(z_i).
\]
Here \(T\) is raw stopped time and \(B\) is its maximum over
prefixes. Both arrays are nondecreasing. This follows for
\(R\) from the stopped-clock inequality and for \(L\)
from the forward margin theorem. Both increase by \(P\)
on translation by \(N\).

Put \(c=s-R_j\). The exact interval lifted at this cut is
\[
             L_i+c\ge0,\qquad R_i+c\le g_p .
\]
Indeed its anchor is \(R_i+c\) by the time shift formula.
These are exactly its two admissibility tests. Every successive
head in that interval lifts by the [head
rule](terminal-recursion-local.md#ordinary-and-head-successors),
so motion between the endpoints gives the ordinary itinerary
with the correct site offset.

Use the rightmost index for a forward jump, or the leftmost
for a backward jump. For example, divide \(g_p-c-R_0\) by
\(P\) to obtain the quotient \(q\) and remainder \(r\).
Then the rightmost index is \(qN\) plus the largest
\(i\in[0,N)\) with \(R_i\le R_0+r\). For the leftmost
index divide \(-c-L_0-1\) by \(P\) and add the first index
with \(L_i\ge L_0+r+1\) to \(qN\), using \(N\) for
an empty search. The minus one ensures correct inclusion of
ties across adjacent copies.

For a peak target \(H\), store in order the head indices
whose peak reaches \(H-h_p\). Clip the forward destination
to the first such index at or after \(j\). Clip the backward
destination to one past the last such index strictly before
\(j\). This excludes every sufficiently high **traversed**
group, using the half-open interval from the earlier endpoint
to the later. The forward search tests the destination itself
upon arrival. In reverse, the starting group is charged before
the jump and the destination is charged within the jump.

Take differences of prefix sums for ticks and terminal visits,
with ordinary orbit totals multiplied by the number of copies.
Terminal visits count only if \(p\) already has maximal
height. For a packed count no extra guard is needed. The
packed starting head leads through the root in its group.
Every lifted group stays at positive height because its fixed
prefix has positive height. Thus a jump can land exactly at
the packed start, and cannot pass through that entire group.

## Cost and checks

Each cycle entered into the table costs a polynomial in its
mass per head in addition to the smaller matching queries.
Store prefix sums, the two ordered arrays and a list for each
possible height threshold. Each jump at a fixed cut needs a
constant number of divisions and binary searches. A single
call tries at most the width in cuts. Both the individual
translation limit and the cycle table limit are configurable.
For example,

    from arithmetic_return_family import Family
    from terminal_recursion_intervals import Arcs, IntervalReservoir
    ordinary = Arcs(12)
    oracle = IntervalReservoir(Family(31, 435), ordinary)
    print(oracle.packed(12))  # (7520, 78) at physical width 28
    print(len(ordinary.cycles))  # 188 ordinary heads stored

This run uses 8717 distinct cached head-operation keys in
the reservoir, 2516 in the ordinary solver and 486 suffix
summaries. At physical width 35 the same settings on a fresh
solver take 504933, 721439 and 80524 respectively, against
a period of 201661. Larger limits can also add substantial
cost by exposing long ordinary cycles. Neither the speed of
the jumps nor these finite examples bound the total number
of sparse queries subexponentially.

For weighted seeds with very large parameters, `Arcs(9, overflow=True)`
also tries longer suffixes whenever the containing stay exceeds
the Catalan number at that suffix mass. This option keeps the
cycle limit for ordinary stays of smaller size.

Run `python3 -m unittest test_terminal_recursion_intervals`
for both directions at every ordinary head through mass eight,
using several anchors and peak targets, plus weighted tests
with thousand-bit parameters and packed comparisons through
physical width 32.
