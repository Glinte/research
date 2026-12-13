# Ordinary wall lifts and the support of the erasure clock

The [maximal interval counter](mass-kernel-counter.md) works at
**every width**, including odd widths, with the direct addresses of
[wall stacks](wall-stacks.md). Its total bit work remains

    poly(n) (D + S + exp(O(k))).

Here k bounds the ordinary mass of a reduced problem, D counts direct
steps including those inside recursive searches, and S counts new
empty or short edge requests in the main table. An exponent below
linear would require a bound on D+S at some k=o(n).

There is also a physical interpretation of the interval test on the
diagonal. Its debit at each outer step equals the corresponding
[erasure marginal](erasure-marginal-clock.md). A lift crosses only
zero marginals and preserves the exact positive visit counts.
Some zero marginals still need direct steps.

## Both choices of clock units

The [shared recurrence](mass_kernel_units.py) uses a parameter b.
Take b=1 in paired half units at even mass, and b=2 in ordinary
units for any mass. Write c,l for cost and span, equal to B,g in
the ordinary case. Keep L=M-c+l. The outside edge used for a search
is J in paired units and W itself in ordinary units.

* The empty name has cost b, span zero and search duration b.
* For a low digit the cost increment is b-1 and the new span is
  zero. In the high rule the cost is r+1 and the span is the
  lower W duration minus b-1, at r=c+v-l.
* A positive last digit has short duration b. At zero the search
  alternates shorter search and Q edges until reaching cost below
  M across a search edge. Add b to the duration. Thus the raw
  rule stops at B<M and skips exactly the new addresses.
* A raw address may be extended only if c<M and 0<=v<L. In paired
  units the inequality 0<=v<L suffices. A raw search edge applies
  at every present name. The paired search edge requires L>0.

These are precisely the cited wall rules. The paired label still
uses W for the high rule, computed separately when it differs from
its induced edge J.

## The lift in ordinary units

Use the [lift notation](mass-kernel-lift.md), including h(x) for
the number of digits, S(x) for their sum, and e for the chosen
outside edge. The two formulas become

    A(x)   = b(1+h(x))+S(x)+S(Qx)-c(x)+l(x),
    B_e(x) = b(1+h(x))+S(x)+S(e x)-M-D(x).

In particular the debit of x to x'=Q e x remains

    d = A(e x)-B_e(x) = D(x)+L(e x)+S(x')-S(x).

All steps in the lift proof now have the same identities.
At the empty address A=0 and B_e=-M. A low extension preserves
A since the new digits of the two mates sum to l-1 and the cost
increases by b-1. For a high extension (p,v) put u=W_r(Qp).
The cost r+1 and span D-(b-1) give

    A(p,v)=A(p)+A(u)-B_W(Qp).

The positive-digit short rule gives B_e(p,v)=A(p), as the two
digits sum to L(p) and the duration is b. At zero the extra b
cancels the extra digit in B_e. The remaining alternating expression
is the sum of shorter B_e values minus the intervening A values,
using L=l whenever c=M. Thus the same induction proves the
nonnegative debit, lifted label and consecutive step criterion
with unchanged mass shift c(y)-1 under prefix y and a low digit.

The reserve of (y,w,x) is again A(y) whenever the lift is admissible.
Hence the nested-interval proof applies verbatim. At an eligible
raw split with reduced mass j the remaining address has at most
j-2 digits by the prefix minimum mass, so the final k-1 digits
suffice for the search. Use fresh to mean cost M on the raw wall,
including span zero. All addresses on the diagonal have this
cost. Iterate QW from the W-fixed all-zero name of length n-2.
The elapsed time is the ordinary period. Each step charges L+1
positive visits and one run. The same main-table cache and reduced
power accounting as for paired units proves the work bound.

## Physical meaning

A raw name x at pre-departure from the terminal wall has a stopped
marker clock

    T(x)=1+h(x)+S(x),

the length of its entire stopped prefix code. A step takes
t=D(x)+L(e x) ordinary ticks to the next pre-departure. Thus
d=t+T(x')-T(x) is the advance of the head completion time.

On the diagonal let the physical pre-departure be u followed by
a singleton. Its stopped time is H(u), since the earlier prefix
is balanced and a charge is a deletion. Every terminal visit has
this form. Under one ordinary sweep the terminal clears or remains
positive. If it remains positive, the two erasures of the full
word and u agree after that sweep, giving zero marginal.
Consequently along the lap only the final visit of a positive
run can have nonzero marginal.

From the last positive phase at x the next deletion occurs at
entry to the next run. Its remaining eroder then has clock equal
to the stopped time of that entry. Until the last positive phase
of this new run, each ordinary sweep of the full word is a stopped
sweep. Hence

    H(u followed by one)=t+T(x'),
    H(u followed by one)-H(u)=d.

Equivalently the [erasure weight](erasure-marginal-clock.md)
telescopes over all visits in the step, and every term after its
first vanishes. In particular **every positive erasure marginal
requires a direct outer step** at every cap.

## Checks and measurements

    from mass_kernel_counter import LiftedWall
    table = LiftedWall(14)
    print(table.count(35))
    print(table.work, table.reduced.power.cache_info())

These cold runs include odd widths. Paired half units remain
available separately as `LiftedEven`. The two main-table columns
exclude the separate reduced construction.

| n | Cap | Period | Positive runs | Direct outer steps | D | S | Reduced powers |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 0 | 3753 | 649 | 649 | 2388 | 1911 | 0 |
| 25 | 14 | 3753 | 649 | 45 | 344 | 239 | 164 |
| 27 | 0 | 5634 | 1290 | 1290 | 3668 | 3508 | 0 |
| 27 | 14 | 5634 | 1290 | 34 | 572 | 501 | 486 |
| 29 | 0 | 11279 | 173 | 173 | 5478 | 5458 | 0 |
| 29 | 14 | 11279 | 173 | 25 | 1330 | 1375 | 894 |
| 31 | 0 | 115318 | 7168 | 7168 | 65433 | 73403 | 0 |
| 31 | 14 | 115318 | 7168 | 422 | 19079 | 23782 | 7483 |
| 35 | 14 | 201661 | 19586 | 168 | 32401 | 46506 | 8300 |

Run `python -m unittest mass_kernel_units_test mass_kernel_counter_test`.
Checks include both underlying recurrences, the raw reflection and
every raw outside edge through mass ten, nested raw lifts, and
packed periods and pulse counts through width thirty.
