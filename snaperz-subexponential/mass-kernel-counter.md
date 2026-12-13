# An even counter with maximal intervals at low digits

The [elapsed-time lift](mass-kernel-lift.md) can be used in every
internal wall search as well as on the outer packed lap. There is
a canonical choice among all eligible low digits. With this choice
a maximal lifted interval **never needs another lifted interval
immediately after it**.

The [counter](mass_kernel_counter.py) takes an integer cap k on the
half mass of a reduced problem. Let D be the number of direct steps
in the main table, including the first step of each uncached search.
Let S count new induced-edge requests in this table resolved by the
empty or short rule. From empty caches the total bit work on even n
is at most

    poly(n) (D + S + exp(O(k))).

All direct steps at full cost have no affordable lift at cap k.
This includes the packed origin. Steps below full cost are the
starts of the internal searches. The bound includes construction of
the labels, reduced tables, clipped binary powers and all searches.
It leaves open the growth of D+S for k=o(n).

## Nested lifts

Keep the half units and reserve A of the lift theorem. At half mass
m call a name fresh here if it has cost m and positive span. These
are exactly the old names at the largest cost. Consider an admissible
split

    x = (y, w, u),     M=m-c(y)+1,     0 <= w <= l(y)-1-A(u).

Admissibility includes presence of u at M and M<=k. At a fresh
x the suffix u is fresh at M. Direct substitution of the lifted
label gives

    A(x) = A(y).                                             (1)

Suppose a later digit is admissible and write

    x = (p, v, r, w, u),        y=(p, v, r).

Admissibility at the earlier digit v is now equivalent to
admissibility of (p,v,r) at v, using the same mass and cap.
In one direction truncate the earlier suffix (r,w,u) to r and
use monotonicity of A on extension. Conversely lifting r from v
gives c(y)=c(p)+c(r)-1 and l(y)=l(r). Thus the later split at
w is available inside the smaller problem on (r,w,u), with exactly
the same final half mass M. Equation (1) gives A(r,w,u)=A(r),
proving the converse.

Two consequences follow.

* Earlier eligibility stays constant throughout a later lift,
  because the prefix y is fixed.
* If the later digit can pay for a step, every admissible earlier
  digit can pay for it too. In its reduced problem the step is
  itself a lift at w, so it has debit zero.

Choose the leftmost admissible digit. If it cannot pay, none
can. Otherwise advance by the longest affordable prefix, stopping
early on leaving the fresh names. At a still fresh endpoint the
chosen digit stays admissible but cannot pay for another step.
Every earlier digit remains ineligible, and affordability at a later
digit would contradict the second consequence. This proves the
maximal-interval property. A fresh suffix at half mass M has at most
2M-3 digits by the minimum address mass. It therefore suffices to
look at the final 2k-2 positions for the split.

## Stopping an induced search

Use the [even recursion](wall-even.md), with J the outside matching
on old addresses, Q the positive matching. For J on (x,0) start on
the shorter name x with c(x)<m. Alternate J and Q, ending just after
the first J reaching cost below m again. Only the intervening names
are fresh. The elapsed time includes all J durations, all intervening
spans, and one extra half-tick.

Use a separate reduced table for QJ powers, clipping each after the
first step whose output has cost below its half mass. A power of
two is composed only if its first half has not already stopped.
To find the longest affordable interval double until the power is
too expensive or reaches a lower cost. In the expensive case descend
by binary place values. Nonnegative debits give a prefix test,
including any initial steps of debit zero. A query ends because
the debit of a complete orbit is its positive elapsed time.

When a lifted interval ends at a lower cost, its last Q has already
been performed. Undo it using the endpoint label and subtract the
endpoint's full L from the duration. Otherwise each included Q
charged exactly the required span, since the intervening costs were
m. One may skip right across a fixed edge. Following it once at
its full price gives a retracing path back to the start, exactly
the result of stopping there and doubling the approach. There is
no second fixed edge before this retracing ends. The direct steps
retain the fixed-edge shortcut.

## Outer count

At n=2m>=4 start on 2m-3 zero digits. This name is J-fixed and
all old names of this length are fresh. Iterate QJ to first return.
For each step charge its J duration plus its following positive
span to half the period. Charge the span alone to both terminal
visits and runs. These are precisely the diagonal sums. Indeed
alternation from a fixed endpoint gives a path, and QJ visits
all its vertices once by taking alternate vertices outward and
the others on the return. The J inputs and the following Q inputs
each traverse the same vertex set.

The origin has digit sum zero, so an outgoing step has positive
debit and must be direct. A lift cannot pass through an unobserved
origin because every lifted step decreases the digit sum by its
positive elapsed time. The special width-two answer is direct.

## Accounting

The number of lifted intervals is at most D. Each induced search
of the main table with last digit zero starts with a direct step,
including a search that immediately stops. Thus at most D+S new
requests enter its J cache. Store each label together with the
label of its mate. After computing one label the proper prefixes
of both names are also present. The following induction gives a
polynomial charge for all main-table label construction.

Count as external label calls the input and output labels of each
new J request, the labels needed by the direct steps and lifted
endpoints, and the prefix tests at the attempted splits. There
are O(n(D+S+1)) such calls. In constructing a label, first obtain
the shorter parent label. A low extension now uses known data.
For a high extension the shorter outside matching W returns a name
z. Its parent label, if any, is already cached.

* At a positive digit the short edge uses the mate of a known
  prefix for this parent.
* At digit zero the parent is the endpoint of J and its label
  is cached by that request.

Construct the label of z if still missing. Its length is one less
than the original name and its parent is already known. This
proves the prefix invariant, since the original mate is an extension
of the mate of z. Starting with a known parent, these subsidiary
labels form a single descending chain of length at most n, apart
from J requests charged separately. Allow O(n) such chains per
external call to obtain its own parent prefixes.

The reduced table contains exp(O(k)) possible names over all its
masses by the composition bound in the lift theorem. It needs O(n)
power levels per key since a full lap has positive integer debit,
an orbit has exp(O(k)) steps, and the available digit has O(n)
bits. We can replace k by min(k,n) throughout. The number of
lookups per lift attempt is polynomial. Constructing all new
reduced labels, edges and powers still takes exp(O(k)) poly(n)
work even with complete alternating searches. All times,
addresses and counts use polynomially many bits. The stated bound
follows, allowing ordered maps for worst-case lookup costs.

## Checks and measurements

Run `python -m unittest mass_kernel_counter_test mass_kernel_lift_test`.
Tests compare all main-table labels and edges through half mass seven,
clipped powers, nested lifts through half mass eight, packed counts
through width 36 and a width-42 check.

    from mass_kernel_counter import LiftedEven
    table = LiftedEven(12)
    print(table.count(50))
    print(table.work, len(table.labels))
    print(table.reduced.label.cache_info(), table.reduced.power.cache_info())

Each line below uses a fresh table. Cap zero uses the same paired
cache and orientation but never takes a lift. Outer steps are the
part of D at the top level. The last column counts constructed
reduced binary powers, including level zero. The D and S columns
exclude the separate reduced construction, so they are not timings.

| n | Cap | Period | Outer steps | D | S | Intervals lifted | Reduced powers |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 28 | 0 | 7520 | 78 | 1738 | 1064 | 0 | 0 |
| 28 | 12 | 7520 | 2 | 297 | 182 | 45 | 134 |
| 34 | 0 | 8920 | 103 | 2560 | 1466 | 0 | 0 |
| 34 | 12 | 8920 | 9 | 451 | 255 | 61 | 120 |
| 36 | 0 | 37586 | 3052 | 14269 | 9076 | 0 | 0 |
| 36 | 12 | 37586 | 24 | 1967 | 1261 | 288 | 791 |
| 40 | 0 | 21606 | 348 | 8940 | 6039 | 0 | 0 |
| 40 | 12 | 21606 | 26 | 2407 | 1808 | 338 | 1232 |
| 42 | 0 | 185444 | 94 | 63053 | 51133 | 0 | 0 |
| 42 | 12 | 185444 | 16 | 19761 | 18485 | 3958 | 8893 |
| 46 | 0 | 33812 | 2524 | 16418 | 9781 | 0 | 0 |
| 46 | 12 | 33812 | 28 | 2679 | 1879 | 342 | 1163 |
| 50 | 12 | 439822 | 6 | 43706 | 39311 | 7638 | 16659 |
