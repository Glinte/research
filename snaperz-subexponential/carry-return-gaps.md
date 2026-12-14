# Discharges and moving gaps

The [counter](carry_return_gaps.py) erases all ticks at empty sites
and all adjacent 11 ticks from each site history. A second family
of words follows the motion across each gap of empty sites.
Here is a sufficient condition for counting the packed period.

Use inverse ticks starting with the packed root and ending just
before the first return. Sites are 0 through n−1. For a fixed site i,
write L,S,U for the support bits left of, at and right of i. Missing
sites are empty. A **discharge** means SU=10. Define two families of
words, each in its own chronological order.

* At each site i, record just the discharges. Each letter of D_i is
  (x,L,k,c,g), where x is the pile size, k is the next occupied site
  strictly to the right, or n+1 if absent, g is the length of the
  immediately preceding 11 run, and c counts its ticks with L=0.
  Use only the observed past for the initial discharge.
* At each k=2,...,n−1 and k=n+1 record discharges with that k,
  regardless of their site. Each letter of C_k is +1 if x>1 and
  −L otherwise.

Let Z be at least one and at least the number of distinct length-r
substrings divided by r for each separate word and every r>0.
**The period, terminal parity and pulse count are computable from
n alone in poly(n,Z) bit work.** This includes finding the words.
A uniform subexponential grammar bound for each of the separate
words would therefore suffice. No such bound is known.

## Reading the gaps

By the [inverse rule](local-history.md), an empty site receives
the positive part of the left pile minus one. For x positive the
new value is 1−L+x U. During a run of 11 at i, once L becomes one
it stays one, and that run ends in a discharge. Each tick shortens
the initial string of occupied sites starting at i by one until
just site i remains. Thus

    0 <= c <= g <= n−1−i,     L=0 implies c=g.

A discharge together with those g earlier ticks is a piece of a
positive interval. The pile starts at v=x−c>0, gains one on each
of the first c ticks, then stays constant up to the discharge.
Call a discharge A for x=1 and B for x>1. A B wakes the site on
the right, an A leaves it empty. Either leaves the site itself at
1−L. As long as a site is empty, the support of its right neighbor
is frozen.

Call k the color of a discharge. A finite color k occurs exactly
when k is occupied and k−1 is empty. Then the discharging site is
the last occupied site q before k. While k−1 is empty, k remains
occupied. The frontier q moves by the step recorded on C_k.

* After B the site q+1 is occupied.
* After A with L=1 the site q−1 remains occupied and q empties.
* After A with L=0 the same q stays occupied.

A finite color is born only just after B at k−1 with L=1, with
q=k−2. Its lifetime ends with a +1 step at k−2. No finite color
is present initially. Read C_k as a walk on 0,...,k−2 starting
at the top and resetting there after each such exit. Color n+1
is permanent, with a walk starting at 0 and staying in 0,...,n−1.
Its frontier is the rightmost occupied site. There is one step
of this walk per tick.

## Testing proposed prefixes

An auxiliary word P_i gives L on all SU=11 ticks, needed when the
test ends partway through a piece. On the true lap this is just
D_i with each letter replaced by

    0^c 1^(g−c),

followed by at most n extra bits. Hence P_i has a grammar of size
polynomial in n and Z by the [history construction](local-history.md).

Given proposed words and a horizon H, check for the true prefixes
on H ticks, with no second packed input. At H=0 use the root.
Otherwise read H letters of the permanent color. Label each by its
departing site and check the walk. Proceed downwards in i.

1. For each k at least i+2, project C_k to the steps departing
   from i. The sum of the lengths fixes how much D_i to read.
   Compare the projections with the steps obtained by filtering
   D_i by color. Check all field bounds, including x=1 at the last
   site. The first discharge, if any, has permanent color and g=0.
   The next discharge after A must have its same color and g=0.
   After B the next g is positive.
2. The number of 11 ticks here is already known, initially zero
   at the last site. Read that much P_i and check its required
   expansion above. The remainder must be a trailing run
   0^a 1^(h−a) with h at most n−1−i, possible only after B if h>0.
   This gives the pending gains a and span h at the endpoint.
3. Together D_i and P_i now account for all positive ticks, at
   most H. The number with L=1 is the 11 count for site i−1.
   The number with L=0 gives the length to read on C_i for i>=2.
   Tag and check that walk. For i=1 the latter number must be
   zero. At i=0 all H ticks have S=1,L=0.

Recover the endpoint by total flux. With f_(−1)=n use

    f_i = sum_(D_i) (x−1) − length(P_i),
    end_i = f_(i−1) − f_i.

Require a nonnegative Catalan endpoint and the correct final
frontier for each color present there. At the head the first
discharge must have x=n, and no other one may have x=n.

### Grouping positive intervals

In each D_i end an interval after each L=1. Each piece after the
first in an interval must start at one. If the endpoint is positive,
append a final piece starting at end_i−a>0 with h ticks and no
discharge. This includes activation exactly at the horizon, with
zero ticks observed. If the endpoint is empty require h=0 and no
open interval. The head has one interval starting at n.

For each interval make a record (v,r,s,z). The first pile size is v.
The left support during the interval is 0^r 1^s. Sum the contributions

    (c+1−L, g−c+L) per discharge,
    (a, h−a)        for the final unfinished piece.

The color z for the gap after the interval is the closing discharge's
color for A, i+1 for B, and zero as a placeholder for an open interval.

At adjacent sites X and Y=X+1 compare the B discharges at X with
the positive intervals at Y, one for one in order.

* Require x−1=v. The L bit of this B at X must equal [r>0].
  When r=s=0 use [end_X=0] instead.
* Require s to equal the next g at X or the final pending span
  there if no later discharge is seen.
* Require the B's color to equal the preceding Y interval's z,
  using permanent color before the first. If X ends with A, its
  color must equal the last Y interval's z or the permanent color
  if no interval was seen.

Finally compare the positive r values with the lengths of successive
lifetimes in C_Y. Count only observed ticks. The lifetime must end
in a top exit exactly when s>0 or end_X>0. For Y=1 use no lifetimes.
All comparisons use ordered projections with no sorting by time.

## Why these tests force the actual timing

The tests specify candidate histories even at sites where the
empty runs could be very long. To see the implicit timing, insert
the following empty ticks into each site's positive pieces.

* Before the first discharge count the steps of the permanent walk
  before its first visit to this site, or H if it never visits.
* A discharge with L=0 needs no empty ticks.
* After B at i with L=1 insert the corresponding lifetime of
  C_(i+1). This is the r from the matched interval to the right,
  possibly zero at the horizon.
* After A at i with L=1 and color k count the steps strictly after
  that step of C_k up to but excluding its next visit to i, or
  through the end of C_k if there is no such visit. These are the
  steps of a downward excursion. It cannot reach a top exit
  without first revisiting i.

Only the proof uses these insertions. Each visit to i in a
particular walk has an unambiguous ordinal in D_i by the projection
test. We show by induction from the head that the histories agree
in time, including incomplete intervals at H.

The head has all H ticks. Assume X has its timeline. Each B at X
starts a Y-positive interval on the next tick. First X is empty
for r ticks by the insertion rule and the lifetime test, then
positive in 11 for s ticks by the next-span test. This gives
exactly the Y pieces and left supports in each positive interval.
The intervening Y-empty blocks at X consist of a string of A
discharges followed by a B, possibly truncated at H, including
the empty ticks after their A discharges. The first such block
also includes the initial zeros of X. The colors within each
block must be constant by the A successor test, with that color
fixed by the preceding Y interval or the initial condition.

For the first block, the permanent walk up to its first arrival
at Y counts exactly those ticks. It first reaches X, then stays
at X or makes downward excursions there until the step up to Y.
For later blocks there are two cases.

* After Y closes with B, the block at X has color Y+1. Here X is
  the top of the walk. The block is one lifetime, including all
  excursions down from X and ending with the exit to Y when
  completed.
* After Y closes with A of color k, the walk of color k steps
  down from Y to X. The X block counts its excursion below Y
  until the next arrival at Y. Each stay or downward excursion
  at X has exactly the duration used by the insertion rule there.

These identifications preserve order even when colors recur.
For a fixed k>Y+1 each descent from Y starts just one such block
at X. The initial permanent block comes first for that color.
The projection to X cuts precisely at each B, since that is the
only upward step. For k=Y+1 those cuts are the lifetime boundaries.
A last descent or birth exactly at H needs no observed step.
Thus the lengths are exactly the empty durations inserted at Y,
including a possible final truncation. This proves the induction.

Now the first pile of each interval and every subsequent gain,
plateau and reset obey the inverse equation. Empty sites wake
exactly on the matched B transfers. The colors also agree with
the resulting row history. While Y is empty, the first occupied
site after Y stays fixed, or remains absent. At the start of
that empty block it is Y+1 after a closing B and inherited from
Y after a closing A, with permanent color initially. This verifies
the labels from right to left. Thus there are no spurious prefixes.
Conversely all tests follow from the inverse equations, including
the initial and final conventions. Since a packed input is exactly
a head discharge with x=n, the no-return check is exact.

## Cost and construction

Walk tagging uses a bounded-state scan. To group intervals on a
binary grammar, store the first and last partial interval records
and a grammar of the intervening complete records. Join across one
seam by addition and check the new piece's starting size. Lifetime
lengths use the same operation. Integers have polynomial bit size
since the lap has fewer than 4^n ticks. All other tests are local
maps, counts, slices and [exact compressed equality](local_history_words.py).

Use independent [online predictors](local-history.md) on D, P and C.
Every tick emits at least its permanent step. Binary search the
maximum common accepted horizon, bounded by the permanent offer.
Acceptance means exactly that every emitted letter up to that
horizon agrees with its own offer and the input rows have no
second root. Thus a nonterminal extension exhausts an offer or
can be followed by one literal tick correcting a failed offer.
The predictor bounds give polynomial work in n and Z. The pending
gains and spans at the endpoint allow the next literal step.
Count the terminal site's discharges modulo two for epsilon when
n>1 and set epsilon=0 at n=1.

    from carry_return_gaps import Discharges
    print(Discharges().packed(15))

The [tests](test_carry_return_gaps.py) check the frontier rule on
all Catalan rows through width eight, individual prefix edits,
multiple laps with a compressed horizon greater than 2^40 and
construction from n alone.
