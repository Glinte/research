# Removing ticks with three occupied sites

In the inverse packed trajectory of width n write L,S,U for the
support bits left of, at and right of a site. Missing neighbors
are empty. Use times 0 through p−1, starting at the packed root.
At each site use two separate words, with different clocks.

* The **event word** V omits every 111 tick. Record S, the next S
  and U. At a discharge, meaning SU=10, record two further bits.
  The gap bit says whether the preceding tick had SU=11, using
  zero at time zero. The transfer bit says whether a positive
  amount goes to the right, equivalently whether the next U is 1.
  Use zero for both extra bits outside discharges.
* The **timing word** T at discharges only records L and two
  run lengths defined below. Neither word records the pile sizes.

Write D for the largest number of distinct length-k substrings
divided by k, maximized over these separate words and all positive
k, with a minimum of one. The [counter](idle_history.py) computes
the ordinary period, terminal parity and pulse count in **poly(n,D)
bit work from n alone**. It discovers all the words and verifies
their alignment. Only V and T enter the growth hypothesis. A third
word used for the calculation is controlled by reflection.

This gives a sufficient criterion for a subexponential algorithm.
The growth of D on packed laps is open. The proof also gives
two ways to imply the criterion from earlier history words.

## A clock at discharges only

An inverse tick at an empty pile receives max(0,a−1) from the
pile a on the left. At a positive pile x the new size is 1−L+x U.
Consequently 111 leaves the central pile unchanged. Both left
and center stay occupied, so the first retained tick after a run
of 111 must be 110. A pair stays occupied for k ticks starting now
exactly when at least k+1 consecutive sites starting at its left
end are positive now. Indeed within a positive run of length at
least two, the last site empties in one tick and the earlier
sites stay positive. In particular these waits are bounded by n.

At edge i between sites i and i+1, an edge event is a tick other
than SU=11. Each 11 run ends in 10. Until that discharge the
left neighbor of site i, once positive, stays positive. Thus at
every 10 the preceding run consists of c copies of 011 and d−1
copies of 111, in that order. Use the actual observed past from
time zero, and record

    (L,c,d),     gamma = c+d−1

in a separate timing word at this discharge. If L=0 then d=1.
Duration d belongs to the discharge, covering all its immediately
preceding omitted ticks as well as that tick itself. Every other
retained letter costs one. The 011 gains are explicit event letters.

## Reflection supplies the transfer amounts

Consider a complete packed lap, first cyclically. At edge i let
q be the preceding edge event before a discharge t. Then v=X_i(q+1)
is positive, X_i(t)=v+c, and v=1 if the event q was a discharge.
Use the [reflected support rule](support-mirror.md) with

    z_i(t) = t − sum_(j<=i) X_j(t),     a = z_i(t)+1.

The reflected event at a is also 10. It is followed by exactly
v+c−1 reflected 11s. On the last c of these, the reflected left
neighbor of i is empty. Indeed on a normal 011 tick r=q+1,...,q+c
the left pair 01 emits the same pair at

    z_(i−1)(r)+1 = a+X_i(r) = a+v+(r−q−1),

using constancy of z_i through the 11 run. If v>1 then site i
was empty at q. The left edge discharged at q and emitted a
reflected 10 at a−1 followed by v copies of 11. Thus the reflected
left neighbor is positive at a and through the first v−1 reflected
11s on edge i. This remains true at a when v=1 and site i was
empty at q. If q itself was a discharge, the left neighbor of i
had to be empty at q to give v>0. Its 01 edge there gives an
empty reflected left neighbor at a.

On the packed lap the reflected time a reads the inverse trajectory
at time 1−n−a. Thus the timing letter at the partner discharge is

    ([site i empty at q], c, X_i(t)−c).                       (1)

At time zero every edge event matches itself, since z_i(0)=−n.
The discharge order therefore reverses, fixing the initial
discharge of the head and reversing the remaining ones. For that
initial discharge use (0,0,1), as no past is observed. No other
run being measured crosses time zero. This also covers the last
site with its permanently empty right exterior.

Call a discharge **fresh** if the center was empty at q.
Form a third word C with the triples

    (fresh, c, base),     base = X_i(t)−c.

For the initial discharge at the head use (0,0,n).
For a fresh discharge the base is the positive amount received
just before this run. Every other base is one except at that
initial head discharge. Equation (1) says that C is precisely T
reversed, with just the stated head exception. Thus it has a
small grammar whenever T does. Learn C separately since the
predictor cannot yet see the reflected source.

### Comparing the growth criteria

Binary concatenation grammars of subexponential size are equivalent
to subexponential substring ratios for lengths at most exponential
in n, by the [phrase bound](local-history.md). Both of the following
hypotheses imply such grammars for V and T.

* Small grammars of the full [support histories](support-mirror.md)
  (S,U,LS). Include the known root, read adjacent letters to get
  both extra bits, and count c and d on the fly. Runs are bounded
  by n, so a scan with polynomially many states suffices. Apply
  each grammar rule from each possible incoming state, returning
  an output grammar node and the outgoing state.
* Small grammars of **valued events**. Keep the same ticks as V,
  recording the current and next sizes x,y at the site, U and
  the gap bit. These give V directly. They also give C by counting
  consecutive 011 letters and retaining the previous edge event's
  support. Reverse the resulting grammar to obtain T, adjusting
  the first head discharge. Such valued events in turn have small
  grammars under the [occupancy criterion](local-history.md).
  Indeed (x,U) then has a small grammar by bounded right-support
  ambiguity, y comes from the next x and the update at positive
  sites gives L.

The converse implications are open. In particular a timing
letter and the surrounding events have different indices. No
bound on a grammar of their interleaving is needed.

## Verifying the tapes without interleaving them

Propose a horizon H. At each site select the longest event prefix
whose number r of discharges fits both T and C and for which

    number of events + sum_(first r timings) (d−1) <= H.

Use binary search with counts and sums on grammar rules. Treat the
remaining ticks at this site as 111. This convention handles a
prefix ending inside a wait. For a selected event prefix check the
following.

1. Require the initial S, continuity of the next S to the following
   event, and binary fields. At a retained positive site with U=1
   require that the center stays occupied and assign L=0. At a
   discharge set L to one minus the next S. Keep the head positive
   and the last U and last outgoing transfer zero. No wait is
   allowed at either exterior. A trailing wait requires positive
   final support.
2. On discharges in V form triples of L, the preceding 011 count
   and the supplied gap bit. Compare with (L,c,[gamma>0]) from T.
   Require 1<=d, c>=0, c+d<=n and d=1 when L=0. Thus the conceptual
   expansion inserts d−1 copies of 111 only before 110.
3. At site i, retain only the edge events SU different from 11.
   Send the triples (U,transfer bit,gap bit) to site i+1. Compare
   with the following filtered word at that neighbor. On an empty
   site record (0,next S,[preceding retained letter was 110]). On
   a positive site with L=0 record (1,0,0). Skip all other letters.
4. On T at i retain all positive gamma values. Compare them with
   the d values at site i+1 with L=1. Drop the last such d if its
   110 is the last event of the entire prefix at site i+1,
   with no following tick.
5. On discharges in V compare the fresh flag, 011 count and transfer
   bit with (fresh,c,[base+c>1]) from C. Require positive base,
   0<=c<=n−base, and the prescribed base for every nonfresh
   discharge. Require that the head has base+c=n only on its
   initial discharge to count one lap.
6. Send the strictly positive values of base+c−1 from C at i.
   Compare them with the bases at fresh discharges at i+1.
   If a fresh run at i+1 remains unfinished, reserve the last
   incoming value for it before doing the comparison.

To prove alignment, read the third test on the two conceptual
expansions. On the left each edge event with a nonzero preceding
11 run has its gap bit set, and the length of that run is gamma.
On the right all ticks omitted from its comparison are 111 or 110.
Every 110 there forces the very next tick, when present, to have
empty center. Thus each nonempty gap before a comparison letter on
the right consists of one 110 with its d−1 preceding hidden ticks.
The gap bit in the third test locates exactly these gaps. The fourth
test compares their lengths, in order. The common horizon then
forces agreement of any trailing wait on the edge.

At matched events the right support is correct. If the neighbor
is empty, the transfer bit checks exactly whether it becomes
positive. When it is positive its left support is fixed by whether
the pair is 01 or 11. Thus the matched times also match every
positive transfer to a unique birth. Births and their fresh
discharges are in the same order, with at most one birth still
pending. Hence the sixth check gives the actual amount at every
birth, provided the sizes at its sources are correct.

Induct on time from the packed root. Between edge events at a
positive site each 011 adds one and each 111 leaves the size
unchanged. Thus at a discharge the size is the correct base plus
c, and the transfers out are correct. A discharge resets the site
to 1−L and at an empty site the incoming amount gives the whole
new size. This proves correctness of the prefix. The reverse
implication follows from the same rules. To recover the endpoint,
retain the last support, unfinished gain count, length of the
trailing hidden run and pending birth flag. A positive final pile
has size one plus the unfinished gains, using the reserved base
instead of one for a pending birth and n at the initial head.

## Discovery

Use the [online predictors](local-history.md) independently for all
event, timing and transfer tapes. Search by time for the longest accepted
prefix of the proposals appended to the histories. The head offers
an upper bound since it emits on every tick. With fixed proposals,
a shorter test consumes exactly the corresponding earlier records
of a longer accepted test. Thus binary search is valid, including
when a proposed duration would place an event inside a wait already
observed. Commit the new prefixes and recover the endpoint.

A consumed offer pays for this round in the predictor bound. If
none was exhausted and the return has not been reached, take literal
steps until the first absent or wrong offered letter. Keep updating
the individual phrase searches between literal letters. At most
n ticks suffice, unless the return comes first. Indeed at the next
unverified tick each site either emits immediately or has its
next event within n ticks. If every such event and any associated
timing and transfer record were correctly offered, the next tick would have passed too.
This also covers the case of predicting an early discharge during
an actual wait. All corrections are therefore charged to the same
phrase, doubling and median-search bounds as in the synchronized
counter, with an extra polynomial factor in n.

The checks use counts, bounded-state scans, sums, filtered words and
[exact compressed equality](local_history_words.py). The last site
never waits, so the parity of its positive events gives the physical
readout. The [tests](test_idle_history.py) exercise truncated tapes,
corruptions, shifts of hidden time or transferred mass that preserve
all the support bits and both totals, reflection
through n=20, and a compressed prefix over 2^70 laps.

    from idle_history import Idle
    c = Idle()
    print(c.packed(19))
    print(c.work)

At n=19 the counter obtains period 936 and pulse count 918,
copying 428 ticks with longest jump 21. The direct sweep is
still faster at this width.

## Hiding every 11 pair

One can erase **all** SU=11 ticks, including the 011 gains.
The [edge counter](idle_edges.py) has the same polynomial bound
using the maximum substring ratio of the following four words
per site. Read each line as a separate list.

| Word | When to record | Letter |
| --- | --- | --- |
| E | SU different from 11 | S, U, transfer bit |
| F | discharge | L, c |
| K | discharge with gamma positive | L, gamma |
| B | discharge with L=1 | gamma |

The V,T criterion above implies this one. Delete 011 from V to
get E with its extra fields, count gains on V to get F, and
filter T to get K and B. The converse is open.

### Why the counter can use two more projections

For convenience keep next S and the gap bit on E. Next S is the
next E letter's S, using the root at the end. Right support just
after an event equals its U or its transfer bit. At the next E
letter this is U or the gap bit, since an intervening 11 run
ends in 10. Thus both extra fields are available from adjacent
letters. No initial right support is positive.

In place of B the counter predicts M, which pairs c with gamma
where L=1. These discharges are the last ticks of positive
episodes. The word of d on them is precisely the list of positive
gamma values from the preceding edge, with a possible final d
appended if the last tick is 110. This is the fourth check above.
On this common list of indices

    c + d = gamma + 1.

The three separate words on the two sides have small grammars
from F, the preceding K, and B respectively. By the
[additive history theorem](additive-history.md), M has a
polynomial-size grammar too. This argument only concerns the
true words. A predicted M is checked independently.

Use two more lists, with the following common notation. In each
row write a K-type letter (flag,amount) at each positive amount
and an M-type letter (c,amount) at each set flag.

| Direction | Flag | Amount | Positive bit | Incoming value at a flag |
| --- | --- | --- | --- | --- |
| Time | L | gamma | gap | d |
| Mass | fresh | size minus one | transfer | base |

The time lists are K and M. By (1) the mass lists reverse these
two lists. At the head prepend (0,n−1) to the reversed K for
n>1, since the initial discharge has no observed past. Hence the
extra lists need no further growth hypothesis.

### Checking the lists

For a trial horizon H choose the longest E prefix whose required
records are available on the other five lists and for which

    length of E + sum of the time K amounts <= H.

The record counts are available from E. Read L at each discharge
as one minus the next S. A fresh discharge is one immediately
preceded on E by an empty site. Binary search works as before.
Any remaining time at this site is an unfinished 11 run.

Check continuity of S and the right support rule used to enrich E.
Require both supports positive before an unfinished run. Use the
initial, exterior and head conditions above, including the special
first head discharge. Check the L list of F against E. Fresh
flags on F are then known too. Except at the head every first
discharge is fresh, and later fresh flags equal the preceding L.

In either direction the amount at an unflagged position is c,
with the initial head mass exception. A flagged position has
amount at least c and incoming value amount+1−c. Check the bounds
and compare the following filtered words.

1. Compare flags on the positive bits of E with the flags on K.
2. On set flags compare c from F with c from M and the positive
   bits from E with positivity of the M amounts.
3. On unset flags compare the positive bits from E with positivity
   of the known amounts from F.
4. Among positive amounts compare the flagged and unflagged
   sublists of K respectively with the positive amounts from M
   and the positive unflagged amounts computed on F.

These tests assign the two amounts and the gains consistently at
every discharge, without forming a joint list. Use the incoming
values from M and outgoing values from K in the time and mass
comparisons above, with the same treatment of the final drop and
pending birth. The first return is detected by counting head
mass amounts n−1 for n>1. Handle n=1 directly.

### Aligning the missing gains

It remains to justify the event comparison at an edge i.
Split it into two projections.

* At i send (transfer bit, gap bit) on each event with U=0.
  At i+1 compare with (next S, preceding discharge dropped the
  center on the **immediately preceding tick**) on each S=0.
  For this second bit inspect just the previous E letter. A drop
  cannot be followed by hidden ticks.
* At i send a one on every 01 and a zero on every discharge
  with gap bit set. At i+1 use F, sending c ones at each discharge
  and then one more symbol 1−L. Omit the final zero if the last
  tick is a drop. Append enough ones to match the length sent
  by i. Their number must be between zero and the trailing
  11 length at i+1. Compare the resulting words.

The appended ones determine the pending 011 gain count. At the
head all trailing ticks are gains. This also gives the endpoint
sizes and the two unfinished counts used in a literal step.

To prove sufficiency, consider the hypothetical expansions into
physical ticks as above. At the left site each interval with
U positive starts just after a transfer. It consists of a run of
01 and then a run of 11. The latter is nonempty for a completed
interval. The first test knows both its start and its end among
the U=0 ticks, since the end is just before a set gap bit. The
right support rule on E is needed here. Without it a 01 could
move across a 00 with no change to the second projection.

At the right site each positive episode likewise starts just
after a birth. There are c gains and one tick with L=0 for
each discharge except the final one, which has its c gains
followed by d ticks with L=1. Thus the second test separates
the 01 counts at exactly the ends of the completed intervals,
including intervals with zero 01s. An episode ending on the last
input tick has no observed empty successor and uses the trailing
part of this test. The first test pairs births with transfers,
the second fixes the initial 01 lengths and the time comparison
fixes all completed 11 lengths. The common horizon fixes any
last 11 length. This proves the full alignment required above.
The mass comparison and induction from the packed root now apply.

All the tests use bounded scans, counts and equality of grammar
words. Every E letter costs at most n ticks with its hidden run.
An offer of m further head events bounds any extension by
n(m+1)−1 ticks, even when it ends inside a last hidden run.
The same first-error argument therefore applies with at most
n literal steps per correction. The terminal E word erases no
ticks, so counting its discharges modulo two gives the parity.

    from idle_edges import Edges
    print(Edges().packed(13))

The [tests](test_idle_edges.py) include both reflected lists,
single-field corruptions, a 01 misplaced across a transfer and
a compressed prefix containing over 2^70 laps.

### Comparing the two criteria

The [literal audit](local_history_measure.cpp) computes the maxima
over all sites and substring lengths. The optional cap counts
nonroot rows, and this mode always includes the initial root.
The [audit tests](test_local_history_measure.py) independently form
the words and use sets of substrings through width 20.

    g++ -O3 -march=native -std=c++17 local_history_measure.cpp -o /tmp/measure
    /tmp/measure --idle 31
    /tmp/measure --idle 69

| Word | n=31 | n=69 |
| --- | ---: | ---: |
| V | 23044/22 | 204060/34 |
| T | 7980/7 | 57579/10 |
| E | 20981/25 | 168196/34 |
| F | 8953/14 | 55534/17 |
| K | 5121/6 | 39428/8 |
| B | 5946/8 | 38993/9 |

At width 69, storing the two redundant bits in E would raise the
ratio from about 4947 to 5098. The shorter definition is enough
for the growth condition. The edge counter at width 19 copies
414 of 936 ticks, including a jump of length 42. Neither these
finite ratios nor the jumps establish a bound for general n.
