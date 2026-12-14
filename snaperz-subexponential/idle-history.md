# Removing ticks with three occupied sites

In the inverse packed trajectory of width n write L,S,U for the
support bits left of, at and right of a site. Missing neighbors
are empty. Use times 0 through p−1, starting at the packed root.
Keep **one event word at each site**, omitting every 111 tick.
For a retained tick record the following data.

* The current and next occupancies x,y at the site.
* The bit U.
* At a discharge, meaning SU=10, a bit saying whether the preceding
  tick had SU=11. Use zero outside discharges and at time zero.

Write D for the largest number of distinct length-k substrings
divided by k, maximized over these separate words and all positive
k, with a minimum of one. The [counter](idle_history.py) computes
the ordinary period, terminal parity and pulse count in **poly(n,D)
bit work from n alone**. It discovers all the words and verifies
their alignment. Only the event words above enter the growth
hypothesis. A second word used for the calculation is controlled by
a reflection argument.

A subexponential bound on the [occupancy grammars](local-history.md)
implies one on these event grammars. Indeed the full histories
(x,U) then have small grammars by the bounded right-support ambiguity.
The next x gives y, and at a positive site

    y = 1-L+x U.

Thus the code uses just neighboring letters of the full history
and deletion. For the last y use the known root. The converse and
the growth bound on packed laps are open.

## A clock at discharges only

An inverse tick at an empty pile receives max(0,a−1) from the
pile a on the left. At a positive pile use the equation above.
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

## Reflection determines the whole timing word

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

Equation (1) is a finite scan on a site's event word, followed
by reversal. Count the consecutive 011 letters and retain the
previous edge event's own support. This takes O(n) states.
For each grammar rule and each possible starting state compute
the ending state and the emitted subword. Reversing the grammar
just reverses each concatenation. Hence small event grammars give
small timing grammars, even though a predictor working forward
cannot yet see the reflected source. The counter learns the two
words separately.

## Verifying the two tapes without interleaving them

Propose a horizon H. At each site select the longest event prefix
whose number r of discharges fits the timing tape and for which

    number of events + sum_(first r timings) (d−1) <= H.

Use binary search with counts and sums on grammar rules. Treat the
remaining ticks at this site as 111. This convention handles a
prefix ending inside a wait. For a selected event prefix check the
following.

1. Require the initial x, continuity of y to the next x, and local
   bounds. At a retained positive site with U=1 require y=x+1,
   hence L=0. At a discharge require y in {0,1}, so L=1−y.
   Keep the head positive, the last site binary and its U zero.
   No wait is allowed at either exterior. A trailing wait requires
   positive final occupancy. Exclude a second head-n input to count
   a single lap.
2. On discharges in the event word form triples of L, the preceding
   011 count and the supplied gap bit. Compare with (L,c,[gamma>0])
   on the timing word. Require 1<=d, c>=0, c+d<=n and d=1 when
   L=0. Thus the conceptual expansion inserts d−1 copies of 111
   only before 110, with occupancy preserved through them.
3. At site i, retain only the edge events SU different from 11.
   Send the triples (U,max(x−1,0),gap bit) to site i+1. Compare
   with the following filtered word at that neighbor. On an empty
   site record (0,y,[preceding retained letter was 110]). On a
   positive site with L=0 record (1,0,0). Skip all other letters.
4. On the timing tape at i retain all positive gamma values. Compare
   them with the d values at site i+1 with L=1. Drop the last such d
   if its 110 is the last event of the entire prefix at site i+1,
   with no following tick.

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
is empty the test checks exactly its incoming amount, including
the case that both zero and one on the left would send nothing.
When it is positive its left support is fixed by whether the
pair is 01 or 11. Thus all supports and all local updates hold
at the same physical times. Induction from the packed root proves
the entire prefix correct. The reverse implication follows from
the local rules. The endpoint stores each last y (or initial x),
the unfinished 011 count and the trailing hidden length.

## Discovery

Use the [online predictors](local-history.md) independently for all
event and timing tapes. Search by time for the longest accepted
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
timing were correctly offered, the next tick would have passed too.
This also covers the case of predicting an early discharge during
an actual wait. All corrections are therefore charged to the same
phrase, doubling and median-search bounds as in the synchronized
counter, with an extra polynomial factor in n.

The checks use counts, bounded-state scans, sums, filtered words and
[exact compressed equality](local_history_words.py). The last site
never waits, so the parity of its positive events gives the physical
readout. The [tests](test_idle_history.py) exercise truncated tapes,
corruptions, a shift of hidden time between two drops, reflection
through n=20, and a compressed prefix over 2^70 laps.

    from idle_history import Idle
    c = Idle()
    print(c.packed(19))
    print(c.work)

At n=19 the counter obtains period 936 and pulse count 918,
copying 445 ticks with longest jump 39. This is a construction
check, not a practical speedup over the direct sweep.
