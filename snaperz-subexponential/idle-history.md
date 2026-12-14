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
