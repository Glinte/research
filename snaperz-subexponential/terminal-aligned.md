# A passage counter without a width margin

Use the [table statistic](terminal-table.md#an-intrinsic-count)
\(J(1,H,n)\) with the [physical barrier rule](terminal-barrier.md).
Margin one allows **every** removal, since at least two cells stay
in the mark. Allow any integer \(1\le H\le 4^n\) in the definition.
The packed period and terminal visits can be found deterministically
in

\[
                 \operatorname{poly}(n)(1+H)(1+J(1,H,n))
                 \quad\text{bit operations}.                    \tag{1}
\]

In particular there is no cost exponential in the number of width
reductions. This leaves the growth of J on the packed lap open.

[Implementation](terminal_aligned.py) · [Tests](test_terminal_aligned.py)

    from terminal_aligned import Aligned
    table = Aligned(leaf=1)
    print(table.packed(31))
    # Result(period=115318, visits=45826, epsilon=0, pulses=115288)

## What goes into J

For clarity, fix a contiguous site range and a need L with
\(H<L\le4^{n+1}\). Take disjoint intervals of \(\lfloor L/2\rfloor\)
ticks in one ordinary packed lap, without wrapping. On each, the
range starts at a forward mark and evolves independently. Run the
starting range in isolation to the first mark at or beyond L ticks.
Record its starting vertex after maximum left and right removal for
that passage. J is the largest possible number of distinct records
for one such choice of range, L and family.

Increasing the margin can only increase this upper bound. Indeed
from the partially shortened start and L, replay and shorten again
without caps. The last missed left site is unchanged in absolute
coordinates if it remains. The earlier right cuts retain their
occupancy bits. A candidate with no remaining mass after it gives
the same row as the earlier shortening. Thus the uncapped start is
determined by the capped one.

## A certificate for a stopped test

As in the [passage theorem](terminal-passage.md), use the forward
marks \(x(v)\), the top and lower copies and the function
\(f(v)=|z|+a+1\). Retain first positive times on **outputs** at
each site, writing zero for no such observation. A complete passage
retains these times through its full duration, both marks, duration
and terminal visit count. This gives the barrier mask. Concatenation
keeps the first nonzero time at each site, shifting times from the
second part. Shortening restricts the times to retained sites and
fills newly inserted zeros with zero times.

An insertion on the left needs a terminal test on the inserted
Catalan prefix X. Here is how to reuse a test that failed early.
Start at a top mark of width w. Let h be the first positive terminal
output time and let T be the end time of its containing turn, at
mark u. Store just

* h and \(D=T+f(u)\),
* the first positive times of sites \(j=1,\ldots,w\), each
  observed through \(D-j\).

Call this a stopped certificate. It satisfies

\[
            D-h=w-\ell(u)+m(u)\ \ge\ w-1,                      \tag{2}
\]

where m is code length and \(\ell\) the lower bit. Indeed the
first visit of this turn in forward time is the last in the
[inverse interval](terminal-section.md#time-between-marks). Its
offset back from u is \(2m(u)+1-a(u)\), both at a quick top
visit and at the lower end of a copy change. Add \(f(u)\).

A preceding complete passage without visits can be joined directly
to the certificate. Add its length to both clocks and combine the
first times as before. Equation (2) ensures no site requires
truncation inside that preceding passage.

At this stop there is no right removal. The start is on top and
a right barrier would keep the terminal empty. Remove the largest
balanced prefix length q of the starting z whose time is zero in
the certificate. This is exactly the left rule to the mark at T.
Delete those times and subtract q from D, leaving h unchanged.

Conversely to insert X of width q, its terminal must stay empty
through D. Increase D by q and prepend the first times on X
through \(D+q-j\) using the old D. The remaining times stay the
same by independence through D. This works even if the probe of
X itself stopped at a first hit \(h_X>D\). Its certificate reaches
at least \(h_X+q-1\ge D+q\) before the site-specific subtraction,
exactly enough to do the insertion. An arbitrary unmarked initial
piece of a probe can be joined by the same time shift. If the hit
precedes the first mark, compute directly with \(D_X=h_X+q-1\).

## One right endpoint for every smaller power

A block in a dyadic clock interval \([a,b)\) starts at a mark at
time t and has need \(L=b-t>0\). Its three modes are

* ordinary, to the first mark at or past b,
* terminal, starting on top, returning a stopped certificate if
  the first hit is at most L and the ordinary answer otherwise,
* packed, reporting an earlier return to the packed mark as well.

The packed request starts at the root on \([0,4^n)\). Width one
is immediate. As in the original table no proper lift can hide a
root visit. Its nonempty left prefix or positive right mass remains
at every mark. Earlier completed entries at the original width
cannot contain a root return either.

For \(L\le H\) scan turns directly. Also answer every terminal
test with a hit in the first H ticks directly by checking first
through that cutoff. A direct stop can scan to the end of the hit
turn and at most w further ticks. Otherwise try stored shortened
starts with this need, enumerating all candidate removals. Check a
right cut against the stored mask **before** its powers. Test left
silence before any right powers as well. In terminal mode use the
stopped table or a complete entry with no visits through L. A
first visit in a complete entry's final overrun is allowed.

On a miss bisect at the last dyadic midpoint after t, omitting
left halves already passed. Combine the two children, omitting
the second in case of an overrun past b or a stop. If a watched
first child had its first hit only in its overrun but by b, its
last turn contains that hit, so form a stopped certificate there.
Store the shortened result and original need L in the appropriate
table, except on a packed return.

All smaller powers for an attempted reuse have the **same**
target b for their recursive part. They start at t. Advance a
smaller Catalan word literally to its first mark or to b. In a
terminal test require at least one tick before using a mark and
stop on any hit, so the first used mark is on top. A mark occurs
within \(3w\) ticks at width \(w\ge2\). Use one block from there
to b. If complete, undo its overrun by inverse sweeps and drop
times later than b. This gives the exact state and times to b.
Width one uses its constant row.

* For a complete lift the needed duration T satisfies
  \(L\le T\le L+3w\). Finish the smaller powers literally to T
  and check left silence for the additional \(f(u)\) ticks.
  Any early stopped probe rejects. Right powers act on the
  independent Catalan factors of the inserted parked word.
* For a stopped lift test silence through D even if \(D<L\).
  An earlier stopped probe suffices by (2). From a complete
  probe use the recorded times and, if necessary, extend to
  \(D+q\) by \(O(n)\) literal ticks. No state at an early
  stopping time has to be reconstructed.

## Why the times still belong to one lap

Consider the physical site range of each request in the periodically
continued packed orbit. Each starts at the actual subrow. Through
the absolute target b the following guarantees hold.

1. The left edge is closed, meaning its incoming gate does nothing
   to this range.
2. In ordinary mode the range evolves independently. In terminal
   mode it does so up to but excluding its first hit if earlier.

The full packed range has both properties. They pass to same-width
children since later children start only after completed passages
without an intervening stop. For a terminal probe of a prefix,
the left edge is inherited all the way through b. Until its own
first hit the outgoing gate of the prefix is idle. Thus even a
**failed** attempt agrees with the actual orbit until its own hit,
including when it probes beyond the enclosing terminal stop. The
argument does not need the enclosing right boundary to remain
closed after that stop.

A right power is made only after the other tests of a complete
lift pass. In a terminal request that lift has no visit through b.
The [right barrier](terminal-barrier.md#cut-the-physical-row) and
then the parked separators are silent on outputs through b,
giving both properties on each smaller factor. A complete lift in
packed mode excludes a packed return through b.

All ordinary requests on proper ranges end by the first packed
return. They originate in a right power of a successful lift.
For terminal tests directly under a packed request, a proper
balanced prefix cannot stay isolated through a packed return,
since its mass would then be n. The same applies to further
prefixes. If a right power is made on this branch the enclosing
terminal test already succeeds through b. Consequently all
required independent intervals lie within one lap.

## Charging the discoveries

Use an extra temporary memo table for calls with the same dyadic
endpoint, keyed by unshortened start, need and mode. Keep it
through all smaller powers including failures. Give each child
of a time bisection a fresh such table. Within one group the
start offsets increase by at most \(3n\) per width reduction,
hence by \(O(n^2)\) altogether. Each range and start time gives
just one mark by the projection above. There are polynomially
many requests in a group, including those answered literally.
In particular the number of nested trials does not multiply
the cost at every width.

There is one initial group and at most two new groups per
bisection. Every bisection except on the single packed stop
chain discovers a complete or stopped key. Had the key been
present at the start its lift would have passed. Pending
duplications cost only the recursion depth \(O(n)\), since a
step either halves a dyadic span or lowers the width. The
offset from the containing dyadic start is \(O(n^2)\) even
across groups. Left children inherit an offset or reduce it
when skipping an empty half. Right children start within
\(3n\) of their left edge.

Fix range, dyadic span and offset. These fix L, and different
starts lie on a grid spaced by the span. For complete discoveries
the independent intervals through \(\lfloor L/2\rfloor\) give
at most J keys. For a stopped discovery with \(H<h\le L\), take
the least power of two B at least h. Then

\[
       H<B\le\text{span},\qquad \lfloor B/2\rfloor\le h-1 .
\]

Group by B as well. These shorter independent intervals are
disjoint and meet the definition of J at need B. That description
determines the stopped key. The isolated passage to the first
mark at or past B includes the first hit, so has no right
removal. Its left removal works also through the earlier
hit turn. Replay the shortened row to that turn, then remove
any further allowed prefix. This gives exactly the canonical
stopped start by the same nested left tests. Only the number
of possible descriptions is needed in this argument.

There are polynomially many choices of the fixed parameters.
Each group costs \(\operatorname{poly}(n)(1+H)\) outside its
time children. Times have \(O(n)\) bits. A bit trie gives
deterministic polynomial lookup cost for each table. This proves
(1). The reference uses dictionaries and recursion, so very
large examples may need an explicit stack.

## Checks

Run `python3 -m unittest test_terminal_aligned`. The tests compare
shortenings, first-hit vectors, arbitrary powers through width
seven, both block modes at every mark through width eight and
packed counts through width 26. They include powers exceeding
\(2^{103}\). With H equal to one, width 31 uses 25,966 complete
and 562 stopped keys. It reuses 608 stopped entries with a
nonempty insertion. These aggregate counts pool all needs and ranges.
