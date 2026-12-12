# Sharp initial deletion runs from shallow words

A successful tick applies the ordinary sweep and drops a final one.
Write G for this eroder including the unsuccessful ticks.
The run length counts successes from tick one, stopping before
the first miss or at extinction.

**Theorem.** Over all finite Catalan words whose prefix heights
are at most one, the largest initial run has length **19**. For
concatenations of the even shallow primes

    P_l = (2) || O_(2l-2) || (0)

the largest length is **12**. For all-one words O_n it is **3**.
There is no bound on width in these statements.

The following localized versions apply to longer arbitrary words.
Use the height w_i = i minus the mass in the final i cells.

| Conditions from i=1 through L | L | Run at most |
| --- | ---: | ---: |
| w_i=0 | 8 | 3 |
| w_i<=1 | 17 | 19 |
| w_i<=1, with equality at odd i | 28 | 12 |

These tests also work for [driven queues](queue-cycles.md) on any
input bits when the initial queue has at least L plus the tested
run bound plus one cells. In particular at **any positive saturated
level** of the singleton cycle tree, the next 13 bits at every
queue cut contain a miss. The [pairing rule](clock-lift-doublings.md)
makes this at least two misses in the next 14 ticks. This includes
any number of further splits and doublings. Indeed the starting tile
consists of the even shallow primes. To supply the stated length
use enough preceding copies of that tile. The lifts give consistent
drives through all those copies, including through empty queues.

## Open columns

If x has t initial successes, write v=G^t(x). Then x=B^t(v) with
B(z)=I(z||1). We can make v as wide as needed for the L final cuts.
Prepend the packed root of width t+2 to x. It has no deletions
for t ticks, so the final word G^t(x) is preceded by its eroded
prefix, by [prefix coupling](erasure-front-counterexample.md).
The first L reverse heights of the new starting word are unchanged.
In particular this works even when the L-th cut was the left exterior
of x. On a driven queue an arrival appends a singleton to the
**left** of the current queue before the sweep. If the queue always
has width at least L, removing that extra singleton after reversing
a success preserves all observed heights. At width exactly L the
left exterior height of the old queue is zero, also usable in the
local formula below.

Thus the heights at all L cuts and at the right exterior zero must
be obtainable by t iterations of the [triangular rule T](height-queue.md).
In applying that rule to B, the old left exterior zero can be included
at i equal to the old width. For example prepend a singleton before B.
The additional left cell does not affect the last old-width cells of
the result by the inverse flux rule, and it makes that zero interior.

At level i-1 write b for its t+1 heights in chronological order of T.
At level i the column a starts at any integer in [0,b_0+1]. The
rest is forced by the open version of the [column lift](height-rows.md).

    a_(s+1) = min(a_s,b_s)          if b_(s+1)<b_s,
              b_s+1-[a_s=b_s+1]     otherwise.

Indeed b decreases exactly on the first branch of T for the next
coordinate. Keep each such column for which a_t meets the specified
constraint at i. Start with the all-zero column at i=0 and merge
equal columns after every lift. This loses no possible continuations.

## Finite certificates

The [set recursion](height_runs.py) gives the following triples for
the three table rows, in the order (t, maximum set size, first
empty level).

    ( 4,     2,  8)
    (20, 11625, 17)
    (13,  3034, 28)

For the second row shorter words are already too short for 20
successes. For the other rows test O_n for n<8 and all 8192
concatenations of P_l of width below 28 including empty.
The respective maxima are 3 and 12.

The following witnesses achieve the three bounds.

* O_11.
* Use a prime of width r for each successive number in
  3,4,5,1,3,1,1,2,2,1,1,1,1,4,2,2,4. A prime of width one is a
  singleton. At r>=2 use (2) || O_(r-2) || (0).
* P_2 three times, P_1 three times, then P_2.

Run `python -m unittest test_height_runs` for the whole certificate,
including the counts at all intermediate levels and a comparison
against T through width eight. Bounding a run at these particular
starting configurations leaves open the frequency of successes
farther from saturation.
