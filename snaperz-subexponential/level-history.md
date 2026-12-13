# Counting with independent clocks at every pile height

A site need only record its height-b events when it has at least b
particles. It can discard **all timing information between those events**.
The [counter](level_history.py) starts from n, finds these separate
histories and returns the ordinary period, midpoint bit and pulse count.

As in [individual site histories](local-history.md), use the inverse
lap from the packed root R, at times 1 through p−1. Use root values at
times 0 and p. Write x_i for the current pile and s_i for its positive
indicator, with zero support outside the row. At each site i form the
following words, in chronological order.

* C(i,0) records (s_i, s_(i+1)) at every tick.
* C(i,b) for 1 <= b <= n records four bits **only when x_i >= b**.
  They are H = [x_i > b], L = s_(i−1), U = s_(i+1), and B indicating
  that the site was empty on the previous physical tick.

There are 2n letters per tick across all these words since the piles
sum to n. Write

    E = max(1, max_{i,b,k} d(i,b,k) / k),

where i ranges over the sites, b over 0 through n, k is positive and
d counts distinct
length-k substrings of C(i,b), without wrapping.

**Theorem.** The deterministic bit cost of counting and constructing
all the clocks from n is polynomial in n and E. Equivalently, a
uniform exp(o(n)) upper bound on the size of separate binary
concatenation grammars for these words suffices for subexponential
counting. No clock or grammar is given as input.

The corresponding bound on [ordinary site words](local-history.md)
implies the new hypothesis. Indeed, the [four-variant construction](local-history-measure.md)
adds the right support to an occupancy grammar. At a positive site,
with y the occupancy one tick later,

    y = x_i U + 1 − L.                                      (1)

Hence the current pair and neighboring letters of the **same** word
give the flags, including B. Apply this local map at each grammar rule,
using at most the two triples straddling its seam for the new interior
letters. Supply the root at the ends. Erase letters below the threshold.
The resulting grammars have size linear in the original grammar per
clock. The converse on packed laps is open. An attempt to insert the
omitted ticks directly would have to merge independently compressed
words of potentially very different lengths.

## Verifying proposed prefixes

Suppose we know the row immediately before a block. Compute the first
row and its records by one literal inverse tick. Each clock offers a
different word, possibly empty. We want to know whether the offers
agree with the true records for the next T ticks. Unused suffixes are
allowed.

Take T letters of each base clock C(i,0). At each successive height
take as many letters as the preceding clock has high bits, using s_i
for the base high bit. Reject shortages or a high bit above level n.
This assigns a formal time to each retained record. It also recovers
the last row by testing whether the last tick survives each filter.
One can remove an endpoint tick from any word by removing just its
endpoint record if present.

Compare the first tick with the known records. The remaining tests use
only projections of individual words. A projection scans either letters
or consecutive pairs and emits at most one symbol per input position.

### Align supports and flags

1. Check that adjacent base clocks agree on their shared bit. The
   rightmost outside support is zero.
2. In C(i,1) check U against the right bit of C(i,0) at positive i
   ticks. Check L against the left bit of C(i−1,0) at its right-positive
   ticks, or zero at the head. For all but the first physical tick,
   consecutive letters of C(i,0) give B on the second tick when positive.
3. Filter each positive clock by H and compare its remaining L,U,B
   triples with the triples of the next clock.

These tests assign candidate piles and consistent support tags everywhere.
They require no explicit enumeration of the assigned times.

### Check the support update

Restrict input times to the first T−1 ticks. When i is positive its
next support must be U or (not L), by (1). Compare these bits on the
positive clock with the next supports at positive inputs on the base.

When i is empty it receives max(0, x_(i−1)−1). Two adjacent zeros must
therefore leave the right site empty. For a positive site followed by
a zero, compare its level-one H with the next right support. Both sides
can select exactly these events using their own letters. The head begins
positive and stays positive. The test against a virtual terminal zero
also checks the terminal bound.

### Match transfers in order

Call a change from empty to positive a birth. At every b >= 1 equate
two bit words.

* From C(i−1,b+1) before the final tick, select U=0 and emit H.
* From C(i,b) after the first tick, select B=1 and emit H.

Use empty words for missing sources. These two filters select matching
events, offset by one physical tick. At b=1 this follows from the
support update. Suppose it holds at b. Equality of H selects the
same events at b+1, in the same order, proving the claim by induction.
Thus a birth always has exactly the size of the outgoing pile minus
one. There is no need to identify the times of the events individually.

### Check all other height changes

At a nonbirth record after the first physical tick use just the
preceding record **at this height**. The required high bit is

    H_new = U_old and (H_old or not L_old).                  (2)

Use zero if there is no preceding record. To prove necessity, a record
with U=1 retains at least b particles on the next tick, so that tick
gives the very next record, with (2) by (1). When U=0 the pile drops
to at most one. A subsequent nonbirth first attaining b reaches b
exactly, because a positive pile grows by at most one per tick.

For sufficiency induct on physical time. Births and supports are
already exact. At a positive input having U=1, apply (2) through
the old pile's height m. All lower levels persist. At level m the
next high bit equals 1−L. If the pile gains a level, its first new
level m+1 has high bit zero. Indeed any earlier last record there
must have U=0, since U=1 would have kept that level on the immediately
following tick by the induction hypothesis. For U=0 a positive output
has high bit zero at level one. These cases prove (1) at every site.
The tests therefore accept exactly the correct prefixes.

## Finding the records

Use the [online predictor](local-history.md#3-finding-the-sources-without-the-words-in-advance)
on every clock independently. A clock with no usable source offers
zero letters. First check the next actual records directly. If they
match, binary search the longest accepted duration, bounded by the
shortest base offer. Acceptance is monotone by the verification proof.
Copy the consumed prefix of each clock and recover the last row.

If any positive-length offer ran out, begin another round. Otherwise
the next tick needs a new letter or contradicts a prediction. Compute
it literally and append only its actual records. This also handles a
failed first tick. At a literal return to R stop without appending it.
A successful copy cannot hide R because level n of the head never
has a past record. The base length plus one gives p. The parity of
the terminal level-one length gives epsilon, also zero at width one.

Each round that continues uses a new phrase, completes a doubling
stage or removes at least half the eligible sources from a window
on some clock. In particular a missing offer matters only when that
clock must actually contribute a letter. The [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
gives O(E log²(p+1)) phrases per clock. With n(n+1) clocks and
log(p+1)=O(n) the total number of rounds is polynomial in n and E.

Each test uses slices, counts and exact equality of compressed words.
For a projection on consecutive pairs combine the two child images
with a single seam output. Memoize images by rule and projection.
In the implementation these are all maps on the original histories
and slices, with no iterative filtering of one projected grammar
into another. Thus each source rule contributes only polynomially
many auxiliary rules in n, including the cost of balanced joins.
The [exact comparison algorithm](local-history.md#5-compressed-operations-and-total-work)
and O(log(p+1)) tests per round give the claimed bit bound. Conversely
a grammar of size g for a word bounds its substring ratio by g,
by counting occupied seams.

## Splitting empty and occupied intervals

The [split counter](level_history_split.py) drops every base word
C(i,0). Keep the positive clocks unchanged and add two words at i
read **only when site i is empty**. Use primes for the next tick.

    left word       (s_i', s_(i−1), s_(i−1)')
    right word      (s_i', s_(i+1))

These are separate histories. In particular neither word specifies
how many positive ticks intervene. Let E' be the maximum substring
ratio, with floor one, over these and the positive words. Counting
takes deterministic poly(n,E') bit work including construction.
Small grammars for the original clocks suffice here too. Each new
word is a projection on consecutive letters of one neighboring base
word, including the final root for the one-tick lookahead. Going
back would entail interleaving independently compressed runs.

### Reading a proposed duration

At each site use two lists, one for each current support bit. The
positive list is C(i,1). Its next support bit is U or (not L).
At zero read the two empty lists in parallel, checking agreement
on their next support bits by word equality. Starting from the
known first bit, successive reads therefore alternate between
positive and empty runs of determined lengths.

To find how many records occur in T ticks, binary search the number
of complete runs ending **strictly before** tick T. For r runs,
the starting list supplies ceil(r/2) ends, the other floor(r/2).
Select those ends in the compressed words by descending the grammar
with counts of end flags. Missing ends fail the test. Otherwise
compare the sum of the two prefix lengths with T. Consume the
remaining ticks from one list, rejecting shortages. This determines
the final support as well. Use the high bits to read higher levels
as before.

### Checking the two lists

Each list reports each neighbor at the present and next time. At
zero these are just the two empty lists since the right support
persists. At a positive site staying positive, the next record
on its list is the next physical tick. If it empties, L=1 and U=0.
The next left support is one because the left site has a positive
right neighbor. The next right support is H. On any positive
tick with U=0 check this last rule, including when the site stays
positive. The final row determines the lookahead of the last
empty records by one literal inverse step.

First check continuity of each neighbor bit within a site. For
each transition a to b compare the following two projections.

* From list a before the final tick, select records going to b
  and emit the next neighbor bit.
* From list b after the first tick, select records coming from a
  and emit the present neighbor bit.

The preceding support just before a record equals the **next**
support of the preceding record on that same list. Indeed either
the records are consecutive ticks or the opposite list supplies
all intervening ticks. The first record on a list first used
after tick one comes from the opposite list. This also checks the
birth tags. Since each comparison selects the same transitions
in the same order, all the asserted next neighbor bits refer to
the right ticks.

Now for each edge i,i+1 and each current pair a,b compare two
more projections through tick T−1. At i use list a when it sees b.
At i+1 use list b when it sees a. Both emit the two predicted
next support bits in physical site order. Require equality.
The projections agree on their first event since the starting
row is known. Inductively, if the present bits agree at both
ends of every edge, both ends are reading the same occurrence
number of a,b. They agree on the next bits as well. Check the
two fixed outside supports separately.

This proves synchronization without ever constructing a joint
word. A positive site has the required update by its formula.
An empty site must receive exactly the support predicted by
its left neighbor, or zero when that neighbor is empty. The
height and transfer checks above now apply unchanged. Hence the
test accepts exactly the correct prefixes. It uses a fixed
number of layers of projections, selections and comparisons per
site. The head's level-one offer bounds the horizon since the
head is always positive. The same online search and phrase
charges prove the claim for E'.

## Checks and measurements

    from level_history import Levels
    from level_history_split import SplitLevels
    counter = Levels()
    print(counter.packed(21))
    print(counter.work)
    print(SplitLevels().packed(21))

    python3 -m unittest test_level_history test_local_history_measure
    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/snaperz-level
    /tmp/snaperz-level --levels 69
    /tmp/snaperz-level --split 69

The [verifier tests](test_level_history.py) include every Catalan
starting row through width seven, corruptions of individual bits,
independent changes of source offsets and 2^75 copies of a width-seven
lap. The latter case detects a missing record on the final tick.
Complete counters agreed with scalar periods and midpoint bits through
width 24. At width 21 the implementation copied 1076 ticks over 1208
rounds, with longest copy 25. Direct simulation is still faster at
these sizes.

The [literal measurement](local_history_measure.cpp) also accepts a
row cap and optional site as in the [occupancy measurements](local-history-measure.md).
It compacts each column to its surviving ticks after each height.
The total text length across heights and sites on a prefix of t
ticks is exactly 2nt. The table gives full laps. The level-one
column takes its own maximum over sites.

| n | Site attaining E | Height | E | Level-one maximum |
|---:|---:|---:|---:|---:|
| 21 | 11 | 0 | 356/16 | 257/13 |
| 28 | 18 | 1 | 537/15 | 537/15 |
| 31 | 23 | 0 | 29340/22 | 17134/13 |
| 35 | 23 | 0 | 56622/24 | 30970/14 |
| 40 | 26 | 0 | 5865/22 | 3188/15 |
| 50 | 27 | 0 | 136840/34 | 76405/23 |
| 69 | 27 | 0 | 275474/36 | 160905/25 |
| 72 | 28 | 0 | 1490979/43 | 883087/30 |
| 74 | 28 | 0 | 3740316/47 | 2227918/33 |
| 78 | 28 | 0 | 6042063/49 | 3655996/35 |

The support pairs often have the largest ratio here. These finite
observations give no asymptotic upper bound.

With `--split` the two empty lists use indices −1 and 0. The
level-one maximum above attains E' on each measured lap through
n=72 in the table. At n=69 the two empty-list maxima are about
4203 and 3744, both below the level-one value 6436.2. At n=21
the split counter copied 1066 ticks over 1226 rounds. Both
discovery methods and both verifiers share the same tests.
