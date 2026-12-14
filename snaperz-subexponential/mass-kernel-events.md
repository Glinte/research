# Checking only the active rank gates

The [verifier](mass_kernel_events.py) reads separate lists of **active**
events at each rank cut. They can omit all the intervening inactive
ticks and their durations. Each event names the nearest active cut on
the left and on the right, and the two names can even be stored in
different words. The check uses projections of compressed words.

Let Y be the maximum of one and d/k over all the individual words
below for the first p-1 sweeps, where d is the number of different
length-k substrings. Then the packed period, midpoint bit and pulse
count are computable from n alone in **poly(n,Y) bit operations**.
The [rank endpoint bound](rank-merge.md) implies this criterion.
The growth of Y is open.

A [position variant](mass-kernel-positions.md) also separates the
active records by site and crossed edge.

    from mass_kernel_events import EventHistories
    table = EventHistories()
    print(table.packed(19))
    print(table.work)

## The records

Use the [ordinary rank sweep](rank-cover.md) from the packed root,
with particles numbered from one, positions from zero and n>=2.
Cut i between ranks i and i+1 is active on tick t if its **output**
gap is at most one. Cut 1 is always active. Each active cut reports
the motion of particle i+1 on that tick.

* U moves one site left and leaves gap zero.
* D moves one site right and leaves gap one.
* J stays with gap zero, blocked by the following particle.

An inactive cut leaves its particle stationary with gap at least two.
At each active event at cut i write three letters

    p,      (q, resume),      (motion, p=i-1, q=i+1, resume)

in separate words at this cut. Here p and q are the nearest active
cuts strictly to the left and right on the current tick. Use 0 and n
as sentinels. The resume bit says the same cut was inactive on the
preceding tick, treating all cuts as active at time zero. Every cut
is also active on tick one, with motion D at n-1 and J elsewhere.
Write h -> j when q at h is j and p at j is h on a tick.

**Verifier theorem.** Given the words as concatenation grammars
and a positive time M, one can reject a shortage or certify their
exact prefixes through M in polynomial work in n, the grammar sizes
and log(M+1). The test recovers the endpoint and can also require
no positive return through M. No global sequence of active sets
is an input to the verifier.

To find the prefix lengths, use M events at cut 1. In increasing
order of cuts h, route one count to each destination q<n per
consumed right letter. When a cut is reached its count is final.
Take just these prefixes and compare the adjacency bits to their
projections from the two neighbor words. Require agreement of the
two resume fields. Reject invalid neighbors and check the specified
first tick. Use all preceding and following letters below on the
same cut's clock.

## Reconstructing the active ticks

An activity bit at cut i>1 can change **only when cut i-1 is
currently active**. Otherwise particle i stays, so a gap of at least
two remains large and the other gaps stay in the set {0,1}.
Thus, between consecutive events at h, cut h+1 keeps the activity
indicated by q=h+1. If h+1 is inactive, the same statement applies
to h+2, and so forth through the next active cut.

The following checks make this reconstruction exact.

1. Match the h -> j events in order, for each h<j<n, by filtering
   the right word at h on q=j and the left word at j on p=h.
   At adjacent j=h+1, the resume bit at j must equal the condition
   that the preceding q at h exceeded j. At every other event at j
   the bit is zero. Use q=h+1 initially.
2. Mark an event with a following gap when the **next** letter has
   resume set. Mark the final event if the cut is inactive at M.
   For cut 1 this cannot happen. For i>1 the final activity is read
   from the last q at i-1. Compare two lists for each h<n-1.
   When q at h first changes from h+1 to a larger value, list that
   new value. At h+1 list the q on each event with a following gap.
   Require equality, and require q at h to stay constant throughout
   consecutive skips of h+1. Indeed, when h+1 becomes inactive, the
   old nearest active cut to its right remains active and all skipped
   cuts remain inactive.
3. Consecutive p's at j can drop by at most one. If the preceding
   neighbor h goes inactive, h-1 must now be active. A resumption
   at j has p=j-1. On each matched h -> j event the following-gap
   mark at h must equal the test that the next p at j is h-1.
   A missing next letter gives false. When h goes inactive, all
   intervening cuts stay inactive and j stays active, giving this
   predecessor on the very next tick.
4. On a matched h -> j with h+1<j compare the bits

       preceding q at h equals h+1,
       preceding p at j equals h+1.

   This event has h+1 inactive, and cuts h+2 through j-1 were
   already inactive on the preceding tick since their predecessors
   are inactive now. Cut j was already active. The bits both say
   that h+1 was still active on that tick.

### Why the projected matches have the right order

Induct in increasing j. Assume the chronological event lists at all
smaller cuts have been verified. In particular every resume bit and
every following-gap mark there has its true meaning. Define activity
at j by the last q at j-1, including a current event if present.
The adjacent comparison certifies the resume bits on the direct
j-1 -> j events.

At any tick take the highest active h below j. The q at this event
really determines whether j is active. Indeed whenever h+1 is
inactive, check 2 identifies the current q at h with the last q at
h+1. The switch is matched at the start of exactly this gap and q
remains unchanged while the gap lasts. Continue across any further
inactive cuts below j. Thus the q=j projection of each lower tape
lists exactly the chronological events with predecessor h at j.
It remains to show that the proposed p word interleaves them in the
correct order.

For r descending from j-1 to 1, keep only p>=r. At j-1 there is
just the direct projection. Suppose this filtered word is already
correct. We must insert the entries r-1 when r>=2.

* Each nonempty string of omitted entries begins immediately after
  p=r and starts with p=r-1, by the drop bound and the first tick.
  Exactly which r events get these strings is fixed by check 3,
  since their order on the lower tape is known.
* In the projection of just the r-1 entries, the first one in each
  such string has preceding p equal to r. No other r-1 entry in the
  string does. Check 4 therefore fixes the number of r-1 entries
  in each string by matching their first markers, in order, to
  the lower tape.

Both statements hold for the actual interleaving by the activity
rule. Inserting that many r-1 entries gives exactly the next filtered
word. This proves chronology at j including a final unfinished gap.
The proofs of both bits in check 4 and of the drop bound use only
the already constructed activity sequence, so the argument does
not assume any future neighbors to the right of j.

## Checking the physical motions

Write h=j-1 for the immediate predecessor of j. On a simultaneous
active event, the old gap at j is known from its own tape. It is
large on resume, one after D, and zero otherwise. The checks on the
two motions are

| Old gap at j | Motion at h | Motion at j |
|---|---|---|
| Zero | U | U |
| Zero | J | D or J |
| One | D | D or J |
| Two, on resume | D | U |

These are exactly the [rank gate](facilitated-sweep.md) cases. The
motion at h is determined by the old gap class and the current
motion at j. Hence these checks also use a projected word equality.
With h inactive, or at cut 1, the left particle stays fixed and the
motion is U exactly after D. Forbid J at the last cut.

When j becomes inactive it must leave gap one on the preceding tick
and the motion at h must be U. This opens a downward excursion of
particle j from its previous site, with particle j+1 fixed. Cut h
can now use only U or D on its active ticks. Its position must remain
strictly below the initial site until it returns there by D on the
resuming tick of j. Check this by tracking the depth on the third
word at h whenever q>j. An unfinished excursion can still be open
at M. The depth is at most n. Inactive ticks of h do not change it.
This accounts for all far gaps, including the exact gap two in the
table. It also checks the rule that J needs a right blocker.

The motion comparisons at adjacent h and j use only the third
words. The test for a downward excursion there needs only the right
adjacency bit. At nonadjacent pairs, the first two words suffice for
all the routing tests. In particular no check needs the joint list
of p and the motion.

Induction from the packed input now verifies every motion. Sum
the displacements on each active word for the final positions.
The last particle is at zero exactly at the root. The minimum
displacement on nonempty prefixes of its word detects any earlier
return, since skipped ticks keep its position fixed.

All the word comparisons above use one-letter filters or adjacent
pairs, with sentinels for the initial and final tests. The
[projection routines](level_history.py) map concatenation rules,
including the single new pair at a seam. The depth check has only
polynomially many states and can be evaluated once per grammar
rule and input state. Sums and prefix minima compose. The
[grammar operations](local_history_words.py) supply exact equality
and slicing, proving the claimed cost.

## Discovering the words

Use the [online predictors](local-history.md#3-finding-the-sources-without-the-words-in-advance)
separately on each word. After a known prefix, offer an earlier copy
for each word where available. Inspect one tick literally. If it
would be a return to the root, stop. Otherwise when all required
letters are offered correctly, append the proposals to the known
words and binary search the longest certified duration. Use the
shortest offer at cut one as the time cap. The verifier always starts
at the root and excludes every return. A certified duration has
every shorter prefix certified, by the verifier theorem and the
uniqueness of the actual histories.

Commit as many letters on each word as the accepted extension uses.
If no offer was exhausted, a further tick either returns to the
root, needs a literal letter or contradicts a prediction. Take it
literally unless returning. Thus each round can be charged to a
new phrase, a doubling stage or a reduction by half of the source
candidates in a search window. The [phrase estimate](local-history.md#4-bounding-the-number-of-phrases)
gives O(Y log^2(p+1)) phrases per word. Since p<4^n this proves the
stated polynomial bit bound including discovery.

The period is the number of accepted ticks plus the last returning
tick. For even p, route the known words through p/2 once more.
The displacement of the last particle gives its exact midpoint
position, so the bit is one precisely at position n-1. Odd periods
use bit zero. This obtains the [physical count](counting-results.md)
without summing lengths of any omitted waits. At n=1 the answer is
one pulse.

## Why rank decompositions suffice

A [time and rank decomposition](rank-merge.md#a-converse-for-decompositions-in-time-and-rank)
of size S gives concatenation grammars of size poly(n,S) for these
words. The separation of the predecessor word from the motion is
useful here.

At each node describe the words for the internal cuts, using a null
neighbor when none exists in that direction. Treat a null neighbor
as nonadjacent. Also describe the **last active cut** at every tick,
writing null when none is active. Single sweeps are explicit. A
concatenation in time joins the respective words, and a restriction in
time takes a substring of each. Only existence of these grammars
matters, so one can take the correct slice indices from the history
itself. The resume bit uses the input gap of each active tick.

Consider a simultaneous split across a free cut c. The first active
cut j on the right, if any, is the same at every tick. Indeed c is
inactive throughout, so c+1 cannot change activity. If it is inactive
the same holds at c+2, and so forth.

* On the left replace a null successor by j when present.
* On the right the entire p word at j is the left child's last-active
  word, including its nulls. Every other predecessor is unchanged.
* The third words are unchanged since no new neighbor across c can be
  adjacent. The last-active word of the parent is that of the right
  child if j exists and that of the left child otherwise.

Thus a changing predecessor on the right need never be combined
letter by letter with a changing right motion. At the top restore
sentinels 0 and n, setting adjacency at the two ends. For sharing,
keep versions for all possible rank offsets and constant replacements
of null successors. These renamings compose within a polynomial
number of possibilities. Balanced grammar joins and substring
operations cost polynomially many new rules since log p=O(n).
This proves the claim. A grammar of size g has at most g k distinct
length-k substrings by charging each first occurrence to a leaf or
the lowest join it straddles. The [merge bound](rank-merge.md)
therefore gives Y <= poly(n,J).

Run `python -m unittest mass_kernel_events_test` to compare with
ordinary sweeps, change individual letters and check a prefix of
2^70 concatenated copies of a whole lap.
