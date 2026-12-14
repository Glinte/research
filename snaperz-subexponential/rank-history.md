# Counting from visits by one particle to one position

The [counter](rank_history.py) uses a separate word for every pair
of a particle rank and a position. It never needs a grammar for the
sequence interleaving those words. The new issue is how to check the
timing of an interaction after the particles have been apart. A wait
by the right particle is a single excursion by the left particle.
We can check their lengths on separate compressed words.

## Result

Use the [particle sweep](facilitated-sweep.md) from the packed start.
Number particles from one, positions from zero. Write x for the old
position of a particle and a for the **new** position of its left
neighbor. The four motions are

* U to x−1 if x=a+1,
* F staying at x if x>=a+2,
* D to x+1 if x=a and the next particle is strictly farther right
  or absent,
* J staying at x if x=a and the next particle is at x.

The first particle always uses F. For each rank i and position j,
read the following records on **departures** from j, including stays,
in the first p−1 sweeps. Thus the first sweep starts at the packed
root and the sweep back to the root is omitted.

1. The particle's motion.
2. Its gap to the right immediately before and after the sweep,
   each truncated at two. Use zero for both fields at the last rank.
   Call two the far case.
3. If the preceding departure at this same position was U with a
   far starting gap, record the elapsed time since that departure.
   Otherwise record zero.

Let Z be the largest of one and all ratios d/k, where d is the number
of distinct contiguous length-k substrings of one such word. There is
no wrapping. **The ordinary period, midpoint bit and pulse count can
be computed from n alone in deterministic poly(n,Z) bit operations.**
Equivalently it would suffice to prove subexponential grammar size
separately for these visit words. The growth of Z is open.

The [excursion variant](#five-symbol-excursions-without-elapsed-times)
uses only constant alphabets, keeping the motion and starting gap on
each visit and a separate word of five symbols at each position.
The [four-symbol refinement](#four-symbols-and-a-comparison-with-the-elapsed-time-criterion)
also follows from the original elapsed-time criterion.

## Reading the walks

Given a proposed word at each position, walk from zero, consuming
the next record at the current position. Only the motion matters
here. The following test reads T steps in polynomial time in n,
the grammar size and log(T+2). It also works starting at any position.

Guess an endpoint b. Use the number k of departures at b as a
variable. This specifies a prefix of that word. Proceed outwards
from b in both directions. At a new position the last departure,
if any, must point toward b. The required number of such departures
is the number of opposite crossings at the previous position plus
one if this edge separates the start from b. Choose the shortest
prefix supplying that number, empty for zero. Reject a shortage or
a step out of the allowed range.

These prefixes are sufficient. Follow them until the current word
is exhausted. The balance of arrivals and departures forces the
stopping vertex to be b. The unused edges now balance everywhere.
If any remain, the last unused departure at its vertex points
toward b. Following such edges forces an unused departure at b, a
contradiction. Thus exactly the selected prefixes are consumed.

Every selected length is nondecreasing in k and the sum increases
strictly. A shortage or boundary violation persists for larger k.
Binary search for sum T at each possible b, using counts and selection
in the compressed words. The same procedure with specified b,k gives
the time of the next departure at b.

## Checking the gap fields

Read all n walks to the proposed horizon. Check the motion of the
first particle and forbid J at the last. For a pair of adjacent
particles call the left one X and the right one Y. Write r and s for
the two gap fields in the record of X. The table gives the required
motion of Y.

| r | X | s | Y |
|---|---|---|---|
| 0 | U | 0 | U |
| 0 | F or J | 0 or 1 | J or D respectively |
| 1 | D | 0 or 1 | J or D respectively |
| 1 | F | 0 | U |
| 1 | U | far | F |
| far | U or F | far | F |
| far | D | far or 0 | F or U respectively |

Forbid unlisted records. The table follows by comparing Y's old
position with X's new one. The choice J or D at Y is checked on
Y's own right edge, or by the last-rank condition. The last line
requires an additional check of exactly when the gap stops being far.

First make each X walk carry its own gap fields consistently. An
initial visit at zero has gap zero. On a stay compare successive
records at that position. At a move compare the output gap on the
source word to the input gap on the destination word. Arrivals
from each side are recognizable on the destination word alone.
The first visit above zero comes from below. Every later visit
returns from the side of the previous departure, or follows a stay.
Thus each direction on each edge uses equality of two filtered
words. Include a final arrival without departure at the endpoint,
with the gap calculated from the proposed endpoints. Require the
endpoints to be ordered.

For U from j followed eventually by a return D into j, strengthen
the comparison. Demand the following pair of gap fields on that D,
according to the input gap on U.

| Gap on U | Required start and end on the matching D |
|---|---|
| 0 | 1 to 0 or 1 |
| 1 | far to 0 |
| far | far to far |

Use the first line also on a first arrival above zero. The test only
needs the preceding departure on the destination word. For necessity,
when the starting gap is zero, Y follows X left to j−1. While X stays
below j, Y can never pass j. At the returning D it must be exactly
at j. The same upper bound holds before X first reaches j.
When the initial gap is positive, Y stays fixed throughout the
interior of the excursion. At its end Y moves left if the initial
gap was one and stays fixed otherwise.

Conversely, an opening U with gap one makes the gap far until its
matching D, or the end of the observation if earlier. Indeed every
further U inside has a far input and its returning D keeps that gap
far. Stays inside must be F. Consequently the table and return tests
identify exactly the stretches in which Y must wait. This argument
uses the one-dimensional walk, so it includes arbitrarily many
nested excursions.

## Comparing the two clocks of a wait

At a starting pair of positions (j,j) or (j,j+1), the table gives
the first motion of Y. Usually this event takes one tick. The
exception is U with gap one. It opens a wait of Y at j+1, with
motions F repeated h−1 times followed by U, where h is the duration
of X's excursion from j back to j.

On X's word at j, project the table's Y motions separately for
each starting gap zero or one. On Y's corresponding word select
its own motions when the **preceding** motion of Y indicates that
starting gap. The preceding motion is known by the arrival rule.
It gives gap zero for J or U, one for D, far for F, initially zero.
Require F to be followed by F or U whenever there is a next tick.
Compare the two projected words for every starting pair of positions.
This matches the first steps of waits as well as ordinary steps.

Compare completed wait durations in order, separately for every
base j. On Y's side, count each run of F ending at U and add one.
All these records are consecutive at j+1. On X's side use its word
at j−1. At every D there starting far and ending with gap zero,
compute

    2 + number of stays + sum of stored elapsed times.

The group runs from just after the preceding D at j−1 through this
D inclusive. The two units count the opening U and the final D.
Between them X stays at j−1 or makes excursions farther left.
Each such inner excursion contributes once, on its return to j−1.
The same calculation at a D that starts and ends far gives the
duration of an inner excursion. Compare these durations with the
positive elapsed-time fields at the next higher position, requiring
those fields exactly after a departure U starting far. A final
arrival without a departure needs no field. Induction from position
zero proves all these sums correct. When the prefix ends during a
wait there is no completed duration on either side for that wait.

These comparisons synchronize X and Y. Induct from (0,0) through
successive ordinary steps and whole waits. At a given starting pair
both walks are at the same ordinal in that pair's two filtered
words. For a wait the counts of completed durations at its base
agree. Thus both complete it together or both run to the horizon
inside it. In either case Y stays fixed up to the required return.
All intervening gaps are genuinely far. This gives the next common
time and pair of positions with the claimed gap, proving the
induction. It works separately on every adjacent pair. The resulting
motions satisfy the deterministic rank sweep, proving sufficiency.

## Compressed evaluation and discovery

The tests use projections of letters or consecutive pairs, and sums
up to separators. For the latter, keep the total through the first
separator, its type, the trailing unfinished sum and the emitted
words for the other completed groups. A concatenation closes at
most one new group across its seam. With no separator in one child,
extend the corresponding sum. The integer fields and intermediate
sums use O(n) bits for the candidate lengths here. Each operation
uses polynomial work per grammar rule, including the [exact word
comparisons](local-history.md#5-compressed-operations-and-total-work).

Use one [online predictor](local-history.md#3-finding-the-sources-without-the-words-in-advance)
per visit word. A proposal can be empty. Check the next step
literally and, when all required records are offered, binary search
for the longest correct prefix. The upper bound is the smallest
sum of offered lengths over the positions of one particle. Read the
proposed walks starting at the current positions and check their
consumed prefixes appended to the histories from zero. Forbid a
second visit of the last particle to zero, including the endpoint.
This detects every packed return. For literal records the time of
the preceding departure is recovered by the specified b,k procedure.

Commit the accepted prefixes. Unless some offer was exhausted, a
next step requires a missing letter or contradicts a prediction, so
take it literally. Stop just before recording a return. Each round
charges a phrase, a doubling stage or a failed prediction that
halves the remaining choices in one search window. The [phrase
bound](local-history.md#4-bounding-the-number-of-phrases) gives
O(Z log²(p+1)) phrases per word. With O(n²) words and p<4^n this
proves the polynomial bit bound including discovery. The terminal
visit count is the number of last-particle departures at n−1 plus
one if the final endpoint is there. Its parity gives epsilon at
n>=2. Width one has period one and epsilon zero.

Small grammars for the joint motions of each adjacent pair suffice.
The two motions give the two gap tags using one preceding letter.
Track position with n states and filter the visits to j. For every
grammar rule keep the first and last visit times in that rule.
Joining two nonempty lists determines the only new elapsed time at
their seam. This uses polynomial grammar size. In particular a
[rank decomposition](rank-merge.md#a-converse-for-decompositions-in-time-and-rank)
of polynomial size in n and J suffices. Across a free split the
right particle at the split uses F throughout. Its left neighbor's
motion is the isolated motion. Time restrictions just take slices.
The converse on packed laps is open.

## Separate remainders only during a wait

The only potentially large letter field is the elapsed time. The
option `RankHistories().packed(n, modular=True)` allows small
grammars that never store it exactly. Form the following words
at each rank and position.

* Keep the ordinary visits with just a presence bit for the elapsed
  time field.
* For each prime up to 4n let q be its largest power at most 4n.
  At visits with a far starting gap only, keep a separate copy of
  the preceding record with the elapsed time modulo q when present.
  Each q can use unrelated occurrences from the past.

The same polynomial bound holds with Z calculated over these new
words. The exact-time condition implies this one by filtering
grammar rules. The two conditions need not give the same finite
maxima.

To see why the shorter words suffice, consider consecutive D's in
one position word. Between them the particle arrives back from
above by U, stays or makes excursions below, and finally leaves
by the second D. This entire group from the arrival through the
second D either starts every step far or starts none of them far.
In fact, stays cannot cross the boundary. An excursion from this
position that starts at gap zero or one ends there with gap at
most one, and one that starts far returns far. The first visits
before the first D start near or tied. Thus dropping all non-far
visits preserves the full groups needed for both kinds of duration
sum. In particular every positive elapsed field is retained.

Read the ordinary visits, filter them to the far ones and require
agreement with every remainder word after removing its numerical
values. Run the same duration checks independently modulo each q.
Induction from position zero gives the true residue for every
completed excursion, including those nested inside an unfinished
wait. At a final arrival without departure the omitted field is
unused in every check. For a completed wait we now know that its
two durations agree modulo the least common multiple of 1 through
4n. Both durations are bounded by the horizon.

This common multiple exceeds twice 4^n. Indeed it is divisible
by the central binomial coefficient at 4n, since each prime power
contributes at most one to that prime's exponent in the factorial
quotient. The coefficient is at least 16^n/(4n+1), enough for
n>=2, and the common multiple for n=1 is 12. The proposed horizon
is at most twice the elapsed length since every offer copies a
nonoverlapping past word. Hence the two durations are equal as
integers. The same induction through waits applies. Construction
uses only polynomially many additional clocks, each with O(n)
possible letters, and all its predicted lengths are checked.

## Keeping one bit only at a far D

The same polynomial cost theorem holds for `packed(n, gaps="close")`.
Keep the motion, starting gap and elapsed time as before. Delete the
ending gap except on D starting far, where a single bit distinguishes
ending far from ending at zero. The test works also with separate
remainder words. Each new word is a letterwise projection of its
original, so its d/k cannot increase.

For U the starting gap already determines the ending gap. For a stay
the next visit at the same position supplies it, using the endpoint
gap at the end of the observation. This leaves D starting with gap
one, say from position j. At the arrival of X at j+1 its new gap is
known there. A first arrival or a return after U with starting gap
zero identifies precisely these D's by the return tests. Keep comparing
their starting gaps across the edge.

The response of Y at j+1 to this D must be J or D according as the new
gap is zero or one. Check this by two ordinary word comparisons.

* In the comparison for gap one at j, replace both responses J and D
  by a common symbol. This aligns them with exactly the D's of X.
* In Y's word at j+1 select just those J and D responses after arrival
  by D. Compare them in order to the responses read from X's arrivals
  at j+1 specified above. Include a final arrival without departure.

The first comparison fixes the indices of every occurrence of the
common symbol. The second restores their individual responses in that
order. Thus the original exact response test is recovered using only
projections of individual words. The timing check still has the bit at
a far D for distinguishing a completed wait from an inner excursion.

## Removing all ending gaps

Use `packed(n, gaps="before")`. Keep just the starting gap and motion.
Store the elapsed time on the next visit after a U with **any positive**
starting gap, including one. This changes the timing words, so the
two complexity parameters need not be ordered.

On D starting far the arrival at the next higher position already
knows the ending gap by the U return rule. The computation at j now
emits a single duration list for all D's starting far. Compare it to
all positive elapsed fields at j+1. A field there after a U from gap
one completes a wait. Compare that sublist with Y's completed waits
at j+2. The remaining fields are precisely the inner excursions. The
extra fields occur on returns to gap zero and are omitted from the
sums for computing durations at their own position.

On a final arrival without departure, a marked duration may be missing
at the end of the arrival list. Its value is the last computed duration
at the lower position. Use it also in the wait test if the U had gap
one. This checks every completed wait, so the timing induction still
applies.

With `modular=True`, for each modulus retain just the visits with a
positive starting gap or an elapsed field. Every D relevant to the
timing sums survives this filter. Every marked return keeps its
immediate predecessor, so the wait sublist can still be selected.
As before each modulus uses its own word.

## Five-symbol excursions without elapsed times

Use `RankHistories().packed(n, gaps="arcs")`. The polynomial cost
theorem holds for Z computed over the following individual words,
all on constant alphabets.

* Each ordinary visit of X records only its motion and the starting
  right gap truncated at two.
* If X has right neighbor Y, use an additional word A_j at each
  position j>=1. On U from j with starting gap one append O, and
  with starting gap far append N. At any tick with starting positions
  x<j<y of X and Y, append X's motion U, D or F.

An O or N starts an excursion below j. During its interior Y stays
fixed until the return of X to j, when Y may move. Conversely x<j<y
requires such an open excursion. When the gap first becomes far, X
has just moved left from y−1, and every intervening j has since been
crossed to the left without a return. Hence the last letter of a
completed excursion is the D returning to j. A final excursion can
stop anywhere, even immediately after its opener.

### Reading the additional words in increasing position

Check the ordinary records by the starting-gap rules above, dropping
all timing obligations. In each A_j, outside an excursion require O
or N and set the depth to one. At positive depth require a motion.
U increases depth, F preserves it and D decreases it. Reject depth
above j. Return to zero ends this excursion. Three lists partition
the letters of A_j.

1. The openers must match the positive-gap U's on X's word at j.
2. The motions taken at depth one must match all far departures of X
   at j−1 in order.
3. The motions taken at depth at least two must match all motions
   inside N excursions in A_(j−1), omitting their openers. Start
   with A_0 empty.

These are identities even for unfinished excursions. Indeed, at
j−1 a visit group beginning on arrival by U and ending at D is
entirely far exactly when that U had positive starting gap. This
follows from the U return rules and the stay checks, including on
the final incomplete group. The first visits before any such arrival
are near or tied. This proves the second identity using the gap
fields of X alone. While inside such a group, an excursion farther
down begins precisely at a far U from j−1. This proves the third.

Thus given the proposed principal walks and gaps, a direct reading
of X's excursions would meet these identities. The identities also
determine A_j uniquely by induction on j. Its next source list is
forced by the current depth, initialized at zero. This argument
does not yet use any timing agreement between X and Y. Add the
three list lengths to obtain exactly the required prefix length
at each position, then compare the three projections.

### Verifying the waiting neighbor

Within O excursions emit F for each letter including the opener,
except emit U on the closing D. Compare with all F's of Y at j+1
and each U there immediately after F. This gives successive waits
of Y, separated by their closing U's. A possible final run of F's
is compared in full. As in the original synchronization proof the
ordinary gap-one comparison already matches the first steps of
these waits in order. Their agreement now proves the same induction
through whole waits, with no numerical duration fields.

The scan at j has at most 2j+1 states, tracking depth and opener.
For each grammar node and input state compute the output state and
the projected words by concatenation. Extra prefix lengths are
computed in increasing j. Each auxiliary word uses at most one
letter per tick, with its own predictor. Thus the original search
and polynomial work bounds apply. Joint adjacent motion grammars
still suffice since both positions can be tracked in n² states.
The complexity of the separate excursion words on the packed lap
remains open.

## Four symbols and a comparison with the elapsed-time criterion

Use `packed(n, gaps="blanks")`. Keep the same ordinary visits as in
the excursion variant. On each A_j keep the O and N openers, record
V on all motions from depth one and B on all deeper motions. The
polynomial theorem still holds, now with just a constant number of
states per grammar node in the excursion check.

The [split variant](rank-factor.md) uses `packed(n, gaps="split")`
to keep opener types and depths on separate clocks. Its ratio
cannot exceed this four-symbol ratio and is also bounded using
the occupancy histories of individual sites.

The letter after V identifies the motion of X at depth one. B means
U, another V means F, and an opener means D. A terminal V takes the
last motion of the required depth-one list. Require that a nonfinal
opener is followed by V, and that B occurs only after V or B and
cannot be followed by an opener. Require an initial opener whenever
the word is nonempty.

Compare the same first two projections as before. For the third
compare the following words in order.

* From A_j emit U on a depth-one U and B for each blank.
* From A_(j−1) emit U on every N opener and B on every interior
  letter of such an excursion.

The number of B's in the second word gives precisely the number
of blanks needed in A_j, completing the prefix length rule. The
second word also specifies the entire run of blanks after each U,
including a possibly unfinished final run. Thus given the openers,
the depth-one motions and the preceding position's word, the new
word is forced. The O wait check works unchanged. The scan needs
only the opener type and whether it is at depth one, just after U,
or among blanks.

### Why the complexity bound is at least as strong

The five-symbol words give these four-symbol words by tracking
depth in at most n+1 states. There is also a grammar construction
from the original numerical visits, even with just the closing bit.
At position j−1 keep only far visits of X. End a group at each D.
Each group is the depth-one motion list of one excursion in A_j.

* Use O for a closing D ending at gap zero and N for one ending far.
* Turn each visit into V. Before a visit carrying a positive elapsed
  time h, insert h−1 copies of B. These are exactly the intervening
  ticks below depth one.

For the opener determined at the end of each group, scan backwards,
remembering its type and placing it at the start of the group. A
grammar can run this scan with a constant number of variants per
rule. Powers of B use O(log(p+1)) rules each. There is at most one
unfinished final group per position. Supply its opener separately
if needed, including a possible opener with no visits yet, and append
a possible final run of B's. These exceptions cost O(log(p+1)) rules.
The [tests](test_rank_history.py) check the conversion on full laps
through width 23.

Consequently small numerical visit grammars or small five-symbol
grammars imply small four-symbol grammars, with polynomial overhead
in n and the source sizes. This implication concerns grammar sizes.
It does not order the measured ratios at individual finite widths.

## Comparing path vertices and rank visits

Let P be the maximum substring ratio of the [three-bit path
words](path-history.md), omitting all vertices at height n. Let Z
use the four-symbol variant above. Then

    Z <= poly(n,P).

Indeed a constant number of finite-state passes per vertex gives all
the individual rank words. In reverse there is a literal merge with
a short-factor bound. Every path word satisfies

    d(k) = O((Z k)^3),      hence P = O(Z p^(2/3)).

The last estimate takes the minimum with p before dividing by k.
It still permits exponential growth.

### Reading a vertex

Fix X of rank j<n and its successor Y. Write their positions as X
and Y too. A visit to vertex (j+x,j) occurs exactly when X<=x<=Y.
In its tile (g,d,c), c indicates Y=x and the old bit at j+x indicates
X=x. That old bit is the preceding d on this word, initially [x=0],
by the [arrival rule](path-history.md#how-to-read-an-arrival).

At X=x read U if d is zero. Otherwise read F if g is zero, J if
g=c=1 and D in the remaining case. Indeed a left move has already
placed X one bit earlier. If X has stayed on its original bit so far,
g says whether the preceding particle is now at x, and c says whether
X can move right. The starting gap is zero for c=1. For c=0 use
the following rules.

* On U or F the gap is one exactly when the next X=x visit is tied.
  At gap one Y moves to x on the return or the stay. A far gap
  remains far. For a missing next visit use the test Y<=x+1 at the
  endpoint, since Y stays fixed until a return.
* On D the gap is one at a first visit. Later it is far exactly
  when the preceding visit of X at x was D or started far. In fact
  a return from above arrives by U with gap zero or far, so D then
  requires far. In all other cases the previous visit preserves
  far status until this one.

An opener of A_x occurs at the corresponding positive-gap U.
Its remaining letters occur exactly at X<x<Y. At these visits V
means the preceding g was one. Indeed that preceding visit was one
tick earlier, including when it was the opener. The finalized bit
at j+x−1 then says whether X is now at x−1.

For the last rank n use vertex (n−1+x,n−1) at c=1. Its transmitted
pair (e,f) is the next tile's (g,d) with zero right bit, giving the
same motion rule. Width one has no records. Each lookahead above
needs only a backwards finite-state pass. Running each pass on
grammar rules with a variant per entering state costs linear grammar
size per word. The phrase bound and the bound of k factors per rule
then prove the inequality for Z.

### Merging three lists

Use the ordinary words of X and Y at x, and A_x for X. Each tile
has one of three types.

1. At X=x its bits are [motion is not F], [motion is not U],
   [gap zero]. After U use type 2 for a positive gap, consuming the
   opener of A_x, and type 3 for gap zero. Otherwise the next visit
   is type 1, including a return from X>x.
2. At X<x<Y take the next interior letter of A_x. Here c=0 and
   (g,d) is (0,1) on the closing V. Otherwise d=0 and g says whether
   the next letter is V. At the end of A_x use the endpoint to tell
   whether X<x<Y still holds, and if so whether X=x−1. A close leads
   to type 1 and other letters continue type 2.
3. At X<x=Y take Y's departure after arrival by D or after F. This
   is a projection of Y's ordinary word by the arrival rule. The
   bits are [Y takes U], [Y takes J or D], 1. J or D means X has
   reached x, so the next visit is type 1. Otherwise it is type 3,
   including a return from Y<x.

Start at type 1 for x=0 and type 3 otherwise. Each rule describes
the next visit if present. For type 2 the bits follow by locating X
after its motion. For type 3 the new X is at x−1 on U of Y, at x
on J or D, and lower on F.

For a length-k factor specify the first type and a length-(k+1)
window from each of the three source words. Start each at the first
corresponding visit, padding at the end if needed. The Y window
includes the preceding motion, or its initial marker. Every Y visit
at x is a vertex visit, so this window also pays for skipped tied
events. Each A_x opener accounts for its own type 1 tile, and an
initial type 2 can start inside an excursion. A constant number of
endpoint bits suffices. Thus each source needs O(Z k) choices and
the rules determine the factor, proving the cubic bound.

### A local limitation of the merge

The cubic factor bound is sharp for a controlled suffix. Keep the
last three particle positions continuously across sweeps, allowing
a fresh Catalan completion on the left at each tick. Even **all**
the ordinary and four-symbol words of these three particles can
have d(k)=O(k) while the vertex gives Ω(k³) factors. The changes
on the left keep this from proving a lower bound on a packed lap.

Use ranks 9,10,11 in width eleven at vertex (17,10), so x=7.
Start each block at (Z,X,Y)=(6,7,8). For bits a,b,c prescribe
X's motions

    D U (D J U)^a U U D F^b U D F^(1-b) U D D D U U J
    U^(4+c) D^(4+c) J D.

Set t=X−[motion U]−2[motion F]. Choose p=Z−1 if t=Z−1,
p=Z−2 if t=Z<X, and p=Z otherwise. Set the first eight positions
to 0 followed by seven ones for p=0, and otherwise to 9−p zeros
followed by 1 through p−1. The [eight direct checks](test_rank_path_transfer.py)
give Catalan inputs, output positions p,t at ranks 8 and 9,
the prescribed motions and final triple (6,7,8). They give the
following output lists. Subscripts on motions are starting gaps.

    X at 7       D_1 (D_2)^a U_2 D_2 U_0
    A_7          N V B V^(1+b) B V^(2-b) B V
    Y at 7       U_0 (F_0)^(7+2c) U_0 D_0
    tiles        (110)^(1+a) 100 000 (100)^(1+b) 000 (100)^(2-b)
                 000 100 010 110 101 (001)^(7+2c) 101 011.

The checks also verify that each other word on the three ranks
depends on at most one of a,b,c.

Choose a,b,c to be one at multiples of q,q+1,2q+1 respectively,
zero elsewhere, for q>=2. Use the product of those three coprime
periods as the number of blocks. Each source word has at most one
exceptional block per period, so its d(k) is O(k) uniformly in q.
Indeed factors avoiding that block come from the constant repeated
pattern, and only O(k) starting residues can encounter it.

Take k=24(2q+1). Every full factor starting at a block boundary
contains 2q+1 complete blocks, readable by their 011 terminators.
Their marks give all three residues of the starting block, hence
its index. This gives Ω(q³) distinct factors and a ratio Ω(q²).
All the individual source grammars have size O(log q) by doubling.

## Checks and measurements

    from rank_history import RankHistories
    table = RankHistories()
    print(table.packed(21))
    print(table.work)

The period is 1874 and epsilon is one, giving 3728 pulses. This run
uses 1028 rounds, 705 literal records per particle and 1168 copied
steps. The longest copy is 35. The [tests](test_rank_history.py)
compare to occupancy sweeps, corrupt visit records and check walks
including 2^72 copies of an entire lap. The implementation is for
testing the construction and has substantial overhead.

The [literal measurement](local_history_measure.cpp) accepts a cap
on the number of recorded sweeps and optionally a single one-based
rank. It reports positions with nonempty ordinary words. Positions
start at zero. An empty auxiliary word gets 0/1.
The [comparison tests](test_local_history_measure.py) independently
enumerate sets of substrings.

    python3 -m unittest test_rank_history test_local_history_measure test_rank_path_transfer
    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/snaperz-words
    /tmp/snaperz-words --ranks 69
    /tmp/snaperz-words --ranks 224 1000000 32
    /tmp/snaperz-words --close 69
    /tmp/snaperz-words --before 69
    /tmp/snaperz-words --arcs 69
    /tmp/snaperz-words --blanks 69

The maxima below are over complete nonreturning prefixes, without
the cap. Compare with [occupancy](local-history-measure.md) and
[height](level-history.md#checks-and-measurements) histories.

| n | Winning rank | Position | d/k |
|---:|---:|---:|---:|
| 21 | 16 | 13 | 18/1 |
| 28 | 22 | 18 | 207/9 |
| 31 | 25 | 21 | 7657/9 |
| 35 | 26 | 22 | 12003/9 |
| 40 | 30 | 24 | 923/7 |
| 50 | 30 | 23 | 25510/13 |
| 69 | 32 | 24 | 42178/13 |
| 72 | 34 | 25 | 227199/15 |
| 74 | 34 | 25 | 568299/17 |
| 78 | 34 | 25 | 875004/17 |

For the variants each entry gives the maximizing (rank, position)
and d/k. The two excursion variants share the visits column. Take
the larger ratio between that column and the corresponding auxiliary
column. In these examples the four-symbol words always have their
maximum below the ordinary visit maximum.

| n | close | before | visits | arcs | blanks |
|---:|---:|---:|---:|---:|---:|
| 21 | (16,13) 18/1 | (16,13) 18/1 | (10,8) 162/11 | (16,14) 332/17 | (16,13) 263/18 |
| 28 | (17,16) 561/26 | (20,17) 277/12 | (17,16) 561/26 | (16,14) 332/17 | (16,13) 263/18 |
| 31 | (25,21) 7846/10 | (25,21) 7222/9 | (26,22) 7535/10 | (30,27) 7045/19 | (29,25) 7800/26 |
| 35 | (26,22) 12312/10 | (26,22) 12457/10 | (26,22) 12857/11 | (30,26) 9534/19 | (31,27) 9133/23 |
| 40 | (30,24) 997/8 | (30,24) 924/7 | (30,24) 1080/10 | (38,33) 2529/19 | (38,32) 2506/28 |
| 50 | (32,24) 24169/13 | (30,23) 26576/14 | (30,23) 27238/16 | (40,33) 40394/30 | (36,28) 25661/28 |
| 69 | (32,24) 43310/14 | (32,24) 43834/14 | (18,16) 223016/79 | (36,28) 39768/26 | (34,26) 39115/30 |
| 72 | (34,25) 229999/16 | (34,25) 235792/16 | (32,24) 250732/19 | (38,29) 204833/30 | (36,27) 192881/33 |

These are finite examples. A smaller measured ratio leaves the
asymptotic question unresolved.
