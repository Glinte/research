# Active cuts without storing neighbor names

The [counter](carry_return_routes.py) uses the [active rank
gates](mass-kernel-events.md) with a different set of observations.
Each word uses at most six letters, independent of width. It never
needs to construct the interleaving of all predecessor names at
one cut or of all successor names there.

For the first \(p-1\) sweeps from the packed root let \(B\)
be at least one and bound the number of distinct length-\(k\)
substrings divided by \(k\) on each separate word below.
From \(n\) alone the counter discovers the words and computes
the period, midpoint bit and pulse count in deterministic
\(\operatorname{poly}(n,B)\) bit work. The growth of \(B\)
is open. The original active-gate grammar criterion implies this
one by filtering and adjacent-letter scans. The converse is open.

## Observations

Cuts have indices \(1,\ldots,n-1\). An active cut \(i\) has
output gap zero or one and motion \(U,D,J\) at particle \(i+1\).
Write \(p_i,q_i\) for its nearest active cuts on the left and
right at this tick, with sentinels zero and \(n\). A direct
neighbor is one step away. A resumption is an active event
immediately after an inactive tick. Start with all cuts active.

* At cut \(i\), on all its active events, store motion and
  directness on the left. Store motion and directness on the right
  in a second word. The third, **near**, word is right directness
  and resumption.
* For \(h+1<j<n\) store a **forward** word at \(h\) only
  when active there with \(q_h\ge j\). Use the bit \([q_h=j]\)
  and one of three tags. Use OPEN on switching from direct on
  the preceding active event at \(h\). Otherwise use RESUME
  on a resumption and PLAIN on the remaining events.
* For the same \(h,j\), store a **backward** word at \(j\)
  only when active there with \(h\le p_j<j-1\). Record
  \(\min(2,p_j-h)\) and a start bit saying that the preceding
  active event at \(j\) had direct predecessor.

All fields are available from one sweep. Between consecutive
active events at \(h\), the activity of \(h+1\) is unchanged.
Hence the preceding right directness for OPEN is its **input**
gap test. At \(j\) the start bit requires more care. If
\(p_j<j-1\), then \(j-1\) is currently inactive, so \(j\)
has unchanged activity since the preceding tick. Its preceding
event was exactly that tick. Thus one may also use the input
gap at \(j-1\) for this bit.

## Reconstructing the tests

We recover all checks of the active-gate verifier. Names in the
proof stand for conceptual interleavings. Only the listed filtered
comparisons, counts and scans operate on actual grammars.

Start cut one with the requested tick count. In increasing order
of \(h\) take the routed number of letters on its three main
words. On the near word interpret right directness as a hit of
\(j=h+1\). On each successive forward word take as many letters
as there were misses at the preceding threshold. Each hit of
\(j<n\) routes one event to \(j\). All remaining misses go to
the sentinel. Reject shortages. This assigns exactly one \(q_h\)
per event, conceptually. Count each link \(h\to j\) by the
number of hits. The length of the backward word at \(j\) with
threshold \(h\) is the sum of incoming link counts from
\(h,\ldots,j-2\).

Check both motion copies and both right-directness copies.
At cut \(i>1\) resumption is equivalent to a direct left
neighbor and motion \(U\) immediately after \(D\) on this
cut's clock. This is the [motion table](mass-kernel-events.md#checking-the-physical-motions),
including its requirement that any event followed by a gap has
motion \(D\). The first cut never resumes. Compare this bit with
the near word. All incoming motion tests now use the left motion
word and all outgoing excursion tests use the right motion word.
The adjacent send and receive lists of (parent motion, resumption)
are compared separately. Use the original first-event, boundary,
final activity and endpoint checks.

### Forward words and following gaps

At the first forward threshold compare tags to the nondirect
entries of the near word, using consecutive letters to detect
OPEN. At each higher threshold match tags to those on misses
at the preceding threshold. Require any non-OPEN to have the
same hit bit as the preceding retained event, which must exist.
Thus a nondirect successor stays fixed until a return to direct.
A change between two nondirect values would be detected at the
threshold of the smaller value.

A following gap on an event means the next tick is inactive
here, within the proposed horizon. At the near threshold this
is the next letter's resumption bit. For a forward word use
**whether its next tag is RESUME**. Indeed if the next active
event at this cut stays nondirect it has the same successor
and survives. A change back to direct closes the excursion by
\(D\) and cannot resume. Any later return to this threshold
then starts with OPEN. At the end of each word set the last
following-gap bit exactly if this cut ends inactive and its
final event reached this threshold. The latter is determined by
following terminal misses down the threshold lists.

When \(h\) switches from direct to nondirect it must receive
the successor at the preceding event of \(h+1\), which opened
a gap there. For each threshold \(j\ge h+2\), \(j<n\),
compare the hit bits at OPEN in the word of \(h\) to the hit
bits on following gaps in the corresponding word of \(h+1\),
starting with that cut's near word. Equality at the first
threshold aligns all switches, and equality of misses carries
their remaining comparisons into the next. If \(h=n-2\) the
only possible value is the sentinel, so compare counts alone.

### Backward words and insertions

For \(j>2\) match start bits at threshold one to all nondirect
predecessors on the left motion word, using preceding directness.
For \(j\le2\) all predecessors are direct. In a backward word
call its first field the level. Require only level zero at the
highest threshold \(j-2\). At lower thresholds erase level zero
and compare (level one, start) with (level zero, start) at the
next higher threshold. Here the two level tests are Boolean.
These checks recover a conceptual \(p_j\) at every nondirect
event by successively peeling off first hits. Each level two
really means a remaining distance at least two.

Below the highest threshold, require level zero not to be a start,
and to follow level zero or one. This enforces the drop bound
\(p'_j\ge p_j-1\) between successive active events. Indeed a
larger drop to \(h\) is seen in that threshold's word, or as a
start if it drops from direct. The first active event is direct.

For each matched \(h\to j\) with \(h+1<j\), compare OPEN at
the hit with the test that the preceding predecessor at \(j\)
was \(h+1\). At threshold \(h=j-2\) this is the start bit,
otherwise it is preceding level one on level-zero visits. To
justify the latter, any omitted lower entries immediately before
this visit must have followed a retained level zero by the drop
bound. They cannot follow level one or two directly.

Finally compare the following-gap bit at all hits \(h\to j\)
with the test that the next predecessor is \(h-1\). For direct
links use a change from direct to nondirect on the left motion
word. Otherwise for \(h>1\) use level one followed by level
zero on the backward word at threshold \(h-1\). No intervening
omission can create a false match. A lower entry would require a
prior visit to \(h-1\), and after an omitted direct event the
first nondirect predecessor must be \(j-2\), larger than \(h-1\).
Use false for missing followers. Cut one cannot have a following gap.

This supplies both markers of the [descending insertion
proof](mass-kernel-events.md#why-the-projected-matches-have-the-right-order).
Thus the routed orders are exact, and all motions and the endpoint
are verified. The same [independent predictors](mass-kernel-events.md#discovering-the-words)
apply on \(O(n^2)\) words. Filtering at a threshold only counts or
projects letters of that word, so the checks have polynomial cost.

    from carry_return_routes import Routes
    print(Routes().packed(13))

    python3 -m unittest test_carry_return_routes

The [tests](test_carry_return_routes.py) include individual field
changes, incomplete final intervals and a compressed prefix with
more than \(2^{35}\) sweeps.

## Literal substring ratios

The [measurement](local_history_measure.cpp) also computes the
three original active-cut maxima. Each row uses the same complete
packed lap, excluding its final sweep. Values are rounded to the
nearest integer.

| n | Old predecessor | Old successor | Old gate | Motion with left | Motion with right | Near | Forward | Backward |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 704 | 1229 | 1915 | 1840 | 1712 | 1182 | 562 | 387 |
| 35 | 1240 | 2165 | 3485 | 3348 | 3147 | 2091 | 853 | 655 |
| 50 | 3576 | 3576 | 6098 | 6008 | 5817 | 3576 | 1556 | 1556 |
| 69 | 6293 | 6293 | 11559 | 11388 | 11048 | 6293 | 2575 | 2575 |

At width 69, both farther-neighbor maxima are \(84965/33\).
They occur at \((h,j)=(33,35)\) forward and \((1,35)\)
backward. Splitting the original motion record reduces the overall
maximum only a little, to \(284706/25\) at cut 33. These finite
values still exceed the [position histories](carry-return-stars.md).
They give no asymptotic comparison.

    g++ -O3 -march=native -std=c++17 local_history_measure.cpp -o /tmp/measure
    for n in 31 35 50 69; do /tmp/measure --routes "$n" | tail -8; done
    python3 -m unittest test_local_history_measure.LocalHistory.test_routes

Optional arguments after width limit the sweep count and select
one cut. The [test](test_local_history_measure.py) independently
checks all local maxima with literal substring sets.

## Separating arrivals from departures at a fixed position

For the [position version](mass-kernel-positions.md) there is a
different split. It retains route names, with **no joint word of
input and output routes** and no joint word of a motion with its
parent's motion. The two sides can both be checked with ordered
projections. The new [position counter](carry_return_branches.py)
has the same polynomial theorem, with the substring ratios taken
over the following words.

Keep the position version's conventions. An active cut \(i\)
has particle \(i+1\) moving from \(z\) to \(s\). The edge index
is \(r=\min(z,s)\), also the output position of particle \(i\).
A route to the right records a destination cut and target site.
A far route, skipping \(i+1\), also records a base \(b\)
equal to the position of particle \(i+2\) minus one. Here
"direct" at a site or edge refers to the predecessor being
\(i-1\), while a direct **route** has destination \(i+1\).

* At \(i,z\) each active departure contributes to four separate
  words. They record (motion, output route), (motion, input route),
  (motion, direct) and (input destination and target, resumption).
  The last word omits the base.
* At \(i,r\) each active event records two bits (motion is
  \(U\), direct). Keep the original source word independently.
* At the same \(i,r\) with \(i>1\), only on direct events, keep
  (parent motion, resumption). The parent is particle \(i\).

These are all separate projections of the original position words,
including the source word. For the edge projection, directness
for \(i>1\) means a parent motion other than \(F\), and at
\(i=1\) it is always true. Thus the original position criterion
implies this one.

### Checking a site

Use the output-route words for the line walk, endpoint, edge counts
and routed counts. Check agreement of the three motion copies. The
direction of arrival at \(z\) is the reverse of the previous
departure there, with the original conventions on first visits.
On the (motion, direct) word at \(i>1\), resumption means a direct
event arriving by \(D\) and departing by \(U\). Compare these
bits and the input destinations and targets separately with the
fourth word. This suffices for the incoming gate table. As before,
a final arrival without departure has the input route and inactivity
given by the endpoint. Match output routes to the input routes
at the corresponding arrivals in each direction.

For the within-event route test require legal direct outputs and
require a far output to have motion other than \(J\) and
\(s<b\le i\). Thus a new skip has exactly motion \(U\)
and output base \(z\). A closing skip has exactly motion \(D\)
and input base \(z+1\). Indeed the particle must stay below the
base throughout and close on first reaching it. Compare the
following projections at **all** departures, with a special blank
outside the indicated cases.

* Input side emits its far route unless closing.
* Output side emits its far route unless opening.

This forces persistence including every carried field, while an
opening or closing cannot coexist with an unchanged far route.
The tests supply the full skip rule. The projected list of new
skips to compare to the next cut now uses only output routes.
The other end of that comparison uses only the fourth word.
In the source-word checks the first marker of a far link uses
the opening rule, and the last marker on arrival uses the closing
rule or the final endpoint. Following-gap tests need only the
fourth word at arrivals, with the initial visit omitted.

### Checking the edges without interleaving parent and child

An edge record is upper when its motion is \(U\). Such records
come from \(z=r+1\). Lower records come from \(z=r\). As in
the original edge test the first record is lower, and each
\(D\) is immediately followed on this edge by a \(U\), except
at the end if the final position exceeds \(r\). Hence forbid
consecutive upper records and infer \(D\) at a lower record
exactly when followed by an upper one. Use an upper sentinel
if the final position exceeds \(r\), lower otherwise.
Compare these motions and the direct bits with the corresponding
two site projections, and directness with the source word.

For direct events at \(i>1\), compare the supplied parent
motions to the preceding cut's arrivals at \(r\) with direct
input routes. Among these arrivals by \(D\) the resumption bits
must be the closing indicators. They are read from the preceding
cut's **input** route word at \(r-1\). A departure by \(D\)
there arrives with a direct route exactly when starting direct
or closing at base \(r\).

The parent label determines upper status. It is upper exactly
for parent motion \(U\) or a resumption, by the adjacent gate
table. Check those bits against the edge's direct subsequence.
Now compare the parent labels separately for upper and lower
direct events with the required labels from the two site words.
Thus both **order within each side** and the **order of the
sides** agree. Nondirect events already have parent motion \(F\).
This recovers the full edge checks and the position verifier's
chronology proof. The same independent discovery method applies
because the needed length of the extra edge word is the count
of direct events on that edge.

    from carry_return_branches import Branches
    print(Branches().packed(13))

    python3 -m unittest test_carry_return_branches

The [tests](test_carry_return_branches.py) cover individual field
corruptions, prefixes and a compressed repetition. Smaller observed
ratios do not guarantee practical speed. For example, on width 13
the online loop copied just one of 128 nonreturn ticks.

### Position measurements

The table gives the original maximum and the seven new ones at the
same four widths. The first four new columns are the position words
in the order defined above, then the edge bits, source word and
direct parent list. Ratios are rounded to the nearest integer.

| n | Original | Depart | Arrive | Parent directness | Gap | Edge | Source | Direct |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 826 | 685 | 622 | 648 | 421 | 606 | 189 | 554 |
| 35 | 1232 | 1060 | 1025 | 1029 | 602 | 1035 | 538 | 979 |
| 50 | 2070 | 1862 | 1723 | 1509 | 1166 | 1452 | 832 | 1420 |
| 69 | 3406 | 3078 | 2843 | 2833 | 2084 | 2786 | 918 | 2735 |

At width 69, the original maximum is \(40870/12\) at cut 31,
position 24. The new one is \(43086/14\) at the same place.
The numbers use independently selected words and lengths.

    for n in 31 35 50 69; do /tmp/measure --active "$n" | tail -3; done
    for n in 31 35 50 69; do /tmp/measure --branches "$n" | tail -7; done
    python3 -m unittest test_local_history_measure.LocalHistory.test_active_gates
