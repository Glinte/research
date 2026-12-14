# Only record movements of a particle

The [active profile counter](carry-return-stars.md) skips F ticks but
records each J, a stationary particle tied to both neighbors. One can
also skip every J without putting its entire run length on the next
movement. The [movement counter](carry_return_stills.py) uses a
family of filtered threshold words. Each comparison is either on
one of those words or between projections whose chronological order
is forced.

    from carry_return_stills import Movements
    print(Movements().packed(15, samples=range(0, 15, 2)))

**Theorem.** For any sample set let S count nonempty movement and
threshold words through the last nonreturning tick, and let Z be the
largest number of distinct length-k substrings divided by k in any
one word. Bound both below by one. The counter computes the packed
period, pulse bit and physical period from n and the sample set in
deterministic poly(n,S,Z) bit work. As in the
[profile criterion](carry-return-profiles.md), S is subexponential
for o(n) samples. There are at most n words per profile. A sequence
of such sample sets with subexponential Z would suffice even if
unknown. No such growth bound has been proved.

## Groups between movements

Use zero-based ranks and the same sampled profile tree, edge
directions, star center, children and entrance types as in
[active profiles](carry-return-stars.md#the-star-in-a-group).
Only U and D count as movements. Between two movements of X the
stays are all F or all J. Indeed X's updated left gap is at least
two on F and zero on J. It can change by at most one between stays.
A run of r consecutive J ticks at rank i has r at most n−1−i.
The next rank must be tied for all r ticks, so it makes at least
r−1 consecutive J steps and the last rank has none.

Consider neighbors X,Y. A group begins with a movement of X and
includes every following stay of X before the next movement. Also
use the initial group before X first moves. On every tick of a
group X has the same output profile. Y either remains inactive
throughout or takes a walk on the corresponding star, for exactly
the reason in the active profile proof. The initial group begins at
the packed child and consists only of J ticks of X. The other
groups use the three U,D entries of the
[start table](carry-return-stars.md#checking-the-intended-star-segments).

A whole maximal run of **Y** J steps belongs to one X group.
Consecutive Y J steps require X to have the same output position,
so X cannot move between them. The next Y step, if present, is D
inside the same group or U on the first tick of another group. This
also follows from the left gap, which is zero just after a J.

Separate the groups into two cases.

* **No F of X.** Write r for the number of X J steps. In a nonempty
  Y walk there can be one initial U and one final D. The remaining
  s steps are one run of J. Indeed an X J step requires a tie with
  Y, and a D of Y then breaks that tie. Write u,d for the presence
  of the U,D and a for the presence of the starting movement of X
  (zero on the initial group, one otherwise). Then

      s = r + delta,       delta = a − u − d.

  When s is positive, represent the whole Y run by one hold marked
  with delta. Check that the mark is present exactly when
  min(r,2)+delta is positive and reject a negative sum. The two
  endpoints of the star walk prescribe u and d. Check that the
  counts are exactly those of the prescribed U, hold and D, with
  the usual flow and last exits. These counts force that order.
  An empty Y walk after a movement has far gap and r zero.
* **At least one F of X.** Write h for the number of F ticks.
  The walk can now visit many children and take many J runs.
  At each child count the number N_q of Y J runs with length at
  least q. Represent each run by a hold, adding a second hold
  of a separate color if it has length at least two. This gives
  N_1 and N_2 directly in the counts. Keep N_3,N_4,... through the
  last positive value as an additional list for this child. The
  first and last steps at each vertex treat both colors as ordinary
  holds. Check the star walk with the two colors, adding the sum
  of the additional lists to its length to obtain h+1. As before,
  the walk may instead be empty at a far gap.

## Movement and threshold letters

Store one primary word at each visited profile node. A movement
letter is a [star record](carry-return-stars.md#events) with the
following changes.

1. Store the number h of preceding F ticks and a signed tag of
   magnitude min(r,2) for the preceding J run. Use the positive
   sign if that run as a right neighbor belongs to a left group
   containing F. Rank one always uses the negative sign. At most
   one of r,h is positive.
2. The summary of Y is now over the entire preceding X group, with
   the two kinds of hold described above. Include the additional
   lists for groups with F.
3. At Y the start bit applies to the **first** J of a run, or the
   movement itself if there was no run. It records the first
   departure at this vertex in the current group of X. A D after
   J belongs in the same child chunk. A U after J starts a new
   center chunk of type RISE.

The previous movement from the same node determines the arriving
motion by the tree rule, including the first-arrival convention.
This lets Y compute the mark delta when its tag is negative.
Immediately before its J run, arrival by U means the group began
with U, and arrival by D means the group began without U. The first
packed visit has a=u=0. Thus a−u is exactly the indicator of a
previous U **departure from the node**. Subtract the indicator
that the present movement is D.

At the same node use one word for each q from 1 to n−1−i. Keep
only movements with r at least q. The letter gives

* the tag and both incident marks from the primary letter, including
  the receiving child number on the right, with absent marks allowed,
* the bit [r>q],
* for q at least two and positive tag, whether this is the first
  retained run at the vertex in the current group of the left
  neighbor.

Validate the first fields by filtering the preceding word on its
continuation bit. Use the primary word as level zero with bit
[r>0]. Check the cap at q=1, and forbid continuation past the
maximum. This defines a unique length r for every movement.

## Why the clocks synchronize

At Y project movement records to the center and child as in the
[star proof](carry-return-stars.md#reading-the-proposed-words),
including the preceding J run at its child. A D after a run adds
one D to that same piece. A U visits the center of the next star.
Mark the chunks at their first visits. Compare the summary of each
chunk with the appropriate X summary in order, ignoring the
additional lists for now.

These comparisons determine the ordered walks with runs collapsed.
For each star, the Y vertex lists are actual projections of its
own movement path. The ordered chunks at each vertex therefore
supply the departures in the star walk checked at X. Balance and
last exits certify consumption. A hold stays at that vertex, so a
second hold in a two-color pair is necessarily its next departure.
The group endpoints concatenate as in the
[ordering proof](carry-return-stars.md#why-these-are-the-chronological-events).
An initial group with J steps begins at the packed child. If absent
the first X movement from a tie is U, whose group is read at the
new star. At any departure from a tie, X must now move by U. The
return to that node still starts at the same child. Departures from
gap one and far gaps have the same continuation as before.

Across stars, the first events of a noninitial group are of type
RISE, FALL or RESUME. The preceding target on that list is the
parent, the indicated child or the same node, respectively. All
other events including holds stay on the same target. The initial
previous target is the packed node. As in the original proof,
a RESUME follows a single excursion during which the right gap
stays far. The previous-target lists again recover the unique
order backwards. This argument uses neither run lengths nor
durations. In particular it identifies each run mark in X order
with the same run mark in Y order.

The following comparisons now restore the exact lengths.

* For a marked run with shift delta, compare the continuation bit
  of Y at q with that of X at q−delta for q at least one. Compare
  the subsequences with that child and mark only. The first
  comparison includes every marked run, since the mark at X
  requires r at least 1−delta. Equal bits leave the same ordered
  subsequence at the next comparison. This proves s=r+delta
  individually. It includes q−delta=0 when delta is one.
* In groups with F, the two-color comparison already fixes the
  ordered list of runs reaching q=2, with their correct vertex
  and group. At Y, split the retained positive-tag runs at the
  first bits for q=2. For each chunk count all letters and those
  continuing. Compare the ordered list of pairs to
  (N_2,N_3) over groups with N_2 positive at that child. The
  first counts force the exact chunk boundaries. The second counts
  force the number of survivors at q=3 in each group. Iterate at
  q=3 and above, using zero beyond the supplied list. This checks
  every additional count and every first bit. If there are no
  retained letters at a level the preceding comparison already
  forces all counts there to vanish.

The star walk with each run expanded thus has the prescribed duration.
On a directed edge, compare the input and output gaps of the
arriving movement before its following stays. In particular arrival
by U before J has output gap zero, even when the movement after
the J run sees gap one. Arrival by D from gap one still uses the
first step at the indicated child to determine the output gap.
Use the [same elapsed-field checks](carry-return-stars.md#synchronizing-elapsed-time)
for Y waits and for nested excursions. While the right gap is
far no J is possible, so the sums used there still include just h
and the nested elapsed fields. All skipped idle time now agrees
as well. The original motion table then gives exactly the packed
sweep.

## Prefixes and discovery

The primary words alone give the unweighted movement paths by the
[profile tree reader](carry-return-profiles.md#a-tree-instead-of-a-line).
For a proposed count of movements at a node, select its primary
prefix and successively the threshold prefixes with lengths given
by continuation counts. Sum 1+h over primary movements and add
one per selected threshold letter. This is the time through those
movements. Binary search at each rank for the longest prefix fitting
the common horizon, rejecting shortages. The remaining time consists
of stays. At least one particle moves every tick for n>1. Otherwise
rank one has to tie and the ties propagate up to a forced D at the
last rank. Hence the largest time through any rank's last movement
recovers a past horizon, and total offered letters bound an extension.

The endpoint positions classify any positive tail uniquely.
A left gap zero gives J, a gap at least two gives F and gap one
is impossible. Append the corresponding virtual endings. A pending
Y run belongs to a left group with F exactly when the left tail
contains F. Compute its first bit using the time of the previous
movement from the same vertex and the time of the latest movement
of X, allowing a first visit. The former time follows by the
tree reader up to that vertex and the weight of the previous
movement. As before one extra chunk per vertex supplies the
pending X group.

For a pending group containing F, the second hold count supplies
N_2. If positive, the last chunk at q=2 supplies N_3 and so on.
When a virtual run belongs to the last chunk it is marked first
exactly when the required count is one. This determines all
endpoint data without guessing. The checks above include these
endings. A later extension may reclassify a pending one-tick run
if the following X tick is F. This does not change any earlier
record. At a literal Y movement include that F in classifying the
run. When the run has length at least two its classification was
already determined before this tick.

All comparisons are grammar projections and chunk summaries with
polynomially many integer fields of O(n) bits each. Use the same
[independent predictors](carry-return-stars.md#compressed-evaluation-and-discovery)
on the primary and threshold words. The prefix test and a literal
extension both take polynomial work in the supplied grammar sizes
and n. The packed last node still departs on the first tick of
each lap, so excluding returns and reading the midpoint work
unchanged. This proves the claimed complexity.

## Measurements

    g++ -std=c++17 -O3 local_history_measure.cpp -o /tmp/snaperz-measure
    /tmp/snaperz-measure --stills 69 8

The [scanner](local_history_measure.cpp) uses the same sampling,
cap and one-based rank arguments as
[active profiles](carry-return-stars.md#measurements).
Here S includes both primary and threshold words. Take the larger
of the two ratios for Z.

| n | Step | Active Z | S | Primary Z | Threshold Z |
|---:|---:|---:|---:|---:|---:|
| 31 | 8 | 5535/6 | 3709 | 3437/4 | 1705/5 |
| 35 | 8 | 20872/24 | 10025 | 2843/5 | 4573/12 |
| 50 | 8 | 49649/45 | 60053 | 555/1 | 7568/13 |
| 69 | 8 | 82523/49 | 173179 | 3820/4 | 9824/14 |
| 31 | 1 | 1788/4 | 28218 | 836/2 | 1172/6 |
| 35 | 1 | 10901/20 | 57932 | 854/2 | 2336/10 |
| 50 | 1 | 49706/45 | 165440 | 4053/7 | 7594/13 |
| 69 | 1 | 82646/49 | 437103 | 3937/4 | 9833/14 |

At width 69, step eight, the maximum moves from rank 18 position
16 to rank 28 position 21. The largest threshold ratio is still
at rank 18 position 16. The tradeoff is more words. The ratios
alone establish neither a running time comparison nor a growth
bound.

The [tests](test_carry_return_stills.py) use direct ordinary sweeps
with explicit times, perturb the letters and threshold boundaries,
and verify a compressed history exceeding 2^22 laps. The
[scanner tests](test_local_history_measure.py) independently
compare word counts and substring maxima through width 15.
