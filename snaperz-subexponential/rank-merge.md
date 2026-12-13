# Exact counting in polynomial work per distinct contact endpoint

The [merge counter](rank_merge.py) computes the period and physical
pulse count from n alone. Its cost is controlled by one statistic of
the packed trajectory, with no choice of margin, order or depth.

Use the [particle coordinates](rank-cover.md) of the ordinary sweep.
The positions form a nondecreasing list with entries from 0 to n-1.
Cut i has a **contact** when particles i and i+1 have gap zero or one
on the output of the tick. Otherwise that cut is free.

Consider any contiguous range of at least two particles and any interval
of ticks u+1 through t on the first packed lap, with the following
properties.

1. Each exterior cut of the range, if present, is free throughout.
2. At t every internal cut has had a contact since u, and t is the
   first tick with that property.

Record the output positions of the range at t, subtracting its first
position. Let J(n) be the total number of **distinct lists** obtained,
pooling all intervals and ranges. Equal lists from different positions
in the row count once. The endpoint matters here. An arbitrary start
within a long quiet interval need not be recorded.

**Theorem.** The bit cost of computing the packed period, terminal
visit parity and physical pulse count is at most

    poly(n) (1 + J(n)).

This includes all construction and auxiliary searches. The counter
has no input table. It follows that J(n) = exp(o(n)) suffices for
the desired bound. The growth of J on the packed orbits is open.

    from rank_merge import Merge
    table = Merge()
    print(table.packed(28))
    print(len(table.frames), table.work)

## What is stored

Begin a new cover at a row x, with each rank in its own component.
At each tick join across every boundary seeing its first contact since
this cover began. Components are intervals of ranks. When they form
one interval the cover ends and all boundaries reset for the next one.

Between joins the components evolve independently. To see this, write
q for the first site on the right of one surviving cut. The right
head stays fixed on a free tick, and the left last particle cannot
be blocked while its new site is strictly below q-1. The first
contact is the first positive time the isolated left last particle
reaches **at least** q-1. On the first tick of a cover the old left
site can even equal q. Blocking an isolated right move from q would
still give contact. This is the same [split test](rank-cover.md#independent-queries)
as in the earlier counter. The actual row on a joining tick is always
obtained by sweeping the combined input.

For each normalized cover start x, store a history of frames, initially
just time zero. Each new frame records one time when at least two
components joined. It contains the output row and the partition after
**all** joins at that time. Every part points to the normalized row
and site offset at its own birth, retaining them while it survives.
There are at most w-1 positive frames for a key of width w.

A complete history gives a deterministic link to the next cover start.
Store the duration, final row, maximum last site over the outputs and
the parity mask of last sites over the inputs. These summaries combine
by addition, taking the later row, maximum and exclusive or. As in the
[binary power table](rank-cover.md#computing-and-reusing-a-cover),
combine only existing links into powers of two in **number of links**.
One can thus follow the longest known sequence within any time cap,
including on an already known cycle.

## Reading a certified prefix

First follow those completed links. In the remaining history take the
latest frame at or before the requested time. A frame gives the answer
at its own time. For a time strictly between joins, evaluate each of
its parts from its birth row to the requested age. Translate and
concatenate their results. For terminal statistics take the parent
summary through the birth of the rightmost part and append that part's
translated summary since birth. The terminal particle belongs to that
part throughout. A singleton stays fixed for any duration.

Only one history is expanded after following links. At each expansion
the part widths sum to the parent width and there are at least two
parts. Hence a read has a tree with at most w leaves. It never needs
to reconstruct a sequence of individual sweeps.

## Finding exactly one necessary join

The following is an invariant for the growing table. For each row x
let K(x) be the time of its first unresolved event, possibly infinity.
The definition describes the current table, without storing infinities
or requiring a cycle oracle.

* A singleton has K infinite. A completed link of length T to y has
  K(x) = T + K(y). A cycle of completed links has K infinite.
* In an unfinished history let L be the latest frame time. Write
  s_i and y_i for each active part's birth time and birth row. Put
  U = min_i (s_i + K(y_i)). Let V be the next actual join of current
  parts strictly after L in the isolated evolution of x. Then
  K(x) = min(U,V), giving the parent join priority in a tie.

The second rule uses strictly smaller widths. At all times U >= L.
Every read strictly before K is certified. Each recorded frame is
itself exact, even if an unaffected part still has an unresolved
internal join at that very time.

Here is how to evaluate the first unresolved event through a cap.
An event returned from a subquery includes both its time in that
subquery and the time and key of the frame to be added.

1. Skip known links. If clipped inside a completed one, the requested
   prefix is already certified. At an unfinished history inspect each
   current part recursively through its required age. Keep the earliest
   pending child event, shortening the search for others to times
   strictly earlier. Equal child times need only one representative.
2. If U=L, return that pending child. Otherwise, through time U-1 or
   the cap if earlier, find the first intervening cut to make contact.
   For each cut ask whether the left part's output maximum has reached
   the right head minus one. Binary search for the first hit. Each
   surviving cut has been free since the beginning of the cover, so
   the prefix maximum since that part's birth cannot give an old hit.
   The first hit among the parts is exact, regardless of what their
   independent evolutions would do after it.
3. If such a hit was found, return the parent join. If there is no
   pending child within the cap either, the prefix is certified.
   Otherwise reconstruct the combined row at U-1 and sweep once.
   A contact at a current boundary on that tick takes priority.
   With no such contact, return the child event.

This procedure uses the same width partition as a read and polynomially
many reads. It changes no frames. Commit the returned event only after
the entire search from the packed request. For its own key use the
certified input immediately before the joining tick and sweep once.
Append a frame for all simultaneous joins at that key.

These rules maintain the invariant by induction. Initially each history
starts with singletons. In a committed frame at time V, every surviving
part was certified strictly before V and still has its next unresolved
event no earlier than V. Every new part starts at V. Earlier reads
remain correct, and reads between this frame and the next unresolved
event use independent parts. A completed link preserves all its earlier
reads and gives an exact endpoint. In all cases K can only increase
or stay fixed. In particular a pending child on the same tick as a
parent join is never needed to construct the parent's input.

## Why the charge is on the packed lap

Start at the all-zero position list. For the next full-width cover use
successively doubled horizons, beginning with one tick, capped by
4^n minus elapsed time. At each horizon commit events as long as
needed. Follow the completed link and restart this procedure until
the packed root returns. Every cut has contact on the return tick,
so no cover can skip that first return. The Catalan bound supplies
the cap. Width one is handled directly.

An event chosen from a child precedes the parent's next joining tick
**strictly**, since the parent wins ties. All the intervening cuts
around that child are therefore free up to and including the committed
tick. Induct down the selected path, allowing for elapsed completed
links. The committed frame has a witness on a real packed interval
with free exteriors. This argument also applies if the same key has
previously been used in a different range or at a different offset.

Each component born in the frame supplies a witness for J. From this
cover's start its exterior cuts were always free, every internal cut
has now had a contact, and at least one internal cut saw its first
contact on the current tick. This includes the final component of a
completed cover. The only possible nonsingleton keys used anywhere,
even while planning an event subsequently superseded by an earlier
one, are the root, component births and completed link destinations.
Planning can consult a known continuation beyond an eventual boundary,
but cannot introduce a fresh birth there.

There are consequently at most 1+J keys and at most (n-1)(1+J)
committed frames. There are at most O(n) cap increases per top-level
key. Top-level starts are distinct until the return. Horizons have
O(n) bits. At most O(n) binary power entries per key are needed.
Charge successful power constructions once to their entries and
unsuccessful lookups to one descending path, as in the
[cover proof](rank-cover.md#paying-for-the-earlier-of-two-stops).
Every remaining operation per event or cap increase costs polynomially
many bit operations, using ordered maps if needed. This also proves
termination, since a finite next cover cannot stay unresolved through
its full duration after all necessary events are committed.

For n >= 2 the bit at site n-1 of the total parity mask gives epsilon.
The physical result is (1+epsilon)p-n+1 by the
[ordinary reduction](counting-results.md).

## What would suffice to prove sparsity

There is an equivalent question about a set of ordinary rows. A factor
of a row means a contiguous range of its particles, up to translation.
Call a set of rows of width at most n sufficient if it has this property.

> In every interval of ticks in which every internal cut of a given
> range has a contact, some output on that interval, restricted to
> that range, is a factor of a row in the set.

Quantify over all contiguous ranges of width at least two. There is
no isolation hypothesis in this property. If a smallest sufficient set
has size D, then

    D <= J <= n³ D.

For the first inequality use the rows counted by J. Extend the given
range to its maximal connected component under the union of contacts
throughout the interval. Its exteriors are free. The first tick where
all its internal cuts have had contact gives a J row containing the
requested factor. One could even take an entire packed phase witnessing
each recorded row.

Conversely take a witness for J and the factor at the time supplied
by the property. If this time is the final tick, the factor itself is
the desired endpoint. Otherwise record one cut that first received a
contact on the final tick. From the factor run the isolated range
until that cut next has contact. Its output is the desired endpoint.
There are at most n choices including the immediate case and at most
n² factors per supplied row. This is a count of possibilities. The
algorithm requires neither a sufficient set nor an efficient way to
construct one.

### A converse for decompositions in time and rank

Consider a finite acyclic description of the packed trajectory with
the following operations. Nodes can be reused.

* Give a single sweep explicitly.
* Concatenate consecutive intervals in time.
* Combine two simultaneous trajectories on adjacent ranges, translated
  by fixed offsets, with the separating cut free throughout.
* Take a contiguous interval in time of a previously described trajectory.

With S nodes, take one row per single sweep and the shared row at
every time concatenation. This set is sufficient. Indeed, follow any
interval and range in the property from the final node downwards.
A rank split cannot separate the range, since its separating cut
would have no contact. A time split either has its shared row in the
output interval or permits descent to one child. Restriction in time
only changes indices. At a single sweep its output works.
Consequently J <= n³ S. This argument concerns the specified operations.
It gives no lower bound for a counter that can obtain the scalar
period without such a description.

The [earlier recursive cover counter](rank-cover.md) can retain such
a description in polynomial work per operation. At a split restrict
both child intervals to all but the final tick, join the two ranges,
then append the one actual sweep. Replaying a cached cover or power
uses the corresponding node. Thus any subexponential bound from
[repeated covers](rank-cover-chains.md) also implies J = exp(o(n)).

For the reverse implication, consider a greedy cover ending at an
origin counted by N(b,1). Take the component containing the whole
band under the union of contacts in that cover. Its endpoint belongs
to J because the last required band cut received its first contact
on the final tick. At most b-1 particles were trimmed on either side.
The discarded gaps have sum at most n-1. Thus

    N(b,1) <= b² binom(n+2b,2b) J.

In particular b equal to the ceiling of the square root of n suffices
if J is subexponential. The new counter removes even this auxiliary
subexponential factor from the bound in terms of J.

## Measuring J independently

The [literal scan](rank_merge_measure.cpp) measures J without using
the counter's table. At output time t let z_i be the last contact time
through t at cut i, initially zero, and let d_i be its old value through
t-1. Set z_0=z_n=0. For the particles l+1 through h put

    v = min_{l<i<h} z_i.

The row at t is a qualifying endpoint precisely when

    v > max(z_l, z_h, min_{l<i<h} d_i).

Indeed the maximum on the right is the earliest possible starting
phase u allowing both free exteriors and a still missing cut just
before t. All internal cuts have contacted by t if and only if u<v.
For each fixed t the eligible ranges are maximal runs of internal cuts
at their minimum level v. A stack of increasing levels finds all
such runs, pooling the old minima while popping and merging equal
levels. It takes O(n) stack operations per tick plus the cost of
recording distinct gap strings. The program uses a byte per gap, so
the width limit is 256. Its last column counts distinct recorded rows
with every gap at most one.

    g++ -O3 -std=c++17 rank_merge_measure.cpp -o /tmp/snaperz-j
    /tmp/snaperz-j 47
    python3 -m unittest test_rank_merge

The optional second argument caps the measurement at a given tick.
The tests compare every range with explicit cover links at all starting
times through width 20, including capped intervals. They also check
the counter's committed events against their occurrences on packed
laps through width 22 and results against the scalar counter through
width 28.

All entries in the first three columns are measurements of full laps.
The remaining columns are separate cold runs of the merge counter.
Sweeps include evaluations to resolve competing events. They are
usually on shorter rows. Reads and binary power lookups are additional
work.

| n | Period | J | Keys | Committed frames | Sweeps |
|---:|---:|---:|---:|---:|---:|
| 28 | 7520 | 563 | 440 | 793 | 1594 |
| 31 | 115318 | 18670 | 11531 | 26494 | 78534 |
| 34 | 8920 | 529 | 394 | 732 | 2023 |
| 35 | 201661 | 39192 | 23481 | 52371 | 182038 |
| 40 | 21606 | 5149 | 3291 | 6810 | 20159 |
| 47 | 21589350 | 5749345 | | | |
| 50 | 439822 | 77037 | 45762 | 116048 | 448765 |
| 66 | 74828050 | 10792051 | | | |
| 69 | 1125011 | 204806 | 115061 | 271256 | 1474651 |
| 70 | 72898596 | 6192479 | | | |
| 80 | 55206952 | 8895000 | | | |

At width 69 just 85 of the 204806 rows have all 69 particles.
There are 30401 at width 22 alone. The dependence on shorter ranges
is significant even when a few large jumps suffice at full width.
