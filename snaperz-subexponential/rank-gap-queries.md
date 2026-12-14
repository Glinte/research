# Constructing prefix covers with queries on single gap tails

The number M of productive types in the
[root event graph](rank-gap-root.md) controls how many different
prefixes a counter needs. The rest can be supplied by separate
occupancy words on **part** of each genuine gap, with no pooling
across gaps. The [counter](rank_gap_queries.py) discovers both
the prefixes and those extra words from n alone.

    from rank_gap_queries import Queries
    table = Queries()
    print(table.packed(23))
    print(table.work, table.predictions)
    words, roots = table.site_words(23)

Use ordinary packed outputs 1 through p, and \(n\ge2\).
In a maximal free gap at a cut c, wait for the first output by
which all cuts below c have made contact inside the gap.
Discard everything up to and including that output. If it never
comes, discard the entire gap. Call what remains the **tail**.
Throughout the gap particle \(c+1\) stays at a fixed site q.
For every individual site \(i\ge q\), take just its occupancy
word on this tail. Let B be the maximum of one and all ratios
of distinct length-k factors to k, computed separately on each
of these words without wrapping. There is no tail at cut zero.

**Theorem.** From n alone the period, midpoint bit and pulse
count cost deterministic \(\operatorname{poly}(n,M,B)\) bit
work. One may substitute the root alphabet size or \(J_0\)
for M by the [productive graph bounds](rank-gap-leaves.md).
The total endpoint count J over all particle ranges is absent
from this criterion. Growth of both M and B remains open.

For instance, take any \(s=o(n)\). Tails shorter than \(4^s\)
cost at most \(4^s\) in B. On each longer tail join adjacent
ranks of the suffix when they contact somewhere in the tail.
If every resulting component has at most s particles then
\(B\le4^s\). Indeed the exterior cuts stay free and its
normalized orbit is Catalan by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
It evolves autonomously on at most \(4^s\) rows. Its sites are
separated from the next component by a fixed empty cell. The
criterion also allows larger components with simple individual
site histories, whatever the complexity of their joint word.

## A history grows only on the left

As in the [merge counter](rank-merge.md), a key x is a cover
start. Here it consists of the first w particle positions, with
no translation. Evolve by the isolated ordinary sweep. The cover
ends at the first positive time every internal cut has met on an
output. A completed cover is a link to the next start. Save its
duration, end, maximum last position over outputs and parity of
visits to site \(w-1\) over **inputs**. Combine known links by
binary powers in the number of links. A singleton stays fixed.

A frame saves these same data up to time L and the union of
contact masks on outputs 1 through L. The first connected
component now has some width c. At time zero use \(c=1\).
While \(c<w\), the next frame is made exactly when cut c first
meets. Until then two programs run independently.

* The first c positions at L use another prefix history.
* The remaining positions at L use a **new** suffix predictor
  local to this frame. Its output length is initially zero.

Indeed if the first right particle is at q, the next contact is
the first positive time the isolated left last position reaches
at least \(q-1\). Before that time the right head stays fixed
and no left move is blocked. Blocking a move on the disputed
tick would itself give contact. This is the
[rank split test](rank-cover.md#independent-queries).

To form the next frame read both programs only up to the input of
that tick and sweep the combined row once. Add the right program's
contact union through that input and all contacts of the final
output to the saved mask. All internal left cuts were already
present. Take the new first component. Its width increases
strictly, sometimes passing many right cuts that met earlier.
Store a completed link if this gives width w.

## Querying a single suffix

Keep a separate [local predictor](local-history.md) at each site
from q to \(w-1\), on **ordinary** outputs. Each rank j in the
suffix stays at a position at most \(j-1\), using its absolute
rank. This follows by induction since an advance ends just one
site beyond the updated left neighbor and the first rank is
fixed. Thus the last site has at most one unit, and padding with
zeros is harmless even after running beyond the requested time.

Use letters \((x_i,s_{i+1})\) giving the occupancy and next
support bit, with zero exterior. Let
\(f_i=x_i(1-s_{i+1})-s_i\). A round computes one true ordinary
output and receives simultaneous copy proposals from the earlier
site words. With unequal starting offsets \(a_i\) truncate to
the shortest offered copy. Compare as follows.

1. The first proposed output must match the literal one.
2. On each adjacent pair require the right bit to match the next
   site's own bit through the whole copy.
3. At every output **after the first** compare the flow from site
   i at its proposed offset with the flow from i at the offset
   proposed by site \(i+1\).

In fact the preceding occupancy at \(i+1\) is the current one
plus \(f_i-f_{i+1}\) by the inverse rule. The current proposed
letter uses the correct outgoing flow by the bit check. The
incoming comparison therefore proves the inverse equation with
the preceding proposed output. This also handles the outer
boundaries with zero flow. Since the sweep is invertible, each
successful prefix is exact. A failure at the next letter means
some proposed letter there is wrong. Take the maximal successful
copy and append a literal at the mismatch. If any site has no
proposal take one literal instead.

For any represented prefix of the suffix history, individual
grammar queries give the last row, all ever-active sites and
terminal parity. Take the highest active site for the peak.
Replace the last output by the initial input for the parity.
A rank cut met somewhere exactly when **every** site strictly
between its two final positions was active somewhere. A cut
free throughout leaves a fixed right position and the preceding
site always empty. Conversely a site always empty separates
fixed masses, so the final cut it separates was free throughout.
This is the [activation identity](carry-return-activation.md#the-particle-and-site-ranges).
Thus there is no need to align the site grammars into a word of
rows or to list the contacts chronologically.

## Stopping an expensive query before it leaves the packed lap

A suffix predictor must only be charged where it is useful. For
example, running every right program to the end of the left
program's current time budget could create costly words after
an outer join. Make the first **unrepresented** right tick a
pending event, competing with the left program's next unresolved
event and the join itself.

Read a certified time by skipping whole completed links and
taking the last frame at or before the remaining time. If the
query ends between frames, read the left history recursively and
the local right predictor at the same age since the frame.
The latter supplies the peak and parity since this frame. There
is only one recursive call, at strictly smaller width.

To find the first pending event through a given horizon, skip
whole known links. If clipped inside a known cover or before the
latest frame, everything requested is already certified. Otherwise
use the latest frame and write h for the remaining horizon in
ticks after that frame.

1. If the right predictor has length r, look for a left event
   through \(\min(h,r+1)\) recursively. Take that event or,
   failing it, the right request at \(r+1\) if within h.
2. Up to but excluding this candidate, or through h if absent,
   both programs are certified. Use prefix peak queries and
   binary search for the first left hit of \(q-1\). An earlier
   hit makes the frame join the pending event.
3. At a candidate use a single isolated left sweep on its
   certified input to check the threshold on the tick itself.
   Give the join priority in a tie. Otherwise return the
   candidate unchanged, accounting for time offsets.

Commit only the final event selected from the full-width request.
For a join store the frame. For a suffix request perform just one
predictor round, even if its copy extends much farther. A later
join can ignore the extra letters. These rules prove the
certification invariant by induction on the stored events and,
within each search, on the recursive width. Before the selected
event all required programs supply correct inputs. A join needs
no prediction at its own tick. After the join, all earlier times
remain readable from the old frames. A predictor round likewise
never changes an old letter.

## Counting the charged events

Start at the packed root and use the
[usual doubled horizons](rank-merge.md#why-the-charge-is-on-the-packed-lap)
up to the remaining \(4^n\) bound. Stop at the next full-width
cover and repeat until the root is reached. All cuts meet at
that return, so no cover can skip it. The terminal parity over
these input intervals gives the [midpoint bit](counting-results.md).

Every selected inner event is strictly before all enclosing
joins, by the priority rule. Hence the selected event has an
actual occurrence as a prefix of the packed evolution. For
a new frame the first component has a free exterior from the
start of the cover, its internal cuts have all met, and the old
boundary has just met for the first time. Its row is a \(J_0\)
endpoint. So are the ends of the completed links. These and
the initial root are the only starts of nonsingleton histories.
This charges at most \(1+J_0\) keys with at most n frames each.

For a predictor on a frame of width c, a selected request at
age \(r+1\) sees cut c free through that output in a genuine
gap. The case \(c=1\) cannot request a round because the first
cut contacts on every output. Otherwise all cuts below c had
already met in this gap by the frame's birth. Hence **all r
earlier predicted outputs and the requested one** are in a
single tail. If the history has width \(w<n\), its exterior
cut w also stays free there. Particle \(w+1\) has a fixed
position, so truncation at w merely replaces a fixed terminal
interval of sites by zeros. The occupancy at each retained
site is exactly its original word on this interval.

Apply this argument to the **last selected round** on each
frame. The earlier words are prefixes of one actual isolated
trajectory even if previous rounds were requested in different
occurrences of the same key. Thus their individual occupancy
factor ratios are at most B. The next-support annotation costs
at most a constant factor by the
[local recovery rule](local-history.md#1-enough-local-information),
read backwards. The [median proposal analysis](local-history.md#why-the-median-limits-the-number-of-mistakes)
now bounds all preceding rounds by \(\operatorname{poly}(n,B)\).
The last round costs only one more step of the same grammar
operations. Its length can at most double the earlier length
plus one. No growth assumption is needed on its excess outputs.

Each event search uses polynomially many reads along a chain of
strictly decreasing widths, with logarithmic length and power
searches. All lengths have \(O(n)\) bits. The [tests](rank_gap_queries_tests.py)
check arbitrary isolated suffixes against literal sweeps, a
compressed query over \(2^{35}\) laps and the packed counts and
frame contents through width 23.

## Compiling every global site history

The same polynomial bound holds for constructing n binary
concatenation grammars, one per site, on **all ordinary outputs**
1 through p. This gives
\[
               D_{\rm sites}\le\operatorname{poly}(n,M,B)
\]
for the maximum individual occupancy factor ratio. Indeed
each length-k factor for \(k>1\) crosses a join in a smallest
containing rule, costing at most k starts per rule. The
[inverse site criterion](local-history.md) omits the root and
reverses the order, which can only reduce the factor counts.

The implementation returns one shared grammar and the n roots.
Read the column of site i at zero-based offset t with
`words.at(roots[i], t)`. Here is the construction.

* Emit a vector of w grammar roots for the w sites of a prefix
  request. Known whole links are combined by the same powers
  as for durations, concatenating independently at each site.
* Within a link use the frames in order. At a join append the
  literal occupancy of the recorded row. On an interval of
  free outputs in a frame, use the smaller left prefix request
  for sites strictly below q, padding with constant zeros as
  needed. At and above q use the right predictor grammars
  restricted to that duration, deleting the support annotation.
  The rank boundary stays free, so this splice uses a **fixed
  site cutoff** throughout the interval. A partial interval
  uses exactly the same rule with its shorter duration.
* Memoize powers and requests by starting row and duration.
  Every whole interval between consecutive frames asks for
  just one fixed smaller prefix request, regardless of how often
  a longer request traverses it. These calls and the initial
  query give polynomially many starts. After the whole links
  and these fixed intervals, each request can have only one
  partially used interval. Its extra call has strictly smaller
  width. Hence each start adds at most n calls along such a
  chain. Copying the reachable rules of the suffix predictors
  into the shared grammar also takes polynomial work.

The tests compare every emitted site at every output through
width 23 with the direct rank evolution.

    python3 -m unittest rank_gap_queries_tests
