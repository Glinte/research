# Active rank gates separated by position

The [verifier](mass_kernel_positions.py) separates the [active
events](mass-kernel-events.md) by particle position. It checks the
motion, all interleavings, the endpoint and optionally the absence of
an earlier return, in polynomial time in n, the sizes of the supplied
concatenation grammars and the bit length of the requested duration.
The words carry no elapsed times.

Let V be the maximum of one and all ratios d/k over these individual
words for the first p-1 sweeps, with d the number of distinct length-k
substrings. **The packed period, midpoint bit and pulse count can be
computed from n alone in poly(n,V) bit operations.** The growth of V
remains open.

    from mass_kernel_positions import PositionHistories
    print(PositionHistories().packed(13))

## What is supplied

Number particles from one, positions from zero and cuts from 1 to n-1.
Write x and y for the input and output positions in a sweep. A cut i
is active if y[i+1]-y[i] is at most one. On such a tick let p and q be
the preceding and following active cuts with sentinels 0 and n, and let
resume indicate that i was previously inactive. Use the same motions
U, D, J as in the [gate table](mass-kernel-events.md#checking-the-physical-motions).

On any row define the route from i to be q and the position of particle
q, omitting the position for q=n. Here q uses the active cuts of that row
whether or not i itself is active. When q>i+1, include one more field,
the position of particle i+2 minus one, called the base. While i is
inactive its route stays unchanged. Indeed i+1 cannot change activity,
and if it is inactive the same holds at i+2 and so on through q. The
particles supplying the fields are stationary on these ticks.

An active event at i emits three letters on separate words.

* At site z=x[i+1] record the motion of particle i+1, whether p=i-1,
  the resume bit and the input and output routes from i.
* At edge r=y[i] record this same motion and resume bit, and the motion
  of particle i, using F if p<i-1 or i=1. Call this the parent motion.
* At the same r keep a separate source word with p and a pair of sites.
  For p=i-1 use (r,r). Otherwise use (x[p+1], y[p+1]).

The index r is the lower endpoint of the step from x[i+1] to y[i+1],
including a stay at that same site. The interaction h -> j means p=h
at j and q=j at h. Its target position is the edge index r at j.

## Checks on a single cut

Take M>0 ticks at cut one. In increasing order of i, read as many
steps as have been routed to i, using the [line walk
reader](rank-history.md#reading-the-walks) on its site words from
zero. Reject a shortage. Route one count per output destination q<n.
The number of letters needed on the edge and source words at r is now
known, by counting U at r+1 and D or J at r. This also supplies all
the final particle positions, which must be sorted. Check the first
sweep explicitly.

On each site word, the previous departure determines the direction of
the latest arrival. U returns by D, D by U and J immediately by J.
The first arrival above zero is D. Include a virtual visit to the final
position, with its input route and inactivity determined by the endpoint
row. For each directed step including stays, compare the output routes
at all departures by this step with the input routes at all corresponding
arrivals. The latter are read using successive visits at the destination.
This certifies the route across every intervening wait.

Apply the gate table to the site words. A resume requires arrival by D.
As in the original verifier the current motion, arrival direction, left
adjacency and resume determine the parent motion. On opening a skip of
i+1, require U and set the base to the departure position. During the
skip allow only U and D, with unchanged route and output strictly below
the base. Require D back to that base to close it. A route to i+1<n
must carry the actual output position y[i+1]. Forbid J at the last cut.

Compare the edge words in two projections against the site calculation,
using U at r+1 and the other motions at r. Each D must be followed by
its matching U before another D or J on this edge, and every U must be
preceded by D. A final unmatched D occurs exactly when the endpoint
exceeds r. Thus these two projections have only one possible merge.
For i>1 check that the source entries with p=i-1 correspond exactly to
parent motions other than F. Require the first source at each r to be
direct, p=i-1, and forbid a decrease in p by more than one from one
entry to the next.

## Matching the cuts

Induct in increasing j as in the [active event proof](mass-kernel-events.md#why-the-projected-matches-have-the-right-order).
The lower cuts have known chronological events including their positions,
motions and following gaps. An event has a following gap when its next
active event has resume set, or the cut ends inactive. Read that mark
at the arrival site.

When h+1 goes inactive, h switches from a route to h+1 to a farther
route. Compare the new destination and target with those of the previous
event at h+1 marked with a following gap. Match separately at each old
position z of particle h+1, using arrival position z+1 at h+1. These
are the same lists in order because the gap before the switch was one.
This comparison works also for an unfinished gap at the end.
While skipping h+1 the farther route stays fixed.

Consequently, to recover the active ticks at j, take the last route at
j-1 at each tick, including any current event. For any lower h linked
to j across inactive cuts the switch comparisons propagate this same
destination and target across the intervening cuts. This identifies
all the incoming links and their chronological order from the lower
cuts. The task is to verify the proposed source words.

### Recovering one source word

Fix a target position r. Changes of target require a direct entry,
since only an active j-1 can move particle j. Thus the usual drop bound
on p applies on each separate source word, including its initial direct
entry. The events with p=j-1 can be checked in order at r. Compare their
parent motions to the arrivals at r of particle j on direct links to j.
At each D arrival compare also the resume bit with whether the route
before D skipped j. All other arrivals forbid resume by the gate table.

For each h -> j compare the following-gap mark at h with the condition
that the next source at r has p=h-1. Missing successors give false.
Match separately at each output position of particle h+1, using r
itself for direct links. Indeed if h goes inactive immediately afterwards
the link becomes h-1 -> j with unchanged target. A change of target
before the next entry here would instead force that entry to be direct.

Now descend from the direct entries. Assume all entries p>h have been
matched in order at r, with h<j-1. In their gaps insert the entries
p=h to obtain the projection p>=h.

* A nonempty insertion follows exactly a p=h+1 entry with a following
  gap at h+1. The drop bound and the gap comparison force this. Its
  first old site is the preceding source's new site minus one. Indeed
  particle h+2 is one site above particle h+1 when h+1 goes inactive.
* Within such an insertion each old site is the previous new site.
  Between successive h events only smaller predecessors were removed,
  so particle h+1 stayed fixed.
* For each old site compare the ordered list of new sites and first
  markers to the links h -> j on the departure word there with target r.
  The first marker says the preceding route went to h+1. For each new
  site compare the last markers to the arrivals there. The last marker
  says the next active event at h goes to h+1 or there is no such
  event. This is precisely when this skip of h+1 ends or is truncated.

These are checks by adjacent letters in the filtered source word and
the indicated site words. They force each insertion in order. Given the
first old site, the next unused projected entry there fixes the new
site. The next unused arrival at that new site fixes whether to stop.
Induction on inserted entries gives the same ordinal on every site word
as in the actual chronology. Hence each insertion is unique. The
following-gap comparison at the newly matched entries then suffices for
the next descent. Counts routed to j allow the implementation to check
only requested links, since these exhaust all transmissions.

### Recovering the order across target positions

There is a second interleaving to justify. The line walk at j fixes a
sequence of edge indices, while the events at smaller cuts independently
determine the target positions at every active tick of j. They agree.

For a given event at r the **preceding** edge index is r minus the
parent displacement, except that a resume has preceding index r. Use
zero displacement for F and J and take the initial index to be zero.
This follows on the lower side because a wait at j is one excursion
of particle j returning to the site where it started. On the site
walk at j it follows directly from the gate table. For example, on
resume the arrival is D, the departure U, and both steps use edge r.

Both orders thus use identical lists of preceding indices at each
target r. This determines the last index by counting transitions
into and out of each index, starting at zero. From the last index
read each list backwards to recover the entire order uniquely.
This proves the missing interleaving. The adjacent gate checks and
excursion checks now have their physical meaning, completing the
induction.

All tests use counts, slices and equality of filtered words with at
most adjacent-letter projections. The [grammar operations](local_history_words.py)
give the polynomial cost claimed above. The last particle is at zero
exactly at a return. Each return before M gives a further active
departure from zero on the next tick, and a return at M is visible
in the endpoint.

## Counting and comparison to rank endpoints

The [online prediction argument](mass-kernel-events.md#discovering-the-words)
applies without change. Keep one predictor per word. The edge and
source words of cut one at r=0 each receive a letter at every tick.
Use these two words for the time cap on each proposed copy, and test
all the words with the verifier above. A new site requiring its first
letter always needs a literal tick. There are only O(n²) words. The
phrase bound gives polynomial cost in n and V for discovery, and the
midpoint position follows by reading the known words again.

In fact V <= poly(n,J) for the [rank endpoint count](rank-merge.md).
Use the [grammar argument for active events](mass-kernel-events.md#why-rank-decompositions-suffice)
at each node of a decomposition in time and rank. Keep the last active
cut on each tick with the old and new positions of the particle that it
moves. Allow null neighbors, treating them as nonadjacent. Use a missing
field for a base that refers outside the node.

For a split across a free cut c the first active cut j on the right, if
present, is fixed. So is the position r of particle j since j-1 is
inactive. Thus **one entire source word**, at j and r, becomes the
left child's last-active word. No other source word changes. The edge
letters stay unchanged. On the left the output routes formerly pointing
outside now have fixed replacements for the destination and target.
The only missing base, at c-1, becomes the position of particle c+1
minus one, another constant. These replacements work also for the
input routes after the first sweep. The first input may have c active,
so patch the site letters on that first sweep directly.

Translations of ranks and positions, constant substitutions in missing
fields and restoration of the outer sentinels require only polynomially
many variants of each grammar rule. Time concatenation, restriction
and first-sweep patches use joins and slices. Thus a decomposition of
size S gives grammars of size poly(n,S). The rank merge construction
and the bound on substrings crossing grammar joins give the claim.

Run `python -m unittest mass_kernel_positions_test` for direct counts,
prefix and corruption checks and a test with 2^31 concatenated laps.

## Measurements

The [literal scanner](local_history_measure.cpp) measures the original
three active words with `--gates` and the site, edge and source words
with `--active`. Both accept n>=2, an optional cap on nonreturning
sweeps and an optional one-based cut after the cap. The unsplit words
use a dummy position zero. The [scanner tests](test_local_history_measure.py)
compare each maximum to explicit sets of substrings.

    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/snaperz-words
    /tmp/snaperz-words --gates 69
    /tmp/snaperz-words --active 69
    /tmp/snaperz-words --active 69 100000 31

These are complete nonreturning prefixes. The Y column gives the cut
and largest d/k among the three unsplit words, attained by the motion
word in these examples. The remaining columns give (cut, position) and
d/k for each split track. V is the largest of the three ratios.

| n | Y | Site | Edge | Source |
|---:|---:|---:|---:|---:|
| 21 | 11 · 317/10 | (13,10) 70/4 | (9,8) 190/14 | (20,19) 36/1 |
| 28 | 21 · 507/11 | (21,18) 244/9 | (17,16) 546/25 | (21,18) 34/1 |
| 31 | 25 · 22974/12 | (25,22) 5782/7 | (17,16) 31321/51 | (29,27) 2642/14 |
| 35 | 26 · 45306/13 | (25,22) 9853/8 | (17,16) 57704/55 | (32,30) 6998/13 |
| 40 | 29 · 6516/15 | (27,22) 1099/8 | (27,22) 1132/13 | (39,34) 1300/16 |
| 50 | 33 · 146347/24 | (31,24) 24845/12 | (17,16) 165012/113 | (43,42) 22472/27 |
| 69 | 33 · 288982/25 | (31,24) 40870/12 | (17,16) 283401/101 | (31,24) 37645/41 |

These measurements leave the asymptotic comparison open.
