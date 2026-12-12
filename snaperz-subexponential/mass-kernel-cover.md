# The exact descending contact clock from the mass before a marker

A [descending cover](rank-release-images.md) in a particle range has
a direct clock in the [stopped prefix](peak-gap-code.md). At each site
visited by its marker there is at most one interval requiring a split
in the [recursive algorithm](rank-cover.md). Its length is the free
part of a wall run after subtracting any particles still available
from the starting pile. This holds on arbitrary isolated ranges and
also gives a finite-cover test on their autonomous cycles.

Use one-based ranks, zero-based sites and contact on the **output**
of a sweep. Choose cuts a through j-1 with a < j. Beginning at
rank j, scan down one cut at each first contact, stopping on reaching
rank a. Start a stopped marker at the position of j. Write c(t)
for the number of particles strictly before the marker after t sweeps.
The time to reach a is

    max(j-a, min {t >= 0 : c(t) < a}).                        (1)

Use infinity for an empty set. All choices of a have the same
c(t), which uses only the input prefix strictly before the marker.
On a stopped basin row, scanning the whole band of w particles
takes exactly max(w-1,T), with T the stopped time to the head.

## The accumulated mass

Let m(t) be the current tracked rank, continuing to rank one and
then leaving it there. It lies on the marker. In a sweep from a
positive marked site, the earlier prefix is first swept internally.
Depending on its final particle count at the adjacent site, one
of three things happens.

* At one, a pull brings the whole marked pile left. It joins that
  singleton. The marker drops and c decreases by one.
* At two or more, the adjacent site sends one unit to the marked
  pile. The marker stays and c decreases by one.
* At zero, the marker stays and c is unchanged.

At the first site use the third rule. This is precisely the stopped
prefix update even when the ordinary sweep changes the size of the
marked pile. In either of the first two cases a tracked rank m>1
has contact with m-1, which remains at the updated marker. Indeed
at most the last unit of the enlarged pile can leave to the right.
In the last case there is contact exactly if m-1 already belonged to
that pile. Otherwise a vacant site separates the tracked unit from
its predecessor. This proves the marker assertion by induction and
gives

    m(t+1) = max(m(t)-1, 1+c(t+1))
           = max(j-t-1, 1+c(t+1)).

For the second equality use c(t+1) >= c(t)-1. Formula (1) follows.

## Grouping the waits

While at a given site the marker sees a run of pushes, a run of
idle ticks and a pull, allowing either run to be empty. Once the
adjacent site has swept to zero, its next positive effective count
can only be one, from a single push on its left. This proves the
order even if the marked site was occupied before the scan started.
An infinite wait has a final infinite idle run. These are the
positive portions of the [wall intervals](wall-cut.md), possibly
entered part way through.

Initially put e = j-1-c(0), the number of additional particles of
rank below j in its pile. Pushes and pulls leave the remaining e
unchanged while scanning. For a finite idle run of length g, the
first min(e,g) ticks have contact, then the remaining max(g-e,0)
ticks are free on the current cut. Set e to max(e-g,0). In
particular, **after the first free tick every subsequent idle
tick is free** until the cover ends. Stop as soon as the required
number of contacts has been served. If a positive free stretch
is followed by a pull, the one split ending in that pull is
precisely the one called for in the descending algorithm.

For a full scan, the accumulated number of free ticks is the
excess of T over w-1, truncated below at zero. Equivalently, if
the prefix starts with mass c and takes T ticks to erase, it has
exactly T-c idle ticks. Up to w-1-c of them can be served directly.
The remaining ticks are in the grouped waits.

## The central particles are in a single stopped basin block

Decompose a normalized isolated row at all sites that remain empty
under its **isolated** ordinary cycle. Use enough trailing zeros for
the rank bound in [recursive covers](rank-cover.md). Such sites
separate independent [blocks](periodic-tree.md). A scan from j
to a finishes exactly when these two particles belong to the same
block.

Indeed a permanent hole between their starting positions cannot
be crossed. Conversely, if the marker settles above the first site,
eventually no more pulls or pushes reach it, since c is finite.
The preceding site then stays empty and hence is permanent by
periodicity. Its right neighbor is the first site of the block
containing j. The limiting c is therefore precisely the mass of
the earlier blocks. Now apply (1).

In particular, for a range of width w counted by N(b,r), the block
containing ranks b through w-b+1 belongs after padding or trimming
to the stopped root basin. This strengthens the Catalan block
condition. Its mass is at least w-2b+2. Permanent holes here refer
to the range evolved on its own, so the condition applies even if
the packed trajectory has no permanent holes. The test only decides
whether a cover exists for unlimited isolated evolution. The two
exterior cuts and the remaining horizon can still clip it.

## A virtual rank recovers erasure

Append one particle at site n to a Catalan input of width n.
Scan from j=n+1 to a=1. The input before the marker is balanced.
In each step its internal terminal count is at most one, so only
idle ticks and drops occur. The prefix erases in the usual sense
by sweeping and deleting a positive terminal site. Thus c(t) is
its remaining width, and (1) gives the full erasure clock H,
including infinity. The first cut simply waits for the first
positive terminal observation of the original input. The prefix
calculation agrees through that observation because the virtual
particle can only affect the final gate there.

This identifies the first same-width search in an
[erasure completion](erasure-completion-counter.md). The virtual
cut leaves all n real particles on its left. It cannot be charged
as a depth-reducing split. Neither this identity nor the stopped
basin test gives a sparsity bound for repeated covers.

## Checks

The [literal calculator](mass_kernel_cover.py) uses one stopped
prefix for every lower endpoint. It stores visited prefixes within
each group to certify permanent stalls. A long idle run still has
linear cost in its length. Run

    python -m unittest mass_kernel_cover_test

The comparisons include all ordered lists of up to six particles
on six sites, all Catalan rows through width eight, every starting
rank, and direct erasure with cycle detection.
