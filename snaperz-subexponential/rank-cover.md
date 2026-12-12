# Recursive counting from contacts on the packed lap

One can charge the construction of the [adaptive rank jumps](rank-release-adaptive.md)
to a statistic of the packed orbit itself, including all searches on both
sides of a free cut. This gives an exact [counter](rank_cover.py) with
a subexponential cost **conditional** on a sparsity bound.

Number particles from one and sites from zero. A contact across cut i
means the gap from particle i to i+1 is zero or one **after** a sweep.
A free cut has gap at least two.

Fix an integer b between 1 and n. For a contiguous range of w particles,
normalize its positions by subtracting the first position. Consider a
nonempty interval of ticks on the packed lap with these properties.

1. Both exterior cuts of this range, when present, are free throughout.
2. Every internal cut leaving at least b particles on each side has
   a contact somewhere in the interval.

For this fixed range, pack disjoint intervals with **different normalized
rows at their starts**. Take the maximum size over all packings and all
ranges of width at least 2b. Call this number M_b, with zero for an
empty maximum. Tick intervals are contained in the first lap from the
packed root. The input of a tick is the state before that sweep.

**Bound.** With a fresh table the bit cost of computing the packed
period and physical pulse count is at most

    poly(n) exp(O((n/b) log(b+1))) (1 + binom(n+2b,2b) + M_b).

In particular, it suffices to have M_b = exp(o(n)) for some b tending
to infinity with b=o(n). There is no need to know b in advance.
Interleaving the counters for all b until one finishes costs a polynomial
factor. We have no such bound on M_b. A small number of full-width jumps
only controls one of the ranges in this test.

## Independent queries

A row is any nondecreasing list of sites starting at zero. Use the
[rank sweep](facilitated-sweep.md) with its first particle fixed and
no blocker beyond its last. The last site is bounded by

    max_i (x_i + w-i)

with one-based ranks, since a right move ends one site past the preceding
particle. A request on this row stops at a positive horizon, possibly
earlier at the first positive time the last site is at least a supplied
target. The packed request uses the test for last site zero and horizon
4^n, which suffices by the Catalan bound. Keep the parity of the number
of pre-sweep observations at each last site as a bit mask. The bit for
site n-1 determines [epsilon](counting-results.md) at n>1.

Suppose cut j is free on the next step. Put q equal to the first
site of the right part. The left request watches for last site at
least q-1. Before that hit the right head stays at q. The right
request therefore starts from the translated right row and watches
for the external target minus q. Omit the latter test for a root
request, a simple power or an unreachable target by the bound above.
Both requests have the original remaining horizon.

Take the earlier stop t. The two isolated rows evolve exactly up to
time t-1, by the rank gate. The left last particle cannot be blocked
while it is strictly below q. The right first particle with a free
gap is fixed. At t, reconstruct the full input from the two rows at
t-1 and do one full sweep. This is necessary even if both isolated
stops agree. Test the actual endpoint for the requested event. No
event was skipped. If the external event and horizon are still ahead,
the chosen cut has had a contact on this last tick.

For each span store the duration, rows just before and after the
last tick, the parity mask, and these facts about the **strictly
interior** observations.

* The union of the contact sets.
* The maximum last site and whether it ever equalled zero.

They compose by including the shared endpoint as an interior observation.
They combine across the independent parts by shifting masks by the
rank or site offset as appropriate. The chosen cut is absent from the
interior union. The final sweep contributes its input to the parity
mask, already included by the right request.

## Computing and reusing a cover

A cover ends as soon as every cut in the band b through w-b has
had a contact. For an empty band use one tick. In a request,
stop a cover early at the horizon or watched event. Take a trial
sweep. If it would complete the cover or end the request, use it.
Otherwise choose a still missing cut free on that sweep. Apply the
split above and remove all cuts now covered. There are at most w
splits in one cover attempt. Each child has size at most w-b.

A completed cover is determined by its starting row alone for
fixed b. Cache it under that row. No clipped cover enters the table.
At every request position first take the maximal safe sequence of
cached covers. A known span is safe if its duration fits and its
interior contains no target event. Check the final endpoint separately.

To do this without traversing all cached covers, retain powers of
two **in number of covers**. Construct a requested power only when
both halves are already available or can be combined from available
covers. Double until a missing or inadmissible span, then descend
by binary place values to find the maximal prefix. The safe lengths
are an initial interval. After this replay the request has ended
or must compute a missing cover or clip the last one. No concurrent
request adds entries during this lookup.

## Paying for the earlier of two stops

When a right target remains possible, either side could terminate
first. An isolated trajectory beyond that earlier time need not be
present on the packed orbit. The following interleaving avoids any
charge to such a trajectory.

Run both trials alternately by units of work until one returns a
duration t. Call that side A. Restart the other side B with horizon
t and let its duration be u.

* If u=t, keep A and the capped B. The discarded part of the original
  B costs at most the work of A plus one unit.
* If u<t, finish the original B too. It must return u. Recompute A
  with horizon u. Keep both versions of B and the shortened A. The
  first trial of A costs at most the original B plus one unit.

Thus at most three child requests are charged and each ends at the
true earlier time. For a split without a right target simply run
the left search and then a right power to that exact time. The
extra completion of B makes the accounting hold with a shared,
growing cache. In either case every charged child sees a genuine
slice of its parent on **all but possibly the last tick**.

The implementation yields at the start of a request iteration and
of each cover step. This counts every new cache row at least once.
A power lookup may fill many table cells in one unit. Charge these
separately over the entire run, including discarded trials. There
are O(n) power levels per cached row since all horizons are at most
4^n. Unsuccessful searches descend just one failed branch, with
any successful work on the way retained. Each power of two combines
at most 4^n covers of duration at most 4^n, so its counts have O(n)
bits. Row operations, stack transitions, arithmetic and ordered map
lookups cost polynomially many bit operations per unit or new cell.
This global charge keeps the interleaving valid without assuming
one power construction is cheap.

## Counting the charged tree

Keep the requests specified by the interleaving rule. Every local
unit costs at most a constant factor extra per ancestor to pay for
discarded work. The depth is at most n/b. In a charged request all
observations before its last tick agree with a contiguous slice
of the packed trajectory up to translation. The two exterior cuts
of the slice are free during those interior ticks. Both assertions
follow by induction from the split, including when a right part
has several separated components.

In each request charge its last attempted cover separately, whether
it was completed or clipped. Every earlier newly computed cover is
a witness for the two conditions above, since even its final tick
is strictly before the request end. Code a request at depth d by
the choices among the at most three charged children at each of
its ancestor splits. Use the same three labels again for each
successive split of a parent. For any one such code the request
intervals are disjoint in time, and the calls run sequentially.
Indeed two paths with the same code must first diverge at different
successive splits of one request. For a fixed range and code the
newly computed covers before the last attempt therefore have
distinct starting rows. A repeated row would be replayed, since
this whole cover fits before the stop. This argument also handles
cache entries created by trials that were subsequently discarded.

At each depth the number of these earlier attempts is consequently
at most

    3^d n² (M_b + binom(n+2b,2b)).

The binomial bounds the number of normalized rows when w<2b by
stars and bars. The n² allows all contiguous ranges.

It remains to pay for last attempts and the requests they spawn.
In any one attempted cover each cut can be chosen only once. Thus
for each child size v there are at most two contributing cuts,
v and w-v, giving at most six charged requests of that size. Start
a chain at the root or at any already counted earlier attempt.
Follow child requests through their last attempts. At depth l of
such a chain the successive widths decrease by at least b. There
are at most

    6^l binom(n,l)

choices, including the choices of width. Sum for 0 <= l <= n/b.
Using binom(n,l) <= (en/l)^l gives the stated exponential factor,
which also absorbs the factors constant to the power n/b from
interleaving and coding. The local work of a request is polynomial
per attempted cover plus a polynomial for its final replay. This
proves the bound, with preprocessing included.

## Reproduction

    from rank_cover import Cover
    table = Cover(4)
    print(table.packed(50))
    print(len(table.cache), sum(map(len, table.cache.values())))
    print(table.work)

These cold runs use b=4. Cache sizes include speculative work.
The sweep column includes trial sweeps and the joins of split
intervals, on rows of different lengths.

| Width | Period | Cached rows | Power entries including covers | Sweeps |
|---:|---:|---:|---:|---:|
| 28 | 7520 | 645 | 2450 | 1803 |
| 31 | 115318 | 25416 | 61935 | 57675 |
| 35 | 201661 | 49416 | 137964 | 117703 |
| 40 | 21606 | 4783 | 11275 | 15805 |
| 50 | 439822 | 63580 | 346409 | 328973 |
| 69 | 1125011 | 150385 | 860034 | 839243 |

Run `python3 -m unittest test_rank_cover` for direct comparisons on all
Catalan rows through seven particles, non-Catalan slices, complete
cached covers and powers, a horizon larger than 2^1100, and four
margin choices on packed laps through width 28.
