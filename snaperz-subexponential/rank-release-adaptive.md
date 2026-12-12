# Choose the longest free interval over many ranks

Take the ordinary packed lap of width n and fix a minimum cut M
between 1 and n. For each tick read the **output** positions of
the particles. Cut m, with M <= m < n, is free if the gap from
rank m to rank m+1 is at least two. This is precisely letter F of
rank m+1 in the [release rule](peak-gap-release.md).

Allow a jump to consist of any number of consecutive free ticks
at a single cut and one final unrestricted tick. Allow a single
tick even when no cut is available. The [adaptive
counter](rank_release_adaptive.py) uses the **minimum possible
number of such jumps** from root to first return. It does so
without requiring an advance list of cuts or landing times.

    from rank_release_adaptive import Adaptive
    table = Adaptive()
    print(table.packed(50))
    print(len(table.arcs), len(table.passages), len(table.powers))

These are complete counts with M=1 and a fresh table at each width.
The arc column counts entries in the separate arc cache. Arcs called
inside a passage are already charged to that passage.

| n | Period | Terminal visits | Jumps | Arcs | Passages | Binary powers |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 7520 | 78 | 91 | 51 | 430 | 1203 |
| 35 | 201661 | 56320 | 270 | 669 | 63744 | 68640 |
| 40 | 21606 | 608 | 95 | 155 | 4530 | 19611 |
| 50 | 439822 | 71672 | 158 | 476 | 219887 | 36285 |
| 69 | 1125011 | 791548 | 80 | 101 | 577070 | 17787 |

## Optimal partition

Starting at a phase x, choose the cut with latest first nonfree tick,
taking the largest cut on ties. Jump through that tick. If every
candidate is already nonfree on the next tick, use one sweep. Every
cut is nonfree on the return to the packed root, so no jump can
overshoot the first return.

Each greedy interval contains at least one nonfree tick of every
candidate cut. Any competing partition must put a jump endpoint in
that interval. Otherwise the entire interval lies in the free part of
a single competing jump. Since the greedy intervals are disjoint, this
proves optimality. Equivalently one can count the jumps offline by
accumulating the union of nonfree cuts over successive ticks and
resetting the union every time it becomes the whole set.

## One jump from a row

One trial sweep lists all free cuts. At a listed cut m let q be the
input site of rank m+1. The rank gate gives q unchanged, since the
new gap is at least two. Split the input into the first m particles
padded to width m, called y, and the remaining physical sites from q
onwards, called z. The last occupied site of y is at most q-1.
Sites start at zero. Write A for ordinary sweep.

Find the first positive time t at which the last occupied site of
A^t y is at least q-1. Through tick t-1 the two systems evolve
independently. The lower system leaves at least one empty site
before q and the upper head stays positive. At tick t the rank gate
at m+1 is no longer free. Thus t is the desired time and must exist
on this packed trajectory. This calculation needs only the lower
row. For the winning cut use one inverse sweep to recover A^(t-1) y.
Take its first q sites followed by A^(t-1) z and sweep once to obtain
the next jump origin. The [parked power routine](peak-gap-passage.md)
gives the pre-sweep terminal visits on z through the free ticks.
Add the last entry of A^(t-1) z for the final tick.

## Finding a lower contact

The general query at width w starts with last site r and target
R >= r. It asks for the first positive time reaching at least R
and returns the whole lower row there. We use only finite queries.

* If R=r, take one D or a full F or U arc, as appropriate.
* If R>r and the final gap is at least two, drop the last singleton
  and solve the width w-1 query for target r-1. The singleton sits
  still until the final tick of this query, when it takes U. Use
  one inverse sweep to reconstruct the smaller row just before
  that tick, put the singleton back at r, and take its full U arc.
* If R>r and the final gap is zero, the next letter is D or U.
  Take one D or the full U arc.
* In every remaining strict rise to R the starting gap is one.
  Indeed the last tick of a primitive U arc is D. Such a row
  is a lift, so [strict passages](peak-gap-passage.md) handle the
  remaining levels one at a time. Use stride two whenever removing
  the last two singletons gives a native row and a valid paired
  lift. Stride one always suffices.

In the singleton case the smaller query is finite since the last
particle must first move to attain R. All the intermediate states
lie on the corresponding projections of the actual trajectory. This
also holds for each losing cut up to its own earlier landing.

## Work and surviving deficit

Let B be the greedy jump count, D the number of distinct passage
entries and Q the number of distinct parked power entries. Total
bit work is

    poly(n) (B + D + Q).

Indeed there are at most n trials per jump and at most n nested
singleton removals per trial. Each level asks for at most one arc
and n passage calls. This pays for all separate arc entries as well.
The passage and power tables have polynomial local work per distinct
key, including all preprocessing. The largest parked mass is n-M.
In particular Q <= poly(n) 4^(n-M).

For each passage key (v,s) at rank j, the lift occurs on a packed
projection and

    j - 1 - last(v) >= ceil((M-j)/2).

To see this, give a contact query at width w the lower bound
b=w-1-R on its opening deficit. Each singleton removal increases
b by at least one, because the new bound is w-1-r with r<R.
Each separate arc starts at deficit at least b, and the
[nested passage argument](terminal-projection-passages.md) applies
inside it. A passage called directly for a remaining strict rise
starts at deficit at least b+1, preserved by stripping the lift.
All its same-width descendants start no farther right than this
initial lift since the strict rise has yet to finish. Further drops
by at most two ranks again cost at least one unit of deficit. This
proves the bound since each initial trial has w >= M and b >= 0.

These bounds leave a large cost inside the jumps. At width 69, for
example, a small number of outer intervals coexists with more than
half a million distinct passage entries. A subexponential estimate
on the number of outer jumps alone would be insufficient.

Run `python -m unittest test_rank_release_adaptive` for direct landing
and visit comparisons from every packed phase through width 20,
all minimum cuts and checks of the passage projections through
width 22, and three larger sample counts.
