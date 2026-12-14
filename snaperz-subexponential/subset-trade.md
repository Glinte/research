# A shorter Boolean occupation with all the directed particle moves

Let n=16q+r with q≥1 and r=0,1,2. On the true packed lap of period
p there is a subset K of **p−264 distinct phases**, including the
root, with the following properties.

* For any two ranks, the joint histogram of their [prefix sets](subset-promotion.md)
  on K is unchanged by a sweep. One may include both adjacent prefix
  sets, the permutation value and particle position at each queried
  rank. Two arbitrary Dyck bits also work, as does a rank and a bit.
* At every gate, every diamond is crossed equally often in both
  directions on these sweeps. The count of each directed crossing
  has the same parity as on the complete lap. So does the visit
  count at each vertex and cover of the subset diagram.
* For **n≥32**, every staggered gate record on the actual lap
  still occurs on K, at least half as often. This includes the
  idle records. The sets of visited subsets, covers and directed
  particle moves are unchanged.
* The terminal count decreases by 0, 264, 132 respectively. Thus
  the correct midpoint bit is retained and at multiples of 16
  even the exact terminal count is retained.

Consequently minimizing Boolean occupation mass with these local
balance constraints can give a wrong period on infinitely many
widths, even with access to the true support of the moves and
perfect restriction to actual packed phases. This leaves the
ordered [visit-word methods](carry-return-profiles.md) open.
The observation here is by rank. The [width-28 trade](canonical-trade.md)
instead handles arbitrary pairs of physical occupancies.

[Certificate](subset_trade.py) · [Tests](test_subset_trade.py)

## Four deleted arcs

Count time s from the all-one phase, which is ordinary time
n−1 from the packed root. Delete the half-open intervals

    [63,161), [173,207), [231,265), [277,375).

Write B_s for the width-16 state at this time. For 0≤s≤435 the
full state is q identical copies of B_s followed by the width-r
all-one trajectory. Indeed B_s has last site zero throughout
1≤s≤435, so every boundary between these blocks is inert on the
given sweeps. These 436 rows are distinct and avoid the packed root,
as the [finite check](subset_trade.py) verifies in the first block.

The permutation on concatenated blocks is the direct sum of their
permutations. For one block use hexadecimal **zero-based** values.
Each of the eight endpoints has three pieces A,B,C as follows.

| Piece | 0 | 1 |
| --- | --- | --- |
| A |  f01234567 | 74301256f |
| B | e98d | 8ed9 |
| C | cba | abc |

In the order 000,001,...,111 the times are

    63, 161, 265, 231, 207, 173, 277, 375.

Thus starts have even bit sum and ends have odd bit sum. Every
piece contains the same set of values for either choice. Consequently
at each position both prefix sets, before and after the letter,
and the letter itself depend on one bit only. The particle position
is determined by the prefix sets since the depth is the tree depth
of the set just before the letter. Directly reading the Dyck words
gives the same property for the three ranges of bits of lengths
18,6,8. The implementation checks the entire record of each piece.

All endpoint times are odd so the final r cells are fixed at these
observations. For each of the three choices one may group the
associated data from **every** repeated block. Any function f of any
two groups takes the same histogram on starts as on ends, by toggling
the remaining bit. The sum of f(Ax)−f(x) over each deleted arc
telescopes to the endpoint difference. Thus both the removed and the
retained sets separately satisfy these balances. In particular
the removed set satisfies all [diamond balances](subset-promotion.md#exact-integral-coordinates-of-the-cover-counts).

Every deleted interval has even length. The terminal count on the
removed phases follows from the width-r trajectory and the
terminal zero of the repeated blocks. For the parity assertions the
certificate counts all staggered gate records on the deleted arcs
at width 16. Each occurs evenly often. Internal gates of repeated
blocks see the same records with constant shifts of the sets.
At a joining gate there is no move. The two-cell tail exchanges
its pair every tick, giving 132 of each orientation. Hence all
directed crossing counts change by even numbers. Every vertex
count also changes evenly by the width-16 check and the two
parity classes of the tail. The integral expansion of the cover
counts gives the same conclusion for each cover.

## Why no directed record disappears from width 32 on

Write S_i(t) for the subset of size i at time t from the packed
root. One has the exact palindrome

    S_i(t) = S_i(n−i−1−t).                                    (1)

Here is a direct proof. Reflect the trajectories with the stated
centers. At the gate of rank i on the tick from t to t+1 the data are

    S_(i−1)(t+1), S_i(t), S_i(t+1), S_(i+1)(t).

Under the reflection these are precisely the data of the tick from
n−i−2−t to n−i−1−t, with the middle two interchanged. The gate is an
involution so the reflected trajectories obey the same rule. They
start at the packed chain. Indeed on the expansion ramp at time
n−i−1 the subset at i is the i largest values. For example in
occupancies the head at that time is i+1, followed by n−i−1 ones
and zeros thereafter. This gives (1) by deterministic updates.

A tick at n−1+s in the deletion maps at gate i to −i−1−s.
All the reflected ticks lie outside the deletion if p≥2n+750.
Here a short [deletion-record check](subset_trade.py) suffices.
At 900 ticks the all-one erasure records at widths 32 and 64
coincide. Appending a singleton acts on these finite records by
one fixed [queue map](lazy-deletion-counting.md). Thus the records
repeat in width from 32 with period dividing 32. The maximum number
of deletions through tick 900 on these records is 39 and all
the eroders are still nonempty. Hence the erasure time is at
least n+861. The [ordinary lower bound](erasure-front-counterexample.md)
gives p≥2n+860.

Every removed occurrence therefore supplies a distinct retained
occurrence of its reverse at that gate. The removed counts of
opposite directions agree, and idle records are self-reversing.
This proves the half-frequency guarantee. The vertex and cover
histograms on the retained phases are unchanged at every intermediate
gate by the tree argument. Thus the same support conclusion holds
at the ordinary phases as well.
