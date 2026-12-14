# Can the native shift occur in a packed window limit?

Consider the [native collision code](rank-native-collision.md).
On some **packed** laps one edge follows the code for thousands
of ticks. The long matches can come from simple repetition.
Here is a test of a more specific requirement for the entropy
obstruction in [short windows](rank-spread-code.md#the-linear-time-case).

## A switched pair of slots

Use the four collision word pairs in the code table.
A slot consists of a full 24-tick word. Place two consecutive
slots on one edge, encoding **different** bits in the same row r.
Repeat this reading to the right, advancing the row by one modulo
four, retaining the bits and delaying both starts by one tick
except for an eleven-tick delay from row three to row zero. A
width-d occurrence has this form on d consecutive edges. Only
unmarked collision bits are tested.

Suppose a subsequential stationary limit of sampled packed
windows, as in the [short-window proof](rank-spread-code.md#a-stationary-limit-of-packed-windows),
assigns probability \(\alpha>0\) to the space-time collision
field belonging to the code, allowing any message and both
origin shifts. Suppose the conditional single-edge entropy
rate there is \(a>0\) bits per tick. Then **for every fixed d**,
the limiting probability of a width-d occurrence starting
at the sampled origin is at least
\[
           \frac{\alpha}{24}\,H_2^{-1}(24a)>0 ,
\]
where \(H_2^{-1}\) takes values in \([0,1/2]\).
Thus uniformly bounding the widths of such occurrences, or
making their frequency negligible on the sampled windows
at some fixed d, would rule out this source of entropy.
The bound applies to each fixed d as the lap sizes tend
to infinity.

Indeed membership in the code is a closed shift-invariant
condition, so the conditional law is stationary. On this
event the phase \((r,i)\) is recoverable from a single
edge and advances by one tick under time shift, with r
unchanged. Conditional on r, i is uniform. At phase \(i=0\)
let p be the probability of a letter switch, averaged over
r. At any i, the sequence read at the next slot boundary
has the same law as at phase zero by stationarity. To encode
a long reading, give the phase, one initial bit and the
successive switch indicators. Each indicator has entropy
at most \(H_2(p)\) on average over the phases, by concavity.
Hence \(24a\le H_2(p)\). A switch at phase zero gives the
required occurrence at every d. The test only asks about
finitely many bits for fixed d, so its probabilities pass
to the limit. Wrapping around a lap or exceeding a spatial
boundary can be discarded at a cost tending to zero.

## Packed measurements

Use time zero at the root on the inverse lap. Exclude
wraparound. Edges j are between sites j and \(j+1\)
numbered from one. The [scanner](rank-native-census.cpp)
reports one line per **final** code row, with the following
independent statistics.

* `hits` counts occurrences of any legal length-24 factor
  in this row, including those starting inside a slot.
* `length` is the longest legal reading of at least
  24 ticks at any edge, or zero when absent. Also report
  the first witness by time, then edge.
* `changes` is the largest number of bit switches among
  the complete slots of any such reading.
* `aligned` is the maximum width for a single aligned
  slot. `changed` is the maximum width for a switched pair.

Here are selected results, maximizing over the four rows
except for the length columns.

| n | period | length r=0 | length r≠0 | changes | aligned | changed |
|--:|--:|--:|--:|--:|--:|--:|
| 26 | 4692 | 60 | 37 | 0 | 4 | 0 |
| 36 | 37586 | 70 | 32 | 1 | 4 | 1 |
| 50 | 439822 | 470 | 66 | 2 | 5 | 1 |
| 54 | 5194040 | 527 | 102 | 2 | 8 | 1 |
| 58 | 7763970 | 492 | 80 | 3 | 8 | 4 |
| 60 | 7640708 | 492 | 460 | 2 | 5 | 1 |
| 62 | 4745984 | 1484 | 76 | 2 | 5 | 1 |
| 64 | 22789768 | 4606 | 462 | 2 | 8 | 2 |
| 68 | 17303838 | 1264 | 480 | 2 | 8 | 4 |
| 72 | 3778640 | 470 | 134 | 2 | 8 | 1 |
| 74 | 9950336 | 1141 | 466 | 3 | 8 | 2 |
| 78 | 15711120 | 1358 | 468 | 3 | 9 | 4 |

Across all even widths 2 through 64 and 68, 72, 74, 78,
a switched pair spans at most four edges. Even at width 64,
where edge 46 follows row zero for 4,606 ticks starting at
4,741,657, each legal reading has at most two switches.
These measurements leave open the asymptotic behavior and
any other possible sources of positive entropy.

**Method.** Store all 224 length-24 factors in a table.
A longer word is legal exactly when all its length-24 factors
are. Consecutive hits have the same row and successive
phases by uniqueness on the 23 bits in common. Each
whole or partial slot fits into one of the checked factors,
and the slot choices are independent. Thus run lengths
and switch counts need only the current run at each edge.
At a complete slot, extend the width recorded at the preceding
edge with the required lag, row and bit. If 24 ticks earlier
the same edge had the same row and opposite bit, the width
of a switched pair is the smaller of these two widths.
This gives a single pass in \(O(nT)\) work for period T
and \(O(n)\) auxiliary words besides the fixed table.

    g++ -O3 -std=c++17 rank-native-census.cpp -o /tmp/native-census
    /tmp/native-census $(seq 2 2 64) 68 72 74 78
    python3 -m unittest test_rank_native_census

The test compares every field with a literal search on
reversed forward sweeps at even widths 2 through 26 and 36.
