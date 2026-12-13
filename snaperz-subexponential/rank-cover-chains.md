# One sequence of jumps per isolated interval

The [repeated-cover bound](rank-release-images.md) can be tested by
following **one** sequence of covers in each maximal time interval
where a particle range is isolated. The resulting number of distinct
rows is within a factor n of the count over all possible starting times.
This applies separately to greedy contacts, descending contacts and
[descending rises](rank-release-order.md).

Fix a range of width w at least 2b and let h = w-2b+1 be the number of
cuts in its band. Use phases 0 through p of a single packed lap. In a
maximal interval with both exterior cuts free on ticks L+1 through U,
let F(t) be the end of the first cover starting at phase t. Leave F(t)
undefined when it would exceed U. Form one chain

    g_0 = L,    g_(k+1) = F(g_k)

until the last defined phase g_D. For r >= 1 keep the points with
r <= k <= D-r-1. Let G be the number of different normalized rows at
these points, pooling all such intervals for the fixed range. Let N
count the normalized rows in the repeated-cover theorem on this same
range. Then

    G <= N <= h G.

**Proof.** Each retained point already has the required r predecessors
and r+1 successors. Conversely take any origin t counted in N. Choose
its immediate predecessor u in the witnessing chain, so F(u)=t. The map
F is nondecreasing wherever defined and a cover fitting by U still fits
from an earlier start. This follows by taking the next event at each
cut, using a maximum for greedy covers or composition for ordered ones.
Hence g_(r-1) <= u. There is a first g_k strictly greater than u, since
whenever g_j <= u the next g_(j+1) exists and is at most t. Thus

    k >= r,    g_(k-1) <= u < g_k <= t.

The r+1 successors of t ensure at least r+1 successors of g_k. Its
normalized row is therefore counted in G.

For an ordered cover, record the first cut of the scan from u whose
selected event occurs at or after g_k. The earlier selected events were
strictly before g_k. The recorded cut uses its first event **at or
after** g_k, and the remaining cuts use their first strictly later
events in order. All these events and the final row at t are determined
by the normalized row at g_k and the recorded cut. The event at g_k
itself is readable from the output gap there. The remainder is isolated
through t and translation commutes with the rank sweep. For a greedy
cover record a cut attaining the latest first contact from u. Its first
contact at or after g_k occurs exactly at t. This also takes only one of
h choices per normalized row, proving the upper bound.

Write G(b,r) for the maximum G over ranges. The links out of the retained
points give disjoint intervals after taking one witness for each row.
Thus, for the original packing count M_b,

    G(b,r) <= min(M_b, N(b,r)) <= n G(b,r).

Consequently the existing recursive counter has bit cost at most

    poly(n) exp(O((n/b) log((b+1)(r+1))))
        (1 + binom(n+2b,2b) + G(b,r)).

It suffices to prove G(b,r) = exp(o(n)) for some b tending to infinity
with b=o(n) and log(r+1)=o(b). This remains open. The counting algorithm
does not have to compute G or supply the chains.

## Streaming measurement

The [C++ scan](rank_cover_chains.cpp) measures descending rises on a
literal lap. It reads a width, a margin, a maximum r and optionally a
tick cap. Each output row gives a half-open range of zero-based particle
indices, the largest D there and its G for successive powers of two.
A capped scan reports only the measured prefix. The width limit of 256
allows an exact byte per internal gap.

    g++ -O3 -std=c++17 rank_cover_chains.cpp -o /tmp/snaperz-chains
    /tmp/snaperz-chains 40 3 1024
    python3 -m unittest test_rank_cover_chains

Only ranges whose exteriors are free are processed on a tick. The last
tick processed detects a new interval. When the k-th link finishes,
the point with index k-r-1 has just acquired r+1 successors. If k >= 2r+1
it also has enough predecessors. A rolling list of row identifiers lets
the scan update the best certified r for each gap string. The tests
compare all ranges against explicit links and the full image counts,
including cutoffs inside a lap.

## Complete laps

The margin here is b=3. The second column after the period gives one
range attaining the maximum at r=1, in the scan's zero-based convention.
The later columns take new maxima over all eligible ranges.

| n | Period | G(3,1) | Range | G(3,4) | G(3,32) | G(3,1024) |
|---:|---:|---:|:---|---:|---:|---:|
| 28 | 7520 | 27 | [16,28) | 23 | 0 | 0 |
| 31 | 115318 | 1129 | [16,31) | 740 | 109 | 0 |
| 34 | 8920 | 13 | [16,32) | 8 | 2 | 0 |
| 35 | 201661 | 738 | [16,35) | 289 | 101 | 0 |
| 40 | 21606 | 97 | [16,40) | 24 | 6 | 0 |
| 47 | 21589350 | 21480 | [16,34) | 9196 | 9140 | 7156 |
| 49 | 94695837 | 84533 | [16,35) | 34113 | 34057 | 32073 |
| 50 | 439822 | 918 | [16,42) | 204 | 62 | 2 |
| 66 | 74828050 | 38205 | [16,42) | 9855 | 7023 | 5039 |
| 69 | 1125011 | 1040 | [16,42) | 212 | 78 | 8 |
| 70 | 72898596 | 18454 | [16,40) | 5251 | 5139 | 1171 |
| 80 | 55206952 | 19875 | [16,42) | 4925 | 2144 | 93 |

At full width there is just one chain, and the inputs on the first
lap are distinct. Its contribution is exactly max(0,D-2r). At widths
47 and 49 the chain lengths are 9204 and 34121. They account for the
entire maxima at r=4,32,1024. At width 70 the full chain has only seven
links. The first 66 particles give 1171 distinct rows at r=1024, even
though their longest single chain has only 3066 links. Multiple
intervals with the same free boundary can contribute different rows.
The table uses fixed b and r and supplies no asymptotic estimate.
