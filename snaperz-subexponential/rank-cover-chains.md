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

## The choice of order does not change this criterion

**Theorem.** Suppose any of the three rules satisfies the sufficient
condition above. Then all three satisfy it. In fact one may increase b
to any B >= b with B=o(n) and log n=o(B), adjusting the required depth.
This compares the existence of sparsity bounds. A particular choice of
parameters can still make a large difference to the actual work.

Here is the quantitative statement. Use rule X at margin b and rule Y
at margin B, with 1 <= b <= B <= n/2. For r >= 1 there is an integer R
with

    log R = O(log n + (B/b) log((b+1)(r+1)))

such that the all-origin counts satisfy

    N_Y(B,R) <= binom(n+4B,4B)
              + n B² R binom(n+2B,2B) N_X(b,r).

Indeed, take B at least the ceiling of the square root of n if needed.
The displayed bound gives log R=o(B) under the original hypotheses.
Both binomials are exp(o(n)), and replacing N by G costs at most a
polynomial factor by the first theorem.

### Extracting a smaller range

Take a Y origin t counted at depth R on a range of width w. R links
lead into t with free exteriors. Use their successive time intervals
as units, called blocks here. Each has at least one contact at every
cut in the original B band. For w <= 4B the number of possible rows
already fits in the first binomial by counting nonnegative gaps with
sum at most n-1. Assume w > 4B.

During the extraction trim a particles on the left and d on the right,
always with a,d < B. Maintain isolation throughout a contiguous segment
of blocks. Relative to the original B band, the current b band has

    e = max(0,B-b-a),    f = max(0,B-b-d)

extra cuts at the left and right ends. We claim that S(e,f) available
blocks suffice to find an isolated subrange and a point counted by
N_X(b,r) in this segment. Put q=2r+1 and define

    S(e,f) = q (2n
                + sum_{j=b}^{e+b-1} S(max(0,e-j),f)
                + sum_{j=b}^{f+b-1} S(e,max(0,f-j))).

Use an empty sum when there are no extra cuts. Set R=S(B-b,B-b).

Schedule q successive attempts on the current range. Each attempts
one descending scan of contacts. Visit the extra cuts on the right,
the required part of the original band, then the extra cuts on the
left. Give each required original cut one whole block, taking at most
n blocks in total. Give an extra cut at distance j from its nearer
end the entire segment specified by its summand, measured in blocks.
Use disjoint consecutive segments in scan order. Leave n further
blocks at the end of each attempt.

* If an extra cut has no contact in its assigned segment, restrict
  to that segment and discard j particles up to that cut. The new
  exterior is free. The cut was outside the original B band, so the
  total trim at this end remains less than B. The summand supplies
  exactly the inductive budget. The number of extra cuts drops.
* Otherwise each attempt contains a strictly ordered contact sequence.
  Greedy contacts and descending contacts both finish by the end of
  that sequence. [Descending rises](rank-release-order.md) finish
  within a further n-1 ticks on this packed trajectory. This accounts
  for the reserved blocks. By monotonicity of the first-cover map,
  q complete X links from the beginning of the segment therefore fit.
  The point after link r has r preceding and r+1 following links there.

This proves the claim, including the case e=f=0.

### The cost of the extraction

Expand the recurrence for S. A path from (B-b,B-b) making u left
discards has left sizes at least b with total at most B-1. Conversely
any such ordered list works, since every nonfinal partial sum is at
most B-b-1. There are binom(B-1-(b-1)u,u) lists, by subtracting b
from each size. The right list obeys the same bound. There are
binom(u+v,u) interleavings with v right discards. Hence

    R <= 2n q sum_{k=0}^{floor(2B/b)} (2q)^k binom(2B,k).

Here we used binom(B,u) for each side's list bound, at most 2^k
interleavings, and summed over u+v=k. The binomial estimate
binom(2B,k) <= (2 exp(1) B/k)^k gives the claimed log R.

### Recovering the original row

Let s be the extracted time strictly before t. The two trim sizes
take at most B² choices. The normalized extracted row and at most
2B discarded gaps, including the gaps across the new exteriors,
recover the normalized original range at s. The gaps have total at
most n-1 and therefore take at most binom(n+2B,2B) values for fixed
trim sizes.

To recover t from s, use the first original Y block whose endpoint
is strictly later than s. In an ordered scan record the first cut of
that block served strictly after s. In a greedy scan record a cut
attaining the end of the block. The recorded cut uses its first event
strictly after s. As in the first theorem, the row at that endpoint
is determined by the row at s and this one cut. Record also how many
of the R blocks remain after that endpoint. Complete those links by
the deterministic Y rule. Isolation holds on the original range
throughout, even outside the extracted segment. These final two
choices cost at most nR. This is a count of possibilities, with
no assumption that reconstructing a row takes polynomial time.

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
