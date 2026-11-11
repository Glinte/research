# Complete periods for the eight-cell four-one-prefix family

For every a,b,c,d>=0, the primitive ordinary period of

    H(a,b,c,d)=(1,1,1,1,a,b,c,d)

and its terminal-one count can be computed in polynomial time in the
binary mass length log(M+2), including construction, where M=a+b+c+d+4.
The algorithm also counts head-one, H and core-section returns. Periods
in this family are O(M^3). Width is fixed at eight: neither this theorem
nor its large binary-mass examples imply a growing-width canonical bound.

Implementation: [eight_prefix_four_interval.py](eight_prefix_four_interval.py).

```python
from eight_prefix_four_interval import count

assert count(1,1,1,1)['elapsed'] == 30
assert count(2,0,3,2)['elapsed'] == 197
answer = count(1,1,40*2**1000+17,40*2**1000+3)
assert answer['prefix_returns'] == 6
assert answer['elapsed'].bit_length() == 1008
```

The constants can be substantial. One certified generic model has 30808
charts and 44789 pieces. Its construction and coverage are checked; its
full weighted count is not claimed as a completed benchmark. An optional
`max_charts` diagnostic raises an explicit no-answer exception when exceeded.
The default algorithm has no simulation or chart cap below the proved bound.

## 1. The smaller core and a complete native return partition

The [controller theorem](eight-prefix-four-controller.md) gives a closed
rotation chamber I={a>=10,b>=16,c>=16,d>=2}. Outside I, define

    K={positive-headed suffixes with at least two coordinates below 16}.

All 43 controller rules are certified on sources with their three free
coordinates at least 16. The former threshold 64 remains the default of
the separate controller API, but the complete counter uses 16 throughout.
Every source outside K and I either has a short closed controller cycle
or reaches K by exact guarded translation summation. Every positive
first K return is one native H return followed by that first arrival.
Permutation injectivity excludes entering a disjoint K-free cycle.

[eight_prefix_four_native.py](eight_prefix_four_native.py) compiles the
entire positive source (a>=1,b,c,d>=0). Four head-one returns give 1935
unbounded affine boxes, from 458 symbolic pre-states. The compiler
excludes premature H returns and preserves terminal observations. Pairwise
disjointness and exact geometric measure certify full unbounded coverage;
the statement is not based on a bounded mass census.

## 2. A finite atlas of intervals

Fix suffix mass S=M-4. Let i be the first coordinate below its threshold
in (10,16,16,2), and j the first other coordinate below 16. Fix their
values and the residue r modulo 40 of the earlier remaining coordinate.
The two remaining coordinates are

    40t+r,    S-x_i-x_j-r-40t.

Nonnegativity, positive a, and the first-index choices cut out an integer
interval of t. These charts are disjoint and cover K. There are at most

    (9+16+16+2) * 3 * 16 * 40 = 82560

chart keys, independently of S. Each chart has O(M) points. Empty charts
are discarded. The implementation only constructs the forward closure
of the query's whole chart, stopping after at most this fixed number.

## 3. Compiling whole first returns

Intersect a chart with each compatible native box. Its first H endpoint
is affine in t, with nonzero slopes +40 and -40. Split at the threshold
16. Endpoints already in K are complete returns; others have one of the
43 controller modes. A varying coordinate below 16 occupies at most one
point on a modulus-40 ray, so those cases are singletons.

For a fixed controller mode, guard inequalities select whole safe laps.
All nonzero drifts transfer equal amounts between two coordinates, with
magnitude 8,10 or 20. Since these divide 40, the maximum safe lap count
is affine in t on each source residue. At most twelve further H steps
locate the exact first K arrival. Every split is an exact integer linear
inequality; no fitting or interpolation is used.

There is a useful extra identity in the certified controller table:
on each of the twelve drifting profiles, the three free-coordinate
coefficients of the lap clock are equal. Its clock is consequently
constant at fixed mass and mode, and constant along the translation.
Multiplying by the affine lap count leaves an affine clock in t.
The other observation counts are affine as well.

The endpoint still has slopes +40,-40 and two zeroes on a nonsingleton
piece. If the decreasing coordinate varies, the lap sum removes its
slope and transfers it to the increasing coordinate. Transferring it
to the other varying coordinate would cancel both slopes and collapse
the interval, impossible for an injective first return. If the decreasing
coordinate is constant, the lap count is constant and slopes are unchanged.
Finite final H steps only permute variable coordinates and add constants.
Thus each nonsingleton first return is an isometry between source and
destination chart parameters. Singletons are represented as translations.

[eight_prefix_four_section.py](eight_prefix_four_section.py) checks source
coverage, endpoint slopes, affine weights and the complete stopping rule
on each constructed chart. The proof above explains why these checks hold
for every binary mass, beyond the separately reported sample controls.

## 4. Closing and counting the interval permutation

Split each compiled image by its destination chart and add every newly
reached whole chart to the construction queue. This process terminates
because the atlas is finite. The resulting set U is forward invariant
under the injective first K map. At fixed mass U is finite, so its image
equals U. Source and image intervals therefore both partition the model;
the implementation checks these two partitions explicitly.

Rank the chart intervals consecutively. Each return is now an integer
interval translation or reflection with an affine vector of elapsed
time and observations. The existing [weighted interval component
algorithm](polynomial-interval-orbits.md) sums the component containing
the query. Components of a permutation are its cycles, so this sum is
the complete primitive ordinary period and its observations.

The number of charts and pieces is bounded independently of M. Construction
uses a fixed number of symbolic branches, guards and divisions per chart.
Rank endpoints and weight coefficients have O(log(M+2)) bits. The weighted
interval algorithm has polynomial bit cost in these inputs. This includes
the cold certificate and chart construction costs, despite their large
constants; it does not assume the intervals were supplied by an oracle.

There are O(M) K points and each first K gap is O(M^2), yielding the
claimed O(M^3) period bound. Sources whose controller closes before K
have shorter directly counted periods. If an initial source reaches K,
counting a full cycle at that phase already counts the entire orbit:
the entrance clock must not be added a second time.

When a=0, the leading four-one block has period six and is separated by
the inert zero from the independently counted three-cell suffix. Their
period is the least common multiple. Terminal counts scale by the number
of suffix laps. This covers the remaining input domain.

## 5. Evidence and scope

The [audit](results/eight-prefix-four-interval.json) checks all 1935 native
boxes at a corner and at binary inputs against the independent all-width
H-return implementation. It checks every ranked point of the small models
through suffix mass ten: 715 points and 181 complete ordinary cycles.
There are 69 additional ordinary dispatcher cycles. Ordinary controls
use 13306 sweeps and 93142 local gates.

Another 384 whole-chart cases at moderate and 200-bit-added mass give
534 pieces and 1302 endpoint/midpoint comparisons against the separate
numerical first-core algorithm. A larger construction has 176867 section
points, covered by 30808 charts and 44789 pieces, with complete source
and image partitions.

Three 1000-bit-parameter complete counts use at most ten ranked pieces.
Their full cycles are independently replayed in individual H returns,
not ordinary sweeps; they have short H itineraries and do not demonstrate
an enormous number of core returns. The generic large model was not
fully summed in this audit. Seven new regression tests pass.

This closes the eight-cell H family. It does not solve arbitrary
eight-cell starting states, the growing-width F_(7,5) iteration problem,
or the canonical subexponential pulse-count goal. A next-width extension
must exhibit a comparably closed lower-dimensional section; simply
enumerating a larger table supplies no uniform complexity bound.

```sh
python eight_prefix_four_interval_audit.py
python -m unittest test_eight_prefix_four_interval test_eight_prefix_four \
  test_prefix_four_return test_double_one_return test_seven_prefix_four -q
```
