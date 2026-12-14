# Measuring product checks on aligned schedule components

Use the [two schedules](rank-flux-multi.md#score-and-theorem)
of a nonhead site, in inverse time from the packed root
up to its first return. The [measurement program](rank_product_alignment_census.cpp)
uses one letter per visible episode. It answers a stronger
question than whether a specific compressed verification
succeeds. It measures the exact threshold for the
[component condition](rank-product-alignment.md).

## Word and annotations

At visible index i, starting at zero, put
\[
           S_i=(m,z,u,T,Z,i\bmod s),\qquad
           A_i=a,\qquad B_i=\begin{cases}
                      I & u=T=1,\\
                      1 & \text{otherwise}.
                      \end{cases}
\]
Take s one unless specified. Here m is the duration, z
the intervening time since the preceding visible episode,
and a the number of initial ticks before the first left
collision. The right support is u at birth and T immediately
after the drop. I indicates multiple discharges. On episodes
of duration at least two, Z is the intervening time since
the preceding such episode, including visible singleton
durations. Put Z equal to \(-1\) on the first such episode
and \(-2\) on every visible singleton. Count the initial
z from the root.

The replacement of I by B preserves \(aI=aB\). On a
sole discharge with \(a>0\), right support starts positive
and the drop sends \(a+h-1>0\) for birth pile h. Thus
\(u=T=1\) in precisely the sole case that matters here.

For \(L\ge1\) join positions i and j at distance d when
their neighborhoods of radius Ld in S are present in
full and equal, including both endpoints. In each connected
component require that either A or B be constant there.
The choice may vary from component to component. Measure
the least such L, taking the maximum over sites.

## Exact algorithm

Use the [maximal interval enumeration](repeat_scale.h)
on S. For each shift d with a maximal periodic interval
\([x,y)\) of length greater than \(3d\), consider each
edge from i to \(i+d\) with \(x+d\le i<y-2d\).
Its last scale is
\[
                       \left\lfloor
             \min(i-x,y-d-1-i)/d\right\rfloor .
\]
The [dyadic pruning proof](rank-alignment-census.md#all-shifts-in-near-linear-time-per-rank)
applies unchanged. Keep only the first eligible shift per
lower endpoint in each dyadic band. Indices with a central
symbol admitting only one A value or only one B value are
irrelevant, since the central symbol is common throughout
each component. We can omit both endpoints of the input
when computing these value sets, as neither can have an edge.

Bucket the retained edges by last scale and join in decreasing
order of scale. A component keeps one representative and
a second if either coordinate varies. Two points differing
in **both** coordinates witness failure. To see sufficiency,
if a component has two different A values with the same B,
then any point with a different B conflicts with at least
one of them. The other case is symmetric. Thus before a
failure the representatives retain every needed distinction.
On a merger insert the representatives from one component
into the other, checking each against both stored points.
The first failure gives the largest failing scale. Return
one plus that scale, or one when there was no failure.

For a schedule of N entries the work is
\(O(N\log^2(2+N))\) word operations after extracting the
schedule, with \(O(N\log(2+N))\) temporary words. The scalar
lap costs \(O(np)\) work and bytes for period p. These
measurements do require the full lap.

## Measurements

We measured widths 1 through 48 and the additional widths
50, 51, 52, 54, 56, 58, 60, 62, 69, 72 and 74. Together
these 59 packed laps include 92,454,988 inverse ticks and
458,984,974 visible episodes. With modulus one, 44 widths
had scale one. Here are all the exceptions. Sites and
inverse ticks are numbered from zero. The times are births
of two visible episodes differing in both annotations in
one component at the preceding scale. In this table they
are direct neighbors at shift one.

| Width | Period | Site | Least scale | First birth | Second birth |
|---:|---:|---:|---:|---:|---:|
| 35 | 201661 | 23 | 2 | 187910 | 187915 |
| 37 | 386156 | 23 | 2 | 304296 | 304301 |
| 39 | 705972 | 19 | 2 | 443919 | 443925 |
| 41 | 382552 | 24 | 2 | 241651 | 241656 |
| 43 | 2232314 | 28 | 3 | 1664268 | 1664273 |
| 45 | 729889 | 25 | 2 | 409697 | 409702 |
| 47 | 21589350 | 26 | 3 | 20566344 | 20566349 |
| 51 | 22472283 | 24 | 3 | 12963477 | 12963482 |
| 54 | 5194040 | 21 | 2 | 4790435 | 4790445 |
| 56 | 926640 | 25 | 2 | 477477 | 477485 |
| 58 | 7763970 | 21 | 2 | 4666977 | 4666987 |
| 60 | 7640708 | 20 | 3 | 478834 | 478842 |
| 69 | 1125011 | 24 | 2 | 454596 | 454604 |
| 72 | 3778640 | 21 | 2 | 1981767 | 1981777 |
| 74 | 9950336 | 31 | 3 | 8556105 | 8556113 |

The first conflict has a short description. At width 35
and site 23 the four visible births at ticks 187905,
187910, 187915 and 187920 all have
\((m,z,u,T,Z)=(4,1,1,1,1)\). Their \((a,B)\) values are
\((3,0),(1,0),(3,1),(3,1)\). The middle two positions see
equal radius-one neighborhoods and differ on both values.

Refining the modulus by a multiple can only remove edges.
For the widths through 46, plus 48, 50, 52, 56 and 69,
modulus two already gives scale one except at width 39.
At that width site 26 has a surviving edge at shift two,
between births 411612 and 411620. Modulus four gives
scale one there as well. It also gives scale one for
47, 51, 54, 58, 60, 62, 72 and 74.
Thus modulus four suffices for scale one at all 59 widths.
These are finite measurements. They give no asymptotic
bound on the alignment scale or on the growth of the
other input grammars.

## Reproduction

The output columns are width, period, total visible
episodes, first site attaining the maximum when it exceeds
one, scale, two visible indices in the violating component,
shift of the merger edge, and their two birth ticks.
All witness fields are zero if there is no violation. In
general the indices can be further apart than the merger
edge. The measurement limits are 24 million rows and
width 255.

    g++ -O3 -std=c++17 rank_product_alignment_census.cpp -o /tmp/product-census
    /tmp/product-census $(seq 1 48) 50 51 52 54 56 58 60 62 69 72 74
    /tmp/product-census --modulus 2 35 37 39 41 43 45 56 69
    /tmp/product-census --modulus 4 39 47 51 54 58 60 62 72 74
    uv run --frozen pytest -q test_rank_product_alignment_census.py

The [independent checks](test_rank_product_alignment_census.py)
compare the program with explicit graphs on short words,
perturbed repetitions and the scalar packed laps through
width 21. A five-letter example forces a component failure
without an edge changing both annotations. At width 35 the
checks recover the times and the conflicting entries from
a separate forward sweep read in reverse.
