# Three charges at each end of the packed lap

Read inverse time from the packed root at width \(n\ge64\), with
period p. At site \(1\le r\le n-15\), mark a birth at row g when
its pile h differs from the number b of left collisions during
that positive run. Label the mark by the
[signed charge](rank-prefix-input.md) \(u_r(g-1)=b-h\).
The first possible birth is at r by the inverse ramp. The last
positive run contains the all-ones row \(p-n+1\).

**Theorem, computer assisted.** Every such site has at least six
marks. The first three and last three fall in the following
disjoint closed intervals.

| Site | First three birth rows | Last three birth rows |
|---|---|---|
| \(r\ne48\) | \([r,r+2392]\) | \([p-n+1-2777,p-n+1]\) |
| \(r=48\) | \([48,48+366654]\) | \([p-n+1-366659,p-n+1]\) |

Both constants in the first row are sharp, respectively at
\((n,r)=(128,80)\) and \((64,16)\). At site 48 the exact offsets
forward from 48 and backward from \(p-n+1\) are as follows.

| Pair in order from the ends | Forward offset | Backward offset | Charge at backward offset |
|---:|---:|---:|---:|
| 1 | 0 | 435 | \(n-50\) |
| 2 | 366638 | 366643 | \(-2\) |
| 3 | 366654 | 366659 | \(2\) |

The partner has the opposite charge. In particular at site 48
the first charge leaves a stretch of **366637 consecutive
uncharged transitions**, uniformly in n. This is close to the
[long agreement at rank 49](rank-shadow.md) with the width-50 lap.

The [algorithm](rank-duration-charges.py) computes the six offsets
and charges at any eligible cut in \(O(\log n)\) bit work from n
and r alone. The anchors use the unknown p only to convert the
backward offsets into absolute inverse dates. These are bounds
on stretches abutting the two ramps. An interior interval as in
the [charge period theorem](rank-charge-periods.md) can miss both
windows.

## Reading both dates from an ordinary pull

Run the ordinary sweep from the all-ones row at relative time
zero. At the gate between \(r-1\) and r, a left singleton pulling
a positive pile h is exactly an inverse birth in the pre-sweep
row. Thus a pull at relative time t gives
\[
              g=p-n+1-t .
\]
Between two consecutive pulls count the unit pushes at this
gate. They are the inverse left collisions of the positive run
of the second pull. Initialize the counter to \(n-r\) since
these are the pushes on the ordinary ramp up to the all-ones
row. The label at a pull is the counter minus h. Reset after
each pull, including one with label zero.

Let s be the row just after the most recent push, initially zero.
The initial wait in inverse time for the left neighbor is
\(a=t-s\). In ordinary order the [return at a cut](wall-cut.md)
ends with consecutive pushes followed by idle gates up to
the next pull. Reversing this order gives the wait. Write
\(P_r(g)=\sum_{i<r}x_i(g)\). By the
[reflected support interval](rank-clock-opposite.md#a-tick-inside-the-reflected-run),
the partner birth has date
\[
 \begin{aligned}
 g^*&=p-g-(n-P_r(g-1))-a-h+1\\
    &=P_r(g)+s
     =r+\big(P_r(g)-r\big)+s .
 \end{aligned}
\]
Here \(P_r(g-1)=P_r(g)+h\). Reflection reverses episode order
and interchanges h and b. Thus the first three nonzero labels
of the ordinary scan give all six marks, including the exact
time of the first inverse charge after the initial birth.

## Finite reduction

The following two [period lower bounds](rank-shadow.md#recovering-a-uniform-bound-using-two-particles)
ensure the scans stay inside a single lap and both sets of
dates are distinct. We have \(p\ge n+877222\) at all \(n\ge64\)
and \(p\ge2n+244977\) at \(n>5376\). The first bound suffices
for site 48 at all widths and the short scans through width
5376. The second covers larger widths in the short case.

Let G sweep and delete a terminal singleton if present. For
the all-ones row of width k let \(D_T(k)\) record which of
the first T steps delete a site. Literal erasure gives

* at \(T=2778\), \(D_T(64)=D_T(96)\) with eight deletions,
  and \(D_T(128)\) also has eight deletions,
* at \(T=366660\), \(D_T(64)\) still has eight deletions.

For the short scan, when \(r\ge96\) replace \((n,r)\) by
\((n-32,r-32)\). The [moving prefix identity](wall-window.md#moving-the-insertion-through-time)
gives identical suffixes starting at the moving ends of the
eroded prefixes of initial widths 96 and 64. Each end stays
at or before the compared cut. Hence the actions at the cut
agree, including a gate at the moving end, where the incoming
carry is the common deletion bit. Also \(P_r-r\) agrees because
the retained prefixes are balanced and differ by 32 sites.
The initial push count is unchanged.

Repeat to get \(r<96\). Then cap n at 128. Through the whole
scan the eroded 128-site prefix still has at least 120 sites,
so all the required gates and earlier piles agree by
[prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling).
Likewise the long scan at site 48 needs just width 64 since
at least 56 sites survive. Capping the width changes only
the initial push count. The first pull is charged positively
even at the capped width, so adding back the lost width to
its label preserves all three marked dates.

The [verifier](rank-duration-charges.py) checks these erasures
and scans widths 64 through 128 for \(r\le\min(n-15,95)\),
using only width 64 for site 48. It checks that the first
marked pull has positive label and reflected offset zero,
which also verifies it is the first pull. It checks both
maxima, their witnesses and all entries at site 48. The
[tests](test_rank_duration_charges.py) also compare both clocks
to direct inverse laps and check the reduction on larger
widths.

    python3 rank-duration-charges.py
    python3 -m pytest -q test_rank_duration_charges.py
