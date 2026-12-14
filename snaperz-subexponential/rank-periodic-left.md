# The true head restricts the blocked peaks of a six-step run

Use an odd rank \(Y=P_j\) with both neighbors in the native even
sectors. At times \(-3\le t\le6N\) prescribe
\[
           Y(t)=(h,h,h,h,h-1,h-1)_{t\bmod 6},\qquad h\ge1 .
\]
There are N complete blocks, numbered \(0,\ldots,N-1\).
Write A for the binary word marking those high peaks whose three
stays are J. Call A **sparse** if any two ones are at least three
blocks apart. In the [six-follower language](rank-periodic-six.md)
with both split and unsplit peaks, the only possible ones are at
unsplit peaks. The successive unsplit peaks have gaps three or five,
so sparsity holds. For a stretch as defined there discard the first
peak to obtain the extra three times and the language constraint.

Two restrictions come from keeping every rank back to the true
head, with no free inputs to its left.

* For any h, after \(O(h^2)\) blocks, a sparse run forces the
  entire left mass \(j-1\le h(h+11)/2\). The period of A on the
  run is bounded by a function of h alone.
* For \(h\le18\), a finite calculation below gives much shorter
  periods. In particular every sparse run of at least **299 blocks**
  has A periodic with a period at most **24**.

A period here is an ordinary word period and need not divide N.
The results concern this particular six-step pattern. They give
no subexponential estimate at heights proportional to the width.

## An inverse sweep up to a moving boundary

Keep the occupancies x of the first \(j-1\) particles. At the end
of any forward tick all these positions are at most the **old**
position of Y. Undo the tick by an inverse cell sweep on sites
0 through that old position, inclusive. Positions above it are
empty in the prefix.

Indeed the [rank gate](facilitated-sweep.md#particle-gates-and-reordering)
is an involution with the two neighbors held fixed. In reverse
rank order the gate for \(X=P_{j-1}\) sees the old Y, precisely
the terminal bound for an isolated row of that width. The rank
description holds also for excess mass. In the binary word of
occupancy runs with one separator between sites, a control at
a particle swaps the next two symbols when both exist. At the
last movable rank this allows the rightmost particle to advance
exactly when it is below the terminal site. The same sweep by
sites is the ordinary cell rule, including for an overfull row.

Thus at block boundaries the prefix is acted on by one fixed
partial injection. From time 6 to time 0 first use two inverse
sweeps ending at site \(h-1\), then four ending at h. Each is
invertible, with a known empty cell h added or dropped when needed.
At both boundaries the last occupied site is \(h-1\) because Y
just rose. The required distances \(h-X(t)\) are

| Peak | t=0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| A=1 | 1 | 0 | 0 | 0 | 1 | 1 | 1 |
| A=0 | 1 | 2 | 3 | 2 | 1 | 1 | 1 |

The moves and bottom stay of Y force distance one. On an
unmarked peak X must stay at distance at least two during the
three interior ticks. It cannot itself make a free stay since
it has even rank, and cannot stay tied to Y there. Unit speed
forces the displayed excursion. The marked case follows directly
from the definition of J.

## A bound independent of rank

Put
\[
 C_h=1+\left\lceil\frac{1}{6}\sum_{d=1}^{h-1}(d+18)\right\rceil,
 \qquad B_h=\prod_{d=0}^{h-1}(7+d)=\frac{(h+6)!}{6!}.
\]
At every block boundary \(6q\) with \(C_h\le q\le N\),
\[
                     x_i\le6+h-1-i\quad(0\le i<h).
\]
Summing yields the mass bound. There are at most \(B_h\)
possible rows at these boundaries. If \(N\ge C_h+B_h\), two
coincide. Injectivity forces the entire run onto that cycle,
including earlier blocks. Otherwise the length itself bounds
the period. In either case A has period at most \(C_h+B_h\).

Here are the details of the occupancy bound. On a single inverse
tick, denote the terminal site by b. Below b a positive pile with
positive right neighbor retains its size or gains one. If its
right neighbor is empty, the pile sends its size minus one into
that cell. The old site retains one if its left neighbor was empty
and zero otherwise, counting the virtual site before the head as
empty. These are the [inverse support rules](ring-support.md#counting-and-composing).
At b a positive pile loses at most one. All follow by applying
the inverse gates right to left.

At every time from 4 on we have \(x_{h-1}\le6\). In each block
the pile at h starts empty and can grow by at most one on each
of the first three forward ticks. At tick 4 it is empty again,
so undoing tick 4 gives
\(x_h(3)=\max(0,x_{h-1}(4)-1)\) in block coordinates.
Thus \(x_{h-1}(4)\le4\), and this pile can grow by at most one
per tick at ticks 5 and 6. At ticks 1 through 3 in each subsequent
block, the distance table either leaves site \(h-1\) empty or
makes its right neighbor positive, in which case the pile cannot
grow in forward time.

Track a pile backwards from site i at distance \(d=h-1-i>0\).
Suppose it starts larger than \(6+d\). While its right neighbor
is positive the pile remains in place without decreasing.
At the first empty right neighbor follow the transferred pile,
losing only one. Each transfer therefore preserves the strict
inequality at the new distance.

A transfer must occur within \(d+18\) inverse ticks. Otherwise
sites i and \(i+1\) are positive for all those input times.
Then \(i+2\), if still at most \(h-1\), is positive through all
but the last of those times in inverse order. An empty right
neighbor would have left \(i+1\) empty on the next step because
its left neighbor was positive. Repeating this argument gives at
least eighteen consecutive positive readings of \(h-1\).
They include two complete blocks, at least one unmarked.
There \(X(1)=h-2\), a contradiction. The allowance in \(C_h\)
therefore takes the tracked pile to site \(h-1\) no earlier than
ordinary time 6, contradicting the bound six.

## Short periods for heights through eighteen

For each h let K be the horizon in the table below. The
[certificate](rank_periodic_left.cpp) proves the following
one-sided statement. If a sparse K-block word ends in a one,
then its prefix row lies on a cycle of the six-step injection,
and the cyclic sequence of marks has period at most P. A dash
means there is no such word. The count is of surviving branches
in the calculation, with no Catalan test required.

| h | K | Branches | P |
|---:|---:|---:|---:|
| 1–3 | 2 | 0 | – |
| 4–6 | 3 | 0 | – |
| 7 | 6 | 0 | – |
| 8 | 7 | 0 | – |
| 9 | 8 | 1 | 3 |
| 10 | 9 | 1 | 3 |
| 11 | 10 | 1 | 3 |
| 12 | 11 | 6 | 6 |
| 13 | 16 | 9 | 5 |
| 14 | 16 | 29 | 18 |
| 15 | 22 | 52 | 20 |
| 16 | 36 | 141 | 14 |
| 17 | 51 | 374 | 24 |
| 18 | 150 | 975 | 24 |

**Both directions.** If \(N\ge2K-1\), every marked peak has
at least K blocks counting itself either to its left or to its
right. In the first case apply the certificate to the K blocks
ending there. The injection forces the whole word to follow
the same cycle. In the second case reverse the trajectory by
the [rank retiming](family-reversal.md#1-retiming-on-arbitrary-mass-shells)
\[
                 P'_i(t)=P_i(6N-3+j-i-t).
\]
This is a sweep trajectory since reversing a gate exchanges
its input and output and the offsets give exactly its two
neighbors. Y follows the same prescription on the given
interval. For X the additional one-tick offset reverses
the distance table, taking block i to block \(N-1-i\).
Thus the marks reverse too.

For completeness the retiming preserves the native condition.
At an even rank, write its new path as \(E'(t)=E(s)\). Its
new odd partner is the old one at \(s+1\), hence equals
\(\min(E(s),E(s+1))\) by the [native pair rule](native-arch.md#1-one-walk-for-each-pair-of-particles).
It splits from the even rank exactly at an old left move.
Since \(s+t\) is even at every even rank, the split has the
correct site parity. Hence all rank pairs lie inside the
prescribed site pairs, with even total mass there. A nonempty
left site of a pair cannot end at an even rank. Its site parity
would prevent a move of that rank, and an even rank staying
requires the next particle to be tied. This stay rule also
survives reversal since a stationary even rank tied to its
follower on the old input sees that same follower in reverse.
Thus positive left sites and their partners are odd. An
unpaired head is even and an unpaired final left site is empty.
This proves the required sector condition.

Consequently at \(N\ge2K-1\) either A is identically zero or its
period is at most P. At smaller lengths the trivial period N
suffices. Only the marks are asserted periodic. Neither outside
trajectory needs to close.

## Symbolic enumeration

At the ending block boundary take the first h sites with cell h
empty. The rise of Y ending there puts its even partner at h one
tick earlier, split from Y. Thus the aligned pairs end at site
\(h-1\), as in the [split test](rank-periodic-six.md#finite-proof).
List each pair as empty, zero followed by a positive even, or two
positive odds. For odd h use an initial positive even head. Require
the head and site \(h-1\) to be positive. These choices cover every
possible rank and mass.

Represent each coordinate by either an integer or the entire
progression \(a+2\mathbb N_0\) with \(a>0\). In the latter case
store \(-a\). Undo a gate with inputs u and v. At zero u
nothing changes. Otherwise the new pair is
\((1,u-1)\) if v is zero and \((u+1,v-1)\) if v is positive.
Every unknown value occurs in only one output, so the resulting
domains still form a Cartesian product. Decrementing the positive
odds gives all nonnegative evens. Split that result into zero and
the positive evens before the next tick. The split may wait until
the end of the sweep since the decremented coordinate is already
final.

Apply K inverse blocks, filtering by the distance table, requiring
the first inverse block marked and forbidding consecutive marks
at distance one or two. Every surviving branch has only exact
coordinates. From its resulting row the program verifies a return
within 256 inverse blocks and reports the least period of its
cyclic mark word. A non-singleton domain, failed distance test or
missing return at this final verification counts as unresolved.
All unresolved counts must be zero.

Run from the project directory.

    g++ -O3 -std=c++17 rank_periodic_left.cpp -o /tmp/rank-left
    /tmp/rank-left
    python3 -m unittest rank_periodic_left_tests

The output columns give h, K, unresolved count, then pairs of
mark period and branch count. The tests also check the moving
boundary against ordinary full-row sweeps and the reversal on
native examples.
