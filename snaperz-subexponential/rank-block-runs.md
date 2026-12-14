# Departure runs and the first vacancy

Write R for the number of distinct departure times of columns
initially marked in a block \([l,r)\) of width b. The
[reflection bound](rank-block-reflection.md) gives
\(R\le b(b+1)/2\). Here is a refinement using the reflected
trajectory, followed by a limitation on linear bounds for
arbitrary Catalan rows.

## A sum of distances on the packed lap

Fix the initial time t. Visit the marked columns in **decreasing**
order, from \(a=z_l(t)\) down to \(z_r(t)+1\). For each column put
\[
                  u=1-a,\qquad h=t+n+u .
\]
These are consecutive reflected ticks and consecutive particle
ranks. By [packed retiming](rank-block-reflection.md#columns-between-two-clocks),
the site i containing rank h at tick u lies in the block. The
same comparison gives \(T_r(a)=a-n+P_r(1-a)\), so
\[
               T_r(a)-T_r(a-1)=1+F_r(u).
\]
This is positive exactly when at least one of sites \(r-1,r\)
is empty, using the empty exterior at n. The last comparison
is positive too, since \(T_r(z_r(t))\le t<T_r(z_r(t)+1)\).
Thus R counts precisely these ticks, including the last.

Rank \(h+1\) at the next tick stays at i if site \(i+1\) is
occupied, and advances strictly to the right if that site is
empty. Indeed \(P_i(u+1)\le P_i(u)+1<h+1\), and the next
prefix \(P_{i+1}(u+1)\) is respectively \(P_{i+1}(u)+1\)
or \(P_i(u)+1\). This also covers leaving the physical row.

Each visited i therefore has one consecutive interval of ticks.
On its first tick with an empty site in \((i,r]\), let \(j_i\)
be the nearest such site. There is such a tick since the rank
eventually leaves i, including on the last comparison when the
rank leaves the block. Before that tick no comparison can be
positive. From then on the first vacancy moves one site left per
tick until it reaches \(i+1\). Indeed the positive site just
left of the vacancy has a positive left neighbor and becomes
empty, and all positive sites farther left through i have a
positive right neighbor. This proves
\[
                 R\le \sum_{i\text{ visited}} (j_i-i).
\]
In particular a uniform \(o(b)\) bound on the mean of these
first distances suffices for \(R=o(b^2)\). A quadratic example
would need a positive proportion of b visits with long occupied
stretches at the first vacancy, and many positive comparisons
during their traversal. The distance bound alone leaves this open.

## A family with almost thirteen runs per site

For arbitrary Catalan rows, one cannot have \(R\le Cb+o(b)\)
with \(C<13\). This uses genuine inverse ticks. Membership of
these rows in the packed lap is unknown.

Take m sites with height \(H=m+12\) at the first site and 12
at the others. Follow these by the 21 entries below, then append
zeros to bring the row length up to its mass \(n=13m+60\).
Take the block from site zero through those 21 entries, so
\(b=m+21\). For \(m\ge1\) every prefix has at least
its length in particles, as is also seen by checking the 21
partial sums.

First drive the 21 entries by a left neighbor of height 12
except for a single empty tick after each demand,
and keep the right neighbor empty. A demand occurs when the
first of the 21 entries is empty. They repeat after 78 ticks. The
first site is empty at ticks 11, 25, 38, 50, 63 and 76 modulo 78.
The final site is always at most one, so the appended zeros
remain empty. Here is the full finite check using the
[inverse rule](local-history.md#1-enough-local-information).

```python
tail = (12, 1, 10, 1, 1, 1, 6, 4, 7, 3, 8, 0, 0, 1, 0, 0, 1, 1, 2, 1, 0)
assert sum(tail) == 60
assert all(12 + sum(tail[:i]) >= 1 + i for i in range(22))
x = tail
left = 12
empty = []
for t in range(78):
    assert x[-1] <= 1
    if not x[0]:
        empty.append(t)
    next_left = 12 if x[0] else 0
    x = tuple(
        1 - (a > 0) + v * (c > 0) if v else max(0, a - 1)
        for a, v, c in zip((left,) + x, x, x[1:] + (0,))
    )
    left = next_left
assert left == 12 and x == tail and empty == [11, 25, 38, 50, 63, 76]
```

To justify the actual supply, drive such a prefix of m sites
with any \(H\ge m+12\) by a right neighbor whose empty ticks are
\(e_1<e_2<\cdots\), spaced at least three ticks apart. Keep
the physical left exterior empty. Through tick \(e_m\), its
last pile is

* empty exactly at \(e_j+1\) for \(j<m\),
* equal to 12 at \(e_j\) for \(j<m\),
* at least \(H-m+1\) at \(e_m\).

For one site it only grows up to the first demand. Inductively
drive the first \(m-1\) sites with empty ticks \(e_j+1\).
Through \(e_{m-1}+1\) their last pile is positive except at
\(e_j+2\) for \(j<m-1\). Before the first demand the new last pile
stays at 12. At each demand \(e_j\) for \(j<m\) it becomes
zero on the next tick. At \(e_j+2\) it is the supplying pile's
value at \(e_j+1\) minus one. For \(j<m-1\) this is 11
and the now empty supplying pile restores it to 12 one tick
later. For \(j=m-1\) the new height is at least
\(H-m+1\), and it cannot decrease before the last demand.
Thus the imposed empty ticks agree with the actual new last
pile throughout the interval needed for induction.

Use the displayed 78-tick schedule for the demands. The tail
sees exactly the required left support through \(e_m\) and
the required left height on all demands before \(e_m\).
Hence it agrees with the finite check through \(e_m\), and
at cut r the clock advances by one on every tick from zero
through \(e_m\). All n columns were marked initially. The
schedule gives \(13m-1\le e_m+1\le13m<n\), so at least
\(13m-1=13b-274\) of their departures are distinct.
