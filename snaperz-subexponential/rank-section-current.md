# Mass cost of a moving hole sequence

The [threshold delay](rank-schedule-period.md#following-a-threshold-to-the-right)
counts successful moves to the right by sites. Each move
also uses mass. The exact cost depends on the gaps in the
hole sequence, and can be evaluated on either of the two
lists used in that delay argument. A delay close to the mass
bound restricts the **entire physical row**, including the
unspecified suffix.

## Following a list through d sites

On an inverse Catalan trajectory of width n write \(P_i(t)\)
for the mass strictly before i. Suppose a receiving site i has
successive empty ticks \(t_0,\ldots,t_N\) with
\[
        m_j=t_{j+1}-t_j-1\ge2,\qquad
        m^*_j=a_j+h_j\ge2\quad(0\le j<N).
\]
Here h is the entering pile and a is the initial number of
occupied ticks before the left collisions. There is a single
drop at the end of the run. Call the move right successful if
the only tick of each run with empty right neighbor is its
drop. Thus all runs in this list have a sole discharge.

After a successful move the site to the right has empty ticks
\(t_1-1,\ldots,t_N-1\). These are consecutive vacancies there,
since the drop sends \(m^*_j-1>0\) to the right. Between the
vacancies indexed j and \(j+1\) the new run has length \(m_j\),
one initial tick without a left neighbor and entering pile
\(m^*_{j-1}-1\). Its new starred length is \(m^*_{j-1}\).
Iterate for d successful moves, \(1\le d\le N\), with
\(i+d<n\). The list at depth s has vacancies \(t_j-s\)
for \(s\le j\le N\), and lengths \(m_j,m^*_{j-s}\).
At depth d we require no further move.

In the threshold argument \(a_j\le1\), so starting each run
with positive right support suffices for success. Indeed
after a single tick the left neighbor is present through the
drop. The possible extra unit of delay in the threshold
test after stopping does not count as a successful move.

## The two exact costs

For \(0\le s\le d,\ 0\le j\le N-s\),
\[
\begin{aligned}
 P_{i+s}(t_{j+s}-s)
   &=P_i(t_j)+\sum_{k=j}^{j+s-1}(m_k-1)\\
   &=P_i(t_{j+s})+\sum_{k=j}^{j+s-1}(m^*_k-1).                \tag{1}
\end{aligned}
\]
For one step, \(P_{i+1}(t_j)=P_i(t_j)\) on the vacancy.
It stays fixed on that transition, then increases on every
tick before the drop, giving the first formula. At the drop
the pile is \(m_j^*\). The prefix before i gains one on the
drop, proving the second formula for one step. Iterate the
first formula and use
\(P_i(t_{k+1})-P_i(t_k)=m_k-m^*_k\) for the other.

Thus every length-d block of either list has cost at most
\(n-i\), with each length charged one less than its value.
For example a sequence of gaps at least four has
\[
         d\le (n-i)/2,\qquad
         t_{j+d}-t_j\le n-i+2d .
\]
The two bounds use the **same** mass. In particular a long
gap spends mass that cannot be used to pass more sites.
Equation (1) also gives the exact remaining suffix mass by
subtracting the displayed value from n.

## Counting rows at large depth

Take \(g=1\) in general or \(g=2\) if both lists have every
entry at least three. In particular the latter applies at
native even width when vacancies are isolated and their gaps
are at least four, provided \(m_j^*\ge2\). The
[alternating sectors](rank-birth-positive.md#short-positive-episodes-and-their-neighbors)
make \(m_j^*\) and \(m_j\) have the same parity.
Let
\[
                   B=n-gd\ge0 .
\]
Across all starts, placements and lists at this depth, the
number of different **full rows** in
\[
                    t_d-d\ \le u\le\ t_N-d                    \tag{2}
\]
is at most
\[
     \exp\left(O\left((B+1)\log\frac{2n}{B+1}\right)\right).   \tag{3}
\]
In particular when \(gd=n-o(n)\), the k-factors intersecting
even one such row have count \(k\exp(o(n))\), uniformly at
**all** lengths k. This applies to physical histories and their
pointwise readings. Indeed a row and its offset in the factor
determine both directions by the Catalan permutation. One can
also pool depths satisfying a common upper bound on B.

To see this, on \(I=[i+1,i+d)\) put \(w=d-1\) and let z be
the number of holes at u. The translated lists apply at every
site in I since \(t_s-s\le u\le t_N-s\) for \(1\le s<d\).
Holes have spacing at least \(g+2\), as a hole at \(i+s\)
requires \(u+s=t_j\). Every positive site has label
\[
                   x_{i+s}(u)+[x_{i+s-1}(u)=0]\ge g+1 .
\]
Indeed it starts with at least g, gains one on its initial
tick without a left neighbor and then holds through the drop.
Success is used here only through depth \(d-1\).

Write E for the excess in these labels over \(g+1\), summed
on the positive sites, and M for the mass outside I. At
most \(z+1\) labels have a vacancy on the left. Hence
\[
      n\ge M+(g+1)w-(g+2)z+E-1 .
\]
Since \((g+2)z\le w+g+1\), both \(M+E\) and the unused space
\(w+g+1-(g+2)z\) are \(O(B+1)\).
The latter encodes the hole positions by the two end gaps
and the excesses over minimum spacing. With no holes their
positions need no information. Supply the left exterior
support and distribute \(M+E\) among at most n positions
to recover the rest. Each distribution uses at most
\(\binom{n+O(B+1)}{O(B+1)}\) possibilities, proving (3)
including the polynomial number of placements.

The bound needs a moving sequence through a deep physical
strip. A long word of regular gaps at one cut by itself
does not supply these hypotheses. In particular the
[open prefix example](rank-section-root.md) retains only
a fixed number of sites.

Run [rank_section_current.py](rank_section_current.py) to
check (1) and the label bound on packed laps through width 30.
The same checks reach depth sixteen on padded Catalan patches
of the [rigid sector](ring-transport.md) at both spacings.
