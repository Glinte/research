# Counting exterior histories by the hidden width alone

For a fixed interval of m hidden sites in a width n Catalan
row, count all different histories on **all remaining sites**
at times zero through T. Use either time direction. Write
\(\alpha=4\), or \(\alpha=\sqrt{27/4}\) on the union of the
two even sectors. With natural logs put
\[
  \mu=\max(1,T/m),\qquad a=1/(4\log 2),\qquad
  B(\mu)=C e^{\sqrt{\log(2+\mu)/a}}\log^C(2+\mu).
\]
Here C is a sufficiently large absolute constant.

**Theorem.** For \(1\le m\le n\), the number of exterior
histories is at most
\[
                       C\alpha^n e^{-m/B(\mu)^2}.               \tag{1}
\]
The same bound applies to the number of starting rows
admitting [ordered contacts](rank-ordered-capacity.md)
across any fixed band of m cuts, descending on strictly
increasing ordinary ticks from 1 through T.

This replaces the loss \(m^2/n\) in the exponent of the
[two marker bound](rank-trace-prefix.md) by m. In particular
one saves \(\exp(\Omega(m))\) for \(T=O(m)\), independently
of how wide the two visible margins are. At any polynomial
time in m one saves \(\exp(m^{1-o(1)})\).

## Keeping the marker close

Use ordinary time. Write \(H_j(t)\) for surplus before site j,
and \(L=\log(2+\mu)\). Choose a large fixed D and let
\[
          d=\lfloor m/(D L)\rfloor,\quad
          \nu=\max(1,T/d),\quad L'=\log(2+\nu).
\]
We may assume \(m\ge2DL\), taking C larger in (1) otherwise.
Use the [few pushes estimate](rank-current-window.md#counting-pulls-with-few-pushes)
at parameter \(\nu\), with its constants K and \(q=q(\nu)\).
Put
\[
                         u=\lfloor d/(4KqL')\rfloor .
\]
We can take \(d\ge8KqL'\) since otherwise \(m/B(\mu)^2\)
is bounded after increasing C. In these estimates
\(\nu\le2DL\mu\) and \(L'=O(L)\).

Except for the number of rows allowed in (1), we can
simultaneously assume all the following.

1. For each cut the oscillation of its surplus in time is
   at most u.
2. On the initial row every pair of cuts at distance at most
   m has surplus difference at most u in absolute value.
   Include the two end cuts with surplus zero.
3. No marker starting at an initially positive site performs
   d pulls by time T.

For the first property at one cut, use the
[local current bound](rank-current-window.md). The cost is
\(C\alpha^n e^{-u/B_0(\max(1,T/u))}\) for the function
\(B_0\) of that bound. Both q and this \(B_0\) are at most
\[
               C_1 e^{\sqrt{L/a}}L^{C_1}.
\]
Indeed \(T/u\le8K\nu q L'\), so the log under the square
root increases by at most \(O(\sqrt L)\), giving an additive
\(O(1)\) after the square root. Thus the exponent saved is
at least \(c m e^{-2\sqrt{L/a}}L^{-C_2}\). For the second
property at any pair, the centered pile estimate gives cost
\(C\alpha^n e^{-cu^2/m}\), with at least the same saving
after increasing \(C_2\).

If the first two properties hold and a marker goes from
k to \(k-d\) at some time t, its push count through that
time is
\[
 H_k(0)-H_{k-d}(t)\le 2u\le d/(KqL').
\]
Hence the third exception at each site costs at most
\(C\alpha^n e^{-c d/q}\) by the few pushes estimate.
The union over all sites and pairs introduces a factor at
most \(C n^2\). This can be absorbed **even for small m**.
Take the geometric mean of that bound to the power \(1/4\)
and the [ambient count](mass-kernel-rank.md#counting-the-three-pieces)
\(C\alpha^n n^{-3/2}\) to the power \(3/4\). The resulting
power of n is negative. Increasing C in (1) absorbs the
loss in the exponent.

## Ordered contacts

For a scan from rank j down to rank \(j-m\), let k be the
initial site of j, using one-based ranks. The number e of
particles of smaller rank at site k is at most u by
property 2 applied to a single site. The initial prefix mass
is \(j-1-e\). By the [marker clock](mass-kernel-cover.md#the-accumulated-mass),
success requires the marker prefix mass to drop below \(j-m\).
This needs at least \(m-e\) pulls and pushes together. Yet
property 3 limits pulls to fewer than d, and properties
1 and 2 limit pushes to \(2u\) by the same subtraction of
surpluses at the actual final position. This is impossible
for large D.

## Exterior histories

Inside the hidden interval start one marker between fractions
\(1/4\) and \(1/3\), a second between \(2/3\) and \(3/4\).
Property 2 forbids a run of more than u empty sites there,
so both choices exist for large D. Both remain hidden.
Let i be the first marker's initial position and j the
second marker's final position, using zero-based sites.
Then \(j-i\ge m/4\). Keep the initial prefix before i and
the final suffix starting at j. Their combined mass is
\[
 i+n-j+H_i(0)-H_j(T)\le i+n-j+2u.
\]
Thus at given locations there are at most
\(C\alpha^{n-m/4}z^{-2u}\) such pairs by the
[pile series](rank-trace-prefix.md#a-uniform-surplus-bound),
with \(z=1/2\) or \(1/\sqrt3\).

The first prefix replays the left observations forwards.
For the right observations, give the times and types of the
second marker's pulls and pushes, and use the
[backward suffix replay](rank-trace-prefix.md#two-directions-of-replay).
There are at most \(d+2u\le2d\) such ticks. Their log cost,
including marker locations, is
\[
           O(\log m+d\log(2+T/d))=O(\log m+d L').
\]
By choosing D sufficiently large this and \(2u\log(1/z)\)
cost at most \((m/8)\log\alpha\) for large m. This proves
(1) together with the exceptional count. Reversing the
movies exchanges time directions because the sweep permutes
the class.

The [marker tests](test_rank_trace_width.py) replay both sides
of each initially positive site through seven ticks on every
Catalan start of width at most nine with at least two sites.
They check the push accounting and the saved mass bound for
pairs of separated markers. The [scan tests](test_rank_ordered_capacity.py)
compare the marker clock with literal descending contacts.
