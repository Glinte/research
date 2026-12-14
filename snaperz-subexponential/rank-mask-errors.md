# The spatial cost of unresolved current

Give the ordinary collision masks of T consecutive inverse updates.
Run the [excess decoder](rank-strip-entropy.md#recovering-pile-excesses)
starting from zero. Write
\[
  a_j=(x_j-1)_+,\qquad d_j=a_j(T)-\widehat a_j(T),\qquad
  D_T=\sum_j d_j.
\]
Use either a Catalan input of width n or any nonnegative integer
row for which every suffix has mass at most its length. This
allows an arbitrary finite word padded with its own mass in zeros
on the right. Sites start at zero.

**Theorem.** The errors are nonnegative. There are disjoint
intervals J of sites, each of length at least \(1+\lceil T/2\rceil\),
such that for **every** \(0\le t\le T\)
\[
 \sum_{j\in J}x_j(t)-|J|=\sum_{j\in J} d_j>0,\qquad
 D_T=\sum_J\sum_{j\in J} d_j .                                  \tag{1}
\]
The two exterior currents of each interval vanish throughout the
updates. We allow an empty list. For example, on a Catalan row
with maximum contiguous surplus h at any one of these ticks,
\[
                     D_T\le \frac{nh}{1+\lceil T/2\rceil}.
\]

For any partition into consecutive blocks of lengths at most k,
put \(B_k(x)=\sum_B(\sum_{j\in B}x_j-|B|)_+\), using the chosen
partition. At each observed row the theorem gives
\[
            D_T\le B_k(x)+\frac{2(k-1)n}{1+\lceil T/2\rceil}.   \tag{2}
\]
Indeed assign each touched block its positive surplus just once.
The sites in these blocks outside the intervals cost at most one
per site and at most \(2(k-1)\) per interval.

Unlike the [product-law tail](rank-mask-transport.md) these estimates
are deterministic. They bound the total **amount** missed by zero
initialization. A test that must certify each answer from masks
alone can ask for more history even when this amount is zero.

## Deleting the errors

Use \(M_j=[x_{j-1}>0][x_j>0]\). With zero exterior data the update is
\[
 a'_j=\begin{cases}
     a_j+1-M_j & M_{j+1}=1,\\
     0 & M_{j+1}=0,\ M_j=1,\\
     (a_{j-1}-1)_+ & M_{j+1}=M_j=0.
     \end{cases}
\]
The decoder applies the same formula to its estimates. It stays
below the true values. Follow each initially positive
[pile path](rank-mask-transport.md#following-a-pile), staying
on a right collision and otherwise moving one step right when
the size exceeds one. A singleton with no right collision dies.

At the endpoint of a surviving path the error equals the **minimum
pile excess on the entire path**, including both ends. At every
other endpoint it is zero. Indeed a stay adds the same amount to
both excesses. On a move the error becomes the lesser of the old
error and the new true excess by the truncated subtraction.
Unlabelled singletons are exact at birth. No two paths merge.

For each positive error remove that amount along its entire path
at all T+1 rows. Call the reduced rows w. The paths remain positive
and the supports are unchanged. Each stay still updates by the
same increment and each move still sends the reduced pile minus
one to the empty site. Thus w follows the inverse rule exactly.

## Parking the smaller row

At time zero park the reduced row as in the
[simultaneous path bound](rank-mask-fibers.md#the-joint-cost-of-survival-and-variation).
Starting with \(u_0=0\) put
\[
     u_{j+1}=(u_j+w_j-1)_+,\qquad b_j=w_j+u_j-u_{j+1}.
\]
Each b is zero or one and \(u_n=0\) by the suffix bound. Wherever
\(b_j=0\), both adjacent u values and the pile vanish. Keep b
fixed and use \(u'_j=u_j-F_j(w)\) with incoming current
\(F_j(w)=w_{j-1}[w_j=0]-[w_{j-1}>0]\). This preserves the
representation by conservation and nonnegativity since
\(u_j\ge w_{j-1}-1\). Each zero of b remains empty with both
incident currents zero. The same calculation shows that parking
any later reduced row gives the identical b. Indeed if \(b_j=1\)
then \(u_{j+1}=u_j+w_j-1\), and at a zero both u values vanish.

Each maximal interval of ones has mass exactly its length at all
times. Every path carrying deleted mass stays in just one such
interval J. Keep those J carrying some deletion. Inside a component
of length r the site index plus mass through that site increases
by one per tick on the reduced path. With local indices starting
at zero this clock is between 1 and \(2r-1\), proving the length
bound. Returning the deleted particles gives (1). No exterior
current changes since all deleted mass stays in its component.

This length bound is sharp. For \(x=(2,1^{n-2},0)\) and
\(T=2n-4\), one unit is missed and the interval is the first
\(n-1\) sites. The [implementation](rank_mask_errors.py) parks the
reduced **final** row, which only needs the measured errors there.
The [tests](test_rank_mask_errors.py) also trace the separate
minimum excesses on every Catalan input through width eight and
on all five-site inputs with piles at most three followed by padding.

## What is left to specify

Give T past masks and all future masks needed for the query.
If \(D_T\le d\), the current history from tick T on has at most
\[
                                \binom{n+d}{d}                 \tag{3}
\]
possibilities, independently of its requested length. Give the
vector of missing excesses and then use the exact decoder and
\(F_{j+1}=a_j(1-M_{j+1})-M_{j+1}\) from tick T on.
In an even sector, also giving the mask at T determines the whole
row at T from these excesses, since an isolated singleton is
impossible. In that case (3) bounds the number of possible phases
on a packed lap, by invertibility. It is subexponential if
\(d=o(n)\). For example (2) gives this for \(T\to\infty\)
when some partition with maximum length \(o(T)\) has
\(B_k=o(n)\) on one row.

For unrestricted Catalan rows (3) need not count full rows, even
with the masks given forever and bounded prefix heights. On
\(10r+1\) sites take r independent blocks
\[
               (1,4,1,2,1,0,z,1-z,0,0),\qquad z\in\{0,1\},
\]
then a final one. Each block is balanced and satisfies the prefix
condition. Its first five cells follow the cycle
\[
  14121,\quad 24120,\quad 34101,\quad 44001,\quad 50301.
\]
The rightmost pile in that part is always at most one. All other
ones are stationary and isolated. Hence \(2^r\) distinct rows have
identical masks and currents for all time. This uses different
cycles and gives no such example on a single packed lap.

## A density bound on the line

Start on the integer line with any spatially stationary law of
finite mean. The local rule is the infinite inverse update. For
\(k,T\ge1\),
\[
 \mathbb E\,d_0
 \ \le\ \mathbb E\left[\left(\frac1k\sum_{j=0}^{k-1}x_j(0)-1\right)_+\right]
              +\frac{2(k-1)}{1+\lceil T/2\rceil}.               \tag{4}
\]
No invariance in time is required. Restrict a sample to N original
sites with N divisible by k and pad on the right with its mass
in zeros. Every interval charged by (1) meets the original input
and at most one extends beyond it. Thus the number of intervals
is at most \(N/(1+\lceil T/2\rceil)+1\). Apply the block argument
at the initial row, keeping the division into k-blocks and padding
blocks. The local error at each site at distance \(2T+2\) or more
from either end agrees with the infinite calculation by locality.
Take expectations, divide by N and send N to infinity.

In particular under spatial ergodicity with density at most one,
the error tends to zero in mean. First let T grow and then k in
(4), using convergence of the spatial averages in mean. The latter
follows by truncation and the mean ergodic theorem on bounded
variables. Without ergodicity the same argument gives the expected
positive part of the limiting spatial density minus one as an upper
bound on the limiting mean error.

For a law stationary in space and time with spatial density at
most one almost surely, **the entire excess and current fields are
determined almost surely by the collision masks**. Use past windows
ending at a fixed time. The estimates increase as the past grows,
by monotonicity of the update, and converge in mean to the true
excess. Take the intersection over sites and ticks. This proves
almost sure eventual exactness of integer estimates, without
claiming a detectable stopping time. The assertion allows
positive time entropy such as in the
[critical shift](critical-shift.md).

## An exponentially weighted correction code

On a width-n Catalan trajectory give the masks on ticks
\(0,\ldots,T\), \(T\ge1\). At each site apply the
[certifying decoder](rank-mask-transport.md#certifying-a-flux-from-the-masks-alone).
For just the sites where it asks for more history, give \(a_j(T)\)
in unary, a string of that many ones followed by a zero. The decoder
knows the set of sites before reading these bits, so the code is
prefix free conditional on the masks. Write Y for its length. It
provides all excesses at both parities, hence all current values
at T and at all later supplied mask ticks. In an even sector it also
provides the full row at T.

**Theorem.** For absolute constants \(c,C>0\),
\[
       \sum_x \exp(cY(x))\le C\alpha^n
                           \exp(C n e^{-cT}).                    \tag{5}
\]
As usual sum over all Catalan rows with \(\alpha=4\), or the two
even sectors with \(\alpha=\sqrt{27/4}\). In particular rows
needing d or more bits cost at most the right hand side times
\(e^{-cd}\). This controls many simultaneous failures of the
test, even if T grows much more slowly than \(\log n\).

### Local exponential moments

We may assume \(T\le2n\) since otherwise every site certifies.
Use independent input cells or aligned pairs from the
[bounded-window proof](rank-mask-transport.md#a-bounded-window)
at the critical parameter. Use unrestricted normalized geometric
laws at incomplete ends. A valid row in a fixed sector has
probability at least \(c_0\alpha^{-n}\), where \(c_0>0\) is
absolute.

Divide the output sites into consecutive blocks of length T with
a possible shorter last block. Whether a site i needs correction
and how many bits it costs depends on an input interval contained
in \([i-2T-3,i+T+3]\). Indeed the backward search only stays or
steps left, and the forward rule has radius one. Clip this interval
at the physical ends and complete pairs at internal ends.
Count the event at i only on local words admitting some valid
Catalan completion. Its probability under the unrestricted
product law is \(O(e^{-c_1T})\). This is the local weight estimate
in [removing the width restriction](rank-mask-transport.md#removing-the-width-restriction)
applied to the stopping test. In detail the interval still has
length at most \(3T+O(1)\). After padding a typical word the test
has identical input data and fails in a row of width at most
\(6T\). The path bound at that width, summed over the possible
starting sites of a path at time one, pays the exponential factor.
The same prefix deviations and padding costs apply. Bounded T
is covered by increasing the constant.

For a block B use the union of its input intervals, enlarged to
include all sites within distance T of B. Define \(Z_B\) to be
zero unless some such correction event occurs in B, and otherwise
T plus the total mass in this enlarged interval. This bounds the
bits for B on valid rows, since particles move at most one site
per inverse tick by the flux rule. In particular at a positive site
the possible departures to its two sides sum to at most its pile.
The probability of the event is at most \(CTe^{-c_1T}\).
The mass in \(4T+O(1)\) independent cells or paired cells has
exponential moment at parameter \(\lambda\) at most
\(\exp(C_1\lambda T)\) for small positive \(\lambda\), since each
independent draw has a finite exponential moment. Cauchy-Schwarz
therefore gives
\[
                        \mathbb E e^{\lambda Z_B}
                           \le 1+C e^{-c_2T}
\]
by choosing \(\lambda\) sufficiently small.

A constant number R of colors suffices to make the enlarged
intervals of same-colored blocks disjoint, including their pairs.
Use Hölder over the colors and independence within each color
to bound the moment of \(\sum_B Z_B\) at parameter \(\lambda/R\)
by \(\exp(C n e^{-c_2T})\). Restrict to valid rows and sum over
the two alignments if needed. This proves (5).

### What a large packed lap would imply

For any distribution \(\mu\) on the rows in (5) let
\(\delta=n\log\alpha-H(\mu)\), with entropy in nats. Then
\[
                       \mathbb E_\mu Y\le
                        C(1+\delta+n e^{-cT}).                \tag{6}
\]
Indeed apply Jensen to \(e^{cY(x)}/\mu(x)\) under \(\mu\) and
use (5). For a uniform packed phase \(\delta=\log(\alpha^n/p_n)\).

If an even packed lap has \(\delta=o(n)\), **any diverging
number of mask ticks** gives joint Shannon entropy
\(\log p_n-o(n)\) across the full width. Given the masks the
conditional entropy of the final row is at most
\((\log 2)\mathbb E Y\) by the conditional code, and the row
determines the phase. This complements the
[low entropy on short spatial intervals](paired-critical.md)
under the same hypothesis. At odd widths (6) bounds the
conditional entropy of the full current vector, with no assertion
about static singletons.

The [tests](test_rank_mask_errors.py) encode and decode the
correction bits on every Catalan row through width eight. Neither a
small average correction cost nor a large joint entropy controls
the maximum individual factor score required by the
[packed counter](rank-local-pairs.md).
