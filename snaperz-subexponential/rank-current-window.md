# A local bound on how much mass can cross a cut

Consider n particles in ordinary time. Write
\(P_k(t)=\sum_{j<k}x_j(t)\) and \(H_k(t)=P_k(t)-k\) for the
mass and surplus strictly before site k. Use \(\alpha=4\)
on Catalan rows or \(\alpha=\sqrt{27/4}\) on the union of
the two even sectors. Put
\[
  a=1/(4\log 2),\qquad
  B(\mu)=C e^{\sqrt{\log(2+\mu)/a}}\log^C(2+\mu)
        \quad(\mu\ge1)
\]
for a sufficiently large absolute C. We allow C to increase.

**Theorem.** For any fixed cut \(1\le k<n\), integer \(u\ge1\)
and integer \(T\ge0\), the number of initial rows with
\[
           \max_{0\le t\le T}P_k(t)-\min_{0\le t\le T}P_k(t)
                        \ge u
\]
is at most
\[
                  C\alpha^n e^{-u/B(\mu)},\qquad
                        \mu=\max(1,T/u).                      \tag{1}
\]
The bound also holds in inverse time. The scale of the
penalty is independent of the total width. In particular,
a change by u within a fixed multiple of u ticks costs
\(\exp(-\Omega(u))\), even very far from the ends.

A large rise traps a marker. While the mass strictly before
the original site increases, the surplus strictly before
the moving marker can only fall. If the nearby spatial
surpluses are close, the marker must move a long way left.
A large drop can be turned into a rise by reflecting time on
a diagonal depending on the mass at the cut.

## Counting pulls with few pushes

Fix \(\mu\ge1\). Choose b as in
[time per growth](rank-erasure-weights.md#time-per-growth)
and \(q=b\lceil(\log b)^{10}\rceil\). Thus \(q\le B(\mu)\).
For either unit system, growth-first records on a given
word with \(q\le r\le2q\) growths have normalized total
weight at most \(e^{-4}\), using
\[
               \lambda^{-r}e^{-h/(q\mu)}
\]
for duration h. Here \(\lambda=\alpha\) in ordinary units
and \(\lambda=\alpha^2\) in paired units. At \(r<q\) use
\(Cq\mu\) by [summing the bounded normalized cost per duration](rank-erasure-scales.md#fixed-duration-including-initial-waits).
Write \(L=\log(2+\mu)\).

Start a [marker](rank-trace-prefix.md#two-directions-of-replay)
at a specified positive site k. Fix a sufficiently large
absolute K and an integer \(d\ge KqL\).
We claim the number of starts for which it makes d pulls
within \(d\mu\) ticks with at most \(d/(KqL)\) pushes up
to pull d is bounded by
\[
                         C\alpha^n e^{-c d/q}                 \tag{2}
\]

Stop on pull d, having made p pushes. Retain the initial
suffix from k and the residual prefix before the marker.
Their total length is \(n-d\) and their total mass is
\(n-d-p\), since a push or pull consumes one unit of prefix
mass. The [pile series](rank-trace-prefix.md#a-uniform-surplus-bound)
at \(z=1/2\) or \(1/\sqrt3\), respectively, gives at most
\(C\alpha^{n-d}z^p\) choices for this pair of words, including
the possible alignments.

Use [reverse instructions](rank-ordered-capacity.md#separating-pushes)
to restore the initial prefix from the residual one. Split
at pushes into \(p+1\) runs. Apply the
[paired trimming rule](rank-ordered-capacity.md#pairing-the-runs)
when needed, losing at most two physical ticks per run.
After an optional initial string of waits each remaining
run is growth-first. There are at least \(d/2-(p+1)\)
growth units left. Group each run of at least q growths
into \(\lfloor r/q\rfloor\) blocks of sizes q through \(2q\)
where r is its growth count. Attach waits to their growths.
The number of blocks is at least
\[
                  d/(2q)-(p+1)/q-(p+1)\ge d/(3q)
\]
by choice of K. Read in order so the starting word of each
block is known.

The trims, any initial waits and runs shorter than q cost
at most \((Cq\mu)^{C(p+1)}\) in normalized weight, using a
geometric sum for initial waits. The lists of growth counts
cost at most \(\binom{d+p+1}{p+1}\) and determine the
grouping. Summing over p gives combined log overhead at most
\(d/(6q)\) for sufficiently large K. Indeed
\(\log(q\mu)=O(L)\), \(p+1\le2d/(KqL)\), and
\[
 \log\binom{d+p+1}{p+1}
       \le (p+1)\log(e(1+d/(p+1)))
       = O\left(\frac{d\log(2+KqL)}{KqL}\right).
\]
The number of possible p costs at most \(1+d/(KqL)\)
choices. Restoring time weights costs at most \(e^{d/q}\)
and growth factors cost at most \(\alpha^d\), so the blocks'
saving \(e^{-4d/(3q)}\) proves (2).

## A rise forces motion

Consider any rise of at least u in the window. Take the
minimum up to the higher time t, say attained at s. The
pile \(x_k(s)\) is positive. Indeed a zero run at k has
constant \(H_k\) and on leaving the run the surplus falls
by one. A run containing s would have to end before t,
contradicting minimality.

Take \(d=\lceil K u q L\rceil\), using \(\mu=\max(1,T/u)\).
Discard starts where at some time \(0\le r\le T\)
\[
     |H_j(r)-H_k(r)|>u/2\quad\text{for some }
                     \max(0,k-d)\le j\le k .
\]
This costs at most
\[
             C(T+1)(d+1)\alpha^n e^{-c u^2/d}.
\]
Indeed each difference is the centered mass of at most d
sites. Under the [normalized pile law](rank-trace-prefix.md#a-uniform-surplus-bound)
the complete blocks have centered log moment generating
function \(O(v^2)\) near zero, and the two boundary cells
cost a bounded factor. Use either sign with \(v=cu/d\).
Each admissible row has weight at least \(c\alpha^{-n}\)
and each time is a permutation of the class.

Start the marker at k at time s. Its current prefix surplus
at position j is \(H_j(r)\), which equals \(H_k(s)\) minus
the number of pushes so far. Until and including pull d this
is at least \(H_k(s)-u/2\). At time t every site of the
tested interval has surplus at least \(H_k(s)+u/2\). Thus
the marker has already made at least d pulls, with at most
\(u/2\) pushes through pull d. If \(d>\min(k,T)\) this
is impossible. Otherwise (2) applies since \(T\le d\mu\).
Take a union bound over s using reversibility.

Writing \(Q=qL\), the rise count is therefore at most
\[
             C(T+1)(d+1)\alpha^n e^{-c u/Q}.                  \tag{3}
\]

## Retiming preserves the sector restriction

Let \(D\) be the [diagonal involution](family-reversal.md#1-retiming-on-arbitrary-mass-shells).
For \(I=A^{-1}\), the position of particle i (one-based)
in Dx is its position in \(I^{i-1}x\). Also \(DI=AD\).
For \(m=P_k(Dx)\) at any interior cut this means
\[
           P_k(I^{m-1}x)\ge m,\qquad P_k(I^m x)\le m.         \tag{4}
\]
The second statement uses particle \(m+1\), or is automatic
if \(m=n\).

Suppose the good pairs of x start at site parity R, allowing
the unpaired even head and the virtual zero at the right.
We show that Dx has good pairs starting at parity \(1-R\).
In an inverse tick the prefix mass at k increases by one
if sites \(k-1,k\) are positive. If the prefix mass is odd
both sites are positive, as the cut splits an odd-odd pair.

* If m is odd then \(I^{m-1}x\) has alignment R. Its
  prefix mass in (4) cannot equal m since it would increase.
  A strict drop requires a positive pile at \(k-1\) with
  zero at k. Hence \(k-1\) is the second site of a pair
  or the even head, giving \(k\equiv R\pmod2\).
* Suppose \(k\equiv R\pmod2\) and m is even. Now
  \(I^{m-1}x\) has \(k-1\) first in a pair. That pile must
  be zero, since otherwise the next pile is positive and
  (4) fails. Particle m is therefore strictly before
  \(k-1\) in Dx as well, so the pile at \(k-1\) in Dx
  is zero.

Thus prefix masses at the new pair boundaries are even.
Inside a pair even intermediate mass forces the first pile
to vanish, and odd intermediate mass forces both piles odd.
A leftover final cell is zero since its mass is even and
at most one. This proves sector preservation.

## A drop becomes a rise

Let \(x'=A^t x\), \(c=P_k(x')\), \(p=P_k(x)-c\ge u\).
One ordinary tick can decrease this mass by at most one,
so \(p\le t\). Put \(Y=A^{-c}Dx'\). Then
\[
                 P_k(Y)\le c,\qquad
                 P_k(A^{t-p+1}Y)\ge c+p .
\]
Indeed particle \(c+1\) in Y is read at inverse time zero
on \(x'\), while particle \(c+p\) at the later time is read
at inverse time t on \(x'\). This is a rise by at least u
within t ticks. For a drop starting later than time zero,
translate the window first.

For fixed endpoints of the time interval and fixed c, Y
determines x. The number of possible c for a given Y is
at most one plus its largest rise through T, by the two
inequalities. Sum (3) for rises \(r\ge u\), also paying
\(u+1\) times (3) at u. We may use the **same** q and
\(\mu\) throughout since a rise of r still has \(T\le r\mu\).
The resulting cost, including the choices of the two times,
is at most
\[
          C\alpha^n \operatorname{poly}(u,2+\mu)e^{-c' u/Q}.
\]
Here \(q\) is polynomially bounded in \(2+\mu\) and summing
the geometric tail absorbs polynomial factors in r. The
polynomial is absorbed by reducing \(c'\) when \(u\ge C Q L\)
for sufficiently large C, since \(\log Q=O(L)\). Below that
threshold use the whole class bound. Enlarging the logarithmic
power in B now gives (1). Inverse time follows by exchanging
the two ends of the window.

The [tests](test_rank_current_window.py) check all Catalan
starts through width nine at every cut over ten ticks, including
the diagonal inequalities, the reflected rises, sector swapping
and the forced pulls at all admissible marker distances. They
also exercise a trapped marker with a push and examples in both
paired phases. The [exterior history bound](rank-trace-width.md)
uses (1) to control the push count inside a hidden interval.
