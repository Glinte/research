# Two full covers with fresh factors on both sides

There is a single test for the [support counter](support-mirror.md#counting-from-support-words)
using **exactly the same ranks on both sides**. It needs no contact
tree, degree bound or search over tolerances for the number of lost
ranks. It allows a short overlap in the two covers. No counted word
uses any of those shared outputs.

Use ordinary outputs 1 through p, the three-bit site words
\(W_j=(S,U,LS)\), and the [component of a site](rank-gap-novel.md#the-interval-and-its-particles)
formed by joining consecutive ranks that meet somewhere in the
interval. Write B for the largest number of distinct nonconstant
length-k factors divided by k on any one site, taking at least one.
All factors stay inside the lap.

## The test

Choose one site, one power of two \(k\ge 2\), and two intervals
\([r,u]\) and \([v,t]\) with
\[
                  r<v\le u+1\le t,\qquad u-v+1\le\sqrt{k}.
\]
Require that the component of the site on **each** interval equals
its component on \([r,t]\). In particular all internal cuts of
that range meet on each interval and the exteriors stay free on
the union.

Count nonconstant k-words wholly in \([r,v-1]\) on the left and
wholly in \([u+1,t]\) on the right, using either rule throughout.

* **Private.** Count distinct words absent throughout the other
  cover, including that cover's portion of the overlap.
* **Fresh.** Count words at their first occurrence anywhere in
  the lap, taking the earliest start and breaking ties by site
  as for [pooled phrases](rank-gap-phrases.md#phrases-pooled-across-sites).
  One may also choose any one representative occurrence for each
  word in advance and use it in place of the first.

Take the smaller count divided by k, then maximize over the choices,
taking at least one. Call the result H. Either rule on its own gives
\[
       H\le B,\qquad
       \log_2 B\le \log_2 H+O\!\left(\sqrt{n\log(2n)}\right).    \tag{1}
\]
Thus a subexponential H is necessary and sufficient for
subexponential B. It would suffice for counting from n alone.
The growth of H on packed laps is open.

In the [two halves test](rank-gap-novel.md#a-two-interval-criterion)
the split is at the midpoint and each side can lose a bounded
number of particles. Here we can move the split. If the two
covers have to overlap in this proof, the overlap is between
the last meeting of one cut and the first meeting of another
(possibly the same cut). Both cuts are near the right end of
the range. Along an exponential subsequence a **constant** overlap
suffices, depending only on the exponential rate.

## Short overlap from two distant parts of a word

Fix an integer \(q\ge1\), and put
\[
    \rho=(2/3)^{1/q},\quad \beta=1-\rho,\quad
    d=\lceil q\log_2(2/\beta)\rceil,\quad K=16^d.
\]
For now fix a dyadic \(k\ge K\). Let C on an interval at one site
count its distinct nonconstant k-words in the private version, or
its chosen occurrences in the fresh version. For the private version
we will exclude the opposite cover only at the end. In either
version C is monotone, adding one output at either end increases
it by at most one, and splitting into two adjacent intervals loses
at most \(k-1\) words in the sum.

If any count is positive, maximize
\[
                       \frac{C}{(T2^w)^{1/q}}
\]
over intervals and sites with positive count. Here T is length
and w is the width of the observed component. Number the winning
outputs from 1 through T. Use C for the winning count, and write
\((a,b]\) for the winning ranks. For any subinterval J of this
interval with positive count, at the same site, we have
\[
         C(J)\le C \left(\frac{|J|}{T}2^{w(J)-w}\right)^{1/q}.  \tag{2}
\]
In particular a loss of even one rank, or using at most two
thirds of the length, brings the count down to at most \(\rho C\).
We only need to treat \(C>2k/\beta\).

For each internal cut take its first and last meeting on the
winning interval. Let F be the latest first meeting and L the
earliest last meeting. An internal cut exists since an isolated
single particle gives a constant word.

**If \(F<L\)** choose u in \([F,L-1]\) closest to
\(\lfloor T/2\rfloor\), and put \(v=u+1\). Both sides cover
the whole range. Each has count at most \(\rho C+1\). Indeed
the ordinary halves satisfy the length bound. If the left side
grew, its last tick is F and removing it omits an internal cut.
If the right side grew, its first tick is L and removing it
omits an internal cut. In either case use (2) and add one.

**If \(F\ge L\)** take \(u=F\), \(v=L\). Again both intervals
cover the entire range. Write
\[
                         I=[1,F-1],\qquad J=[L+1,T].
\]
Both counts are at most \(\rho C\) by the lost cut. Adding back
one output gives at most \(\rho C+1\) on either cover. Moreover
\[
             \min(C(I),C(J))\ge \beta C-k>\beta C/2.
\]
Indeed all but at most k starts of words counted in C are wholly
in I or J. This includes the case \(F=L\). By (2) each interval
loses at most d particles. Each also has length greater than
\(k\ge4^d\). So neither can lose any on the left. Otherwise
its left cut would be free there but meet elsewhere while a stays
free, contradicting the [closing bound in the appropriate direction](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start).

Let x attain L and y attain F. Since x is absent on J and y
on I, both lie in \([b-d,b)\). If \(F>L\), they are distinct.
For \(x<y\), cut x stays free on \((L,F]\), while y stays free
on \((L,F)\) and closes at F. Hence \(F-L-1<4^{y-x}\) by the
closing bound. For \(y<x\) use the reverse bound at L with y
free on \([L,F)\). In either case, and also when \(F=L\),
\[
                    F-L+1\le4^d\le\sqrt{k}.
\]
This proves the claimed overlap bound.

In both cases at least \(C-(\rho C+1)-(k-1)=\beta C-k\)
words qualify on the left. Remove those counted on the right
cover and all starts crossing its left boundary. In the private
version the remaining words are absent from that cover. In the
fresh version the remaining representatives are wholly on the
left. The same argument applies on the right. The positive
counts ensure both exclusive parts are nonempty. This proves
\(C/k\le (H+2)/\beta\), including the small C case.

## Padding the factor length once

Since \(p<4^n\), the maximum count C above is at least
\(2^{-3n/q}\) times the largest full-lap count at this k.
The number of distinct k-words on any one site is at most
n times the largest full-lap count, still excluding constants.
For the fresh version, this sums the chosen representatives
over all sites. The private version needs no factor n.

For any length m take k to be the smallest power of two at
least \(\max(m,K)\). Extend one occurrence of each nonconstant
m-word at a fixed site to length k at the same start. The
extensions are different and at most \(k-1\) starts are too
near the end. This also handles \(k>p\). Since \(k/m\le K\),
\[
           B\le K\left(1+n2^{3n/q}\frac{H+2}{\beta}\right).
\]
Now \(1/\beta=O(q)\) and \(d=O(q\log(2q))\). Taking q of order
\(\sqrt{n/\log(2n)}\) proves (1).

Alternatively, if \(B\ge 2^{\epsilon n}\), choose a **fixed**
\(q>6/\epsilon\). The proof gives exponentially many qualifying
words even after division by k with the overlap bounded by the
constant \(4^d\). The same proof allows any fixed positive power
of k in place of its square root by increasing the initial
dyadic threshold K.
