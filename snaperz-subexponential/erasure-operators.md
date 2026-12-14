# Bounding activation by complete erasures

Let \(V_{h-1}(z)\) count rows activated on all sites during the first
h ordinary outputs. Let \(\rho_{h-1}\) be its exponential growth rate
by width at this fixed horizon. There are absolute constants \(c,C>0\)
such that, for all \(h\ge1\),

\[
   V_{h-1}\left(\tfrac14\exp(c e^{-C\sqrt{\log(2+h)}})\right)
     \le 4,\qquad
   \rho_{h-1}\le 4\exp(-c e^{-C\sqrt{\log(2+h)}}).             \tag{1}
\]

This improves the [previous fixed-horizon gap](terminal-rank-transfer.md#quantitative-growth-for-variable-horizons)
at zero excess. In particular at every polynomial activation
horizon the width-n count is at most \(4^n\exp(-n^{1-o(1)})\).
The gap can shrink to zero, so the limiting atom growth rate
\(\beta\) could still be four.

The proof uses the [renewal estimate](rank-release-renewal.md) for
**complete erasure** by G. A row can activate at every site long
before G erases it. A signed cancellation transfers the estimate
without requiring comparable times for individual rows.

## The signed update

Work on finite signed sums of infinite bit streams with the sum of
absolute coefficients as norm. Use maps linearly, composing from
right to left. Let \(L_w\) prepend the finite word w and P be
[singleton insertion](erasure-polynomials.md). Thus \(P L_0=L_1\).
Set

\[
                B=L_0+z L_1-z L_0 P .
\]

Applied j times to any one stream, the signed weights of length-j
prefixes are exactly the [deletion polynomials](erasure-polynomials.md#one-step)
\(q(w)\), by causality of P and the recurrence. In particular
the weight of \(0^j\) is \(\delta_j=1/V_{j-1}(z)\) as a formal
series for positive j.

Let \(H(x)\) be the time to empty under G and \(v_j(x)\) its
length-j deletion record with zero padding. Put

\[
 T_j=\sum_{H(x)\le j} z^{|x|}L_{v_j(x)},\qquad
 D_j=\sum_{H(x)\le j} z^{|x|},\qquad T_0=\mathrm{Id},\quad D_0=1.
\]

Thus D is the [maximum output likelihood ratio](erasure-traffic.md#likelihoods-from-the-empty-row).
There are polynomials \(U_s\) in z with nonnegative operator
coefficients (sums of stream maps) satisfying

\[
           B T_j=T_{j+1}-U_{j+1},\qquad
           \operatorname{mass}(U_s)=D_s-D_{s-1}.                \tag{2}
\]

Here mass is the total coefficient on any point input.
Indeed \(zL_1 T_j\) gives all complete records through time
\(j+1\) starting with one, by taking the predecessor
\(I(x\Vert1)\) where I denotes the inverse sweep.
The \(L_0 T_j\) term gives those starting with zero, plus
illegal continuations when x ends in a singleton.

To see the cancellation, start with \(H(y)\le j\) and run P on
\(v_j(y)\). Its first j outputs give \(v_j(y\Vert1)\) by
[queue composition](lazy-deletion-counting.md). Its residual
queue is exactly \(G^j(y\Vert1)\), since y has erased. If empty,
P passes the rest of the input forever. The term
\(-zL_0P L_{v_j(y)}\) with weight \(z^{|y|}\) then cancels the
illegal zero continuation for \(x=y\Vert1\). Every such x occurs
since erasure by j implies the same for its balanced prefix y.
The remaining subtractions, those with nonempty residual, form
\(-U_{j+1}\). Since B preserves mass, (2) follows.

## A coefficient bound

Write \(M\preceq F\) if for every degree n the operator norm of
\([z^n]M\) is at most \([z^n]F\). For every \(0\le j\le h\),

\[
       B^j=T_j-\sum_{s=1}^j B^{j-s}U_s,
       \qquad B^j\preceq \frac{D_h}{2-D_h}.                    \tag{3}
\]

The first identity follows by telescoping (2). For the second,
induct on j. The right side of the identity is dominated by
\(D_h+(D_h/(2-D_h))(D_h-1)\) by the mass formula, equal to the
claimed bound. The reciprocal is expanded at zero.

## Transferring the gap

At \(a=1/4\), \(D_h(a)\le 2-\eta\) for an absolute \(\eta>0\)
since the Catalan sum is two and some rows never erase, for
example \((1,2,1,0)\). For

\[
           b_h=\tfrac14\exp(c e^{-C\sqrt{\log(2+h)}})
\]

with C large and c small, the [renewal bound](rank-release-renewal.md)
gives \(D_h(b_h)-D_h(a)=o(1)\). Indeed the summand at width
\(n\le h\) in \(D_h(b_h)\) is bounded by

\[
  C_0 \exp(-c_0 n e^{-C_0\sqrt{\log(2+h/n)}}
                         +n\log(b_h/a)).
\]

Choose \(C\ge C_0,\ c\le c_0/2\). Above
\(n=\exp((C_0+1)\sqrt{\log(2+h)})\) the resulting tail is o(1)
by geometric summation. Below that cutoff take \(C>C_0+1\).
The weight ratio tends uniformly to one and \(D_h(a)\le2\).

Consequently for every \(a\le r\le b_h\) and every \(1\le j\le h\)
the signed coefficient estimate (3) gives

\[
 |\delta_j(r)-\delta_j(a)|
 \le\frac{D_h(b_h)}{2-D_h(b_h)}-\frac{D_h(a)}{2-D_h(a)}=o(1).
\]

At a we have \(\delta_j(a)\ge1/2\) by the Catalan bound.
Decreasing c to handle finitely many h gives
\(\delta_j(r)\ge1/4\) throughout. The nonnegative series for
activation converges up to \(b_h\), by the
[positive quotient argument](erasure-law.md#why-the-first-failure-must-occur-at-a-zero-record).
This proves (1).

Run `python3 -m unittest test_erasure_operators` for direct
checks of (2) through eight ticks with every four-bit tail
and of (3) on prefix probabilities through ten ticks.
