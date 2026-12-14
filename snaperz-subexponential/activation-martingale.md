# A martingale at the first unoccupied site

Take independent occupancies with probability \(2^{-j-1}\) for value
\(j\ge0\), starting at a closed left boundary. Use the inverse
sweep. Let \(W_h\) include the first site which stays zero at times
\(0,\ldots,h\). Write \(M_h\) for the initial mass through that
site and put

\[
     S_h=1+M_h-W_h.
\]

Thus a zero at the first site gives \(S_h=0\). The [finite stopping
word law](mass-kernel-launch.md#the-finite-stopping-words) gives
\(S_h=D_h\) under the particle law conditional on positive mass.
Both quantities include a correction for the final zero. Use
\(W,M,S\) for the infinite-horizon versions.

**Theorem.** \(S_h\) is a nonnegative martingale for the revealed
initial words. It converges almost surely to \(S\), and

\[
  \mathbb E S_h=1,\qquad
  \mathbb E S_h^2=1+2\mathbb E W_h,\qquad
  1-\mathbb E S=a,
\]

where \(a\) is the [square-root tail parameter](peak-gap-moments.md#the-critical-block-tail-and-the-mean-number-of-permanent-zeros).
It also has a ring formula. For a finite occupancy word \(u\) let
\(w(u)=2^{-|u|-\sum u}\) and \(r(u)=\sum u-|u|\). Write

\[
  J_r=\sum_{r(u)=r} \frac{w(u)}{|u|}
       [u\text{ has a permanent zero on the inverse ring}].
\]

Count labelled nonempty words. With \(E(t)=\sum_{n\ge0} E_n t^n\)
for the erodible counts, including the empty row,

\[
  a=E(1/4)\exp\left(-\sum_{r\ge1}J_r\right).                 \tag{1}
\]

In particular \(a=0\) exactly when those ring weights have divergent
sum. This leaves both the value of \(a\) and the packed period open.

## Extension by a fresh word

Each \(W_h\) is a spatial stopping time. Only the prefix through a
zero is needed to test its first activation. A run of \(h+1\)
initial zeros gives a separator through \(h\), so \(W_h\) has an
exponential tail for fixed \(h\). Moreover, a first strict deficit
of mass relative to length is a zero after a balanced Catalan
prefix or at the very first site. Such a zero is permanent.
The centered random walk of surplus reaches a negative value
almost surely. Hence \(S_h\ge0\) and the words eventually stabilize
at a finite word. Spatial stopping of the centered walk and its
square minus twice the length gives the martingale and the two
finite-horizon moments. In the limit the stopping law conditional
on positive mass gives \(\mathbb E S=\mathbb E D/2=1-a\).

For \(h\ge1\) write \(A_h\) for the event that the last site of the
old word first activates at time \(h\), and \(b_h=\Pr(A_h)\).
This event is known from the revealed word at \(h-1\).
If it fails the word stays. Otherwise that word is followed by
an independent stopping word at horizon **h**. Indeed the
separator stays zero at all inputs up to the activating sweep,
so the right side evolves from a closed left boundary through
its output. Thus on \(A_h\) the recursion is

\[
 W_h=W_{h-1}+W'_h,\qquad S_h=S_{h-1}-1+S'_h,                \tag{2}
\]

where the primes denote a fresh copy. In particular

\[
 \mathbb E W_h=2\prod_{j=1}^h (1-b_j)^{-1}.
\]

The mean length is finite exactly when \(\sum b_j<\infty\).
By [renewal](peak-gap-renewal.md) this is equivalent to positive
density of permanent zeros on the critical stationary line.

### Following the surplus under the conditioned law

On prefixes of length \(m\) avoiding strict deficits, multiply
probabilities by one plus the surplus at \(m\). Give all other
prefixes weight zero. This defines the positive conditioned law
since downward steps have size at most one. At \(W_h\) the multiplier
is exactly \(S_h\), with no mass missing by the finite mean identity.
At \(W\) summing over finite words gives mass \(1-a\). Hence the
probability of no permanent zero is \(a\).

For comparison, conditional on a positive initial site in the ordinary
law, start at its first particle and read geometric gaps. The first
permanently free cut has rank \(N=M\). After the final zero, the
distance to the next particle is an independent \(L\) with
\(\Pr(L=l)=2^{-l}\) for \(l\ge1\). Hence the
[gap walk](peak-gap-moments.md#two-probabilities-from-the-same-finite-table)
has \(Z_N=M-(W+L-1)=S-L\). Averaging its nonnegative-path
multiplier gives
\(\sum_{l=1}^S2^{-l}(S-l+2)/2=S/2\), the same finite-word mass
as in the site calculation with the initial positive probability \(1/2\).

At an activation with \(S_{h-1}=d\), sample the suffix in (2) as
follows. With probability \(1-1/d\) use the ordinary law. With the
remaining probability use the positive conditioned law. Call the
second choice a change. This gives the correct conditional density
\((d-1+S'_h)/d\). The expected number of changes through \(h\) is
\(\sum_{j=1}^h b_j\), by cancellation of the old multiplier \(d\).
Almost surely there are infinitely many changes exactly when there
is no permanent zero. Indeed from any fixed horizon, paths without
further changes have subprobabilities dominated by the ordinary
fresh-tail law, under which the word stabilizes almost surely.
Take the countable union over horizons.

## The ring formula

Put \(P_h(s)=\mathbb E s^{S_h}\) and
\(R_h(s)=\mathbb E[1_{A_h}s^{S_{h-1}-1}]\). For \(0\le s<1\),
(2) gives

\[
  P_h(s)-s=\frac{P_{h-1}(s)-s}{1-R_h(s)}.
\]

At horizon zero the positive run before the first zero gives
\(P_0=(2-s)/(3-2s)\). By [cutting a ring at its last activations](peak-gap-moments.md#reading-launches-on-a-ring),
\(-\log(1-R_h)\) counts the rings covered first at time \(h\)
with weight \(w(u)s^{r(u)}/|u|\). All-positive rings contribute
\(\log((4-2s)/(3-2s))\) by summing a positive letter first.
All covered rings have nonnegative excess. At excess zero
their total weight is \(\log E(1/4)\) by the
[sorted decomposition](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row).
At excess \(r>0\) the weight of all rings is \(1/r\), by the
[binomial sum](peak-gap-moments.md#ties-and-a-pointwise-upper-bound).
Thus the covered ones have weight \(1/r-J_r\). Multiplying over
horizons, including the all-positive factor, gives

\[
 \frac{\mathbb E s^S-s}{1-s}
    =\frac{E(1/4)}{2-s}
      \exp\left(-\sum_{r\ge1}J_r s^r\right).
\]

The left side tends to \(1-\mathbb E S\) by monotone convergence
of \((1-s^S)/(1-s)\). This proves (1).

The [tests](test_activation_martingale.py) check the fresh-word
identity through five sweeps, the gap multiplier and the ring
identity with a formal cost variable through total cost 13.

## What survives every short continuation

A **covered** finite word is one in which every site is positive
at some time under closed inverse sweeps. This property is
prefix-closed, since first activation only uses the prefix through
that site. Covered words have nonnegative excess. Include the
empty word. Let

\[
  B_r=\sum_{u\ \mathrm{covered},\ r(u)=r} w(u).
\]

Write \(c(v)=|v|+\sum v\). The following two sums are finite,
both over covered words \(u\) of excess \(r\ge2\).

* The total weight of words for which **some** continuation
  \(v\) with \(c(v)\le\log_2 r\) fails coverage of \(uv\).
* The total weight times the probability that a fresh random
  continuation fails within its first \(\lfloor r/2\rfloor\) sites.

Indeed choose one failure in the first case, truncating it at
the first permanent zero. The result \(z=uv\) is a permanent
stopping word. Put \(d=1+r(z)\), so \(d\ge1+r-c(v)\ge r/2\).
All preimages of \(z\) have distinct costs \(c(v)\), hence

\[
  \sum_{u\mapsto z}w(u)\le w(z)\sum_{j\le\log_2(2d)} 2^j
                     \le4d\,w(z).
\]

Sum using \(\mathbb E S\le1\). For random continuation each such
pair contributes just \(w(z)\). Here \(d\ge1+r-|v|\ge r/2\),
so the distinct positive lengths \(|v|\le d\) cost at most
\(d\,w(z)\) in total.

One consequence concerns the rings of (1). For excess \(r>0\),
normalize ring weights \(w(u)/|u|\) to a probability by multiplying
by \(r\). If \(a>0\), the failure probabilities of the following
test are summable with weights \(1/r\).

1. The ring must have a unique last activation site at positive time.
2. Cut after that site. The resulting word must admit **every**
   continuation of cost at most \(\log_2 r\) without a permanent zero.

Indeed (1) charges permanent zeros. All-positive words cost a finite
total by their generating function above. The
[bound on ties](peak-gap-moments.md#ties-and-a-pointwise-upper-bound)
does the same for multiple last sites. The remaining rings rotate
to covered words ending at the unique last site, and that marking
cancels the divisor \(|u|\). Apply the first sum just proved.

### A criterion for a stretched exponential saving

Fix \(0<C<2\), \(K\ge0\), and \(\eta>0\). Suppose that at every
sufficiently large excess \(r\), words accounting for at least
\(\eta B_r\) admit a continuation of cost at most \(C\log_2 r+K\)
which fails coverage. **This hypothesis is open.** Then

\[
  \|S\|_k=O(k^{2/(2-C)}),\qquad
  p_n\le S_n^{\rm basin}
      \le 4^n\exp\!\left(-\Omega(n^{(2-C)/(6-C)})\right).          \tag{3}
\]

Here \(S_n^{\rm basin}\) counts the entire stopped basin. For example
the cost \(\log_2 r+K\) would give a saving
\(\exp(-\Omega(n^{1/5}))\). This would still leave exponential
work for the direct period counter.

To prove the criterion, put \(G_r=1-\mathbb E\min(S,r+1)\) for
\(r\ge0\) and \(G_{-1}=0\). Then

\[
 B_r=2G_r-G_{r-1},\qquad
 G_r=a+\mathbb E(S-r-1)_+.                                    \tag{4}
\]

In fact, extending a covered prefix by one random site gives
either a nonempty covered prefix or a permanent stopping word.
With \(B(s)=\sum B_r s^r\) this says

\[
 \frac{B(s)}{2-s}=s(B(s)-1)+\mathbb E s^S .
\]

Thus \(B(s)=(2-s)(\mathbb E s^S-s)/(1-s)^2\), giving (4).
The formal operations are justified, for example, by counting
all visits to each surplus level before the first strict deficit
of the unconstrained walk. After a visit to \(r\), a run of
\(r+1\) zeros kills it with positive probability before any return.
In particular (4) gives \(0\le B_r\le2\).

Use the deterministic charging proof with the larger cost budget.
For all sufficiently large \(r\), a witness yields
\[
   r\le d+A\log(d+1),\qquad
   \sum_{u\mapsto z}2^{c(v)}\le A d^C
\]
for a fixed \(A\). This uses \(d\ge r/2\) beyond a fixed cutoff.
Consequently for any \(p>-1\), finiteness of
\(\mathbb E S^{p+C}\) with \(p+C\ge1\) implies
\(\sum_{r\ge1}r^p B_r<\infty\). For \(p\ge1\) the quantitative form is

\[
 \sum_{r\ge1}r^p B_r
 \le A' \mathbb E S^{p+C}+
         (A'p\log(p+2))^{p+C}.                               \tag{5}
\]

Indeed when \(d\ge p\log(p+2)\), the ratio \((r/d)^p\) is bounded
uniformly. Smaller \(d\) and the fixed exceptional excesses are
covered by the second term. Constants here may depend on the
hypothesis.

By (4), \(G_r=\sum_{j=0}^r 2^{j-r-1}B_j\), so any such finite
moment sum also gives \(\sum_{r\ge1}r^p G_r<\infty\). This forces
\(a=0\) and \(\mathbb E S^{p+2}<\infty\), by summing
\(r^p(S-r-1)_+\). For \(p\ge1\) the convolution gives

\[
 \sum_{r\ge1}r^p G_r\le
   3\sum_{j\ge1}j^p B_j+(A''p)^{p+2}.
\]

For \(j\ge4p\) use \((r/j)^p\le\exp((r-j)/4)\), and for
\(j<4p\) use \(B_j\le2\) and the geometric tail. For \(d\ge8(p+1)\),
the integers between \(d(1-1/(p+1))\) and \(d(1-1/(2(p+1)))\)
contribute at least \(c\,d^{p+2}/(p+1)^2\) to
\(\sum_{r\ge1} r^p(d-r-1)_+\), for an absolute \(c>0\).
Combining these estimates gives

\[
 \mathbb E S^{p+2}\le A_1 p^2\mathbb E S^{p+C}
             +(A_1p\log(p+2))^{p+2}.
\]

Start at \(p=1-C>-1\) and increase by \(2-C\) each time.
The qualitative bounds start the induction from \(\mathbb E S\le1\).
For the quantitative bound take \(\gamma=2/(2-C)>1\).
Induct with \(\mathbb E S^k\le(A_2 k^\gamma)^k\) for \(k=p+2\).
The first term costs a fraction at most \(A_1/A_2^{2-C}\)
since \(\gamma(2-C)=2\). The second fits by increasing \(A_2\),
as do the finitely many starting terms. Monotonicity of norms
gives the bound at intervening orders.

Finally the spatial walk of one plus surplus stopped at \(W\) is
nonnegative with terminal mean one, so each value is the conditional
mean of \(S\). Its maximum has tail at most
\(\exp(-\Omega(x^{1/\gamma}))\) at \(x\) large by the martingale
maximal inequality applied to powers and the moment bound.
Without reaching \(x\), survival to length \(n\) requires the
unrestricted walk to stay in an interval of width \(x\).
Every independent block of \(\lceil x^2\rceil\) increments has a
probability bounded below of displacement greater than \(x\),
by the central limit theorem. Thus

\[
 \Pr(W\ge n)\le
   \exp(-\Omega(x^{1/\gamma}))+O(\exp(-\Omega(n/x^2))).
\]

Take \(x=n^{\gamma/(2\gamma+1)}\). Since \(M=W+S-1\), the same
tail bound holds for \(M\). Every basin row of mass \(n\) contributes
at least \(4^{-n}/2\) to \(\Pr(M=n)\) by the stopping word law.
This proves (3).
