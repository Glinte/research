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
