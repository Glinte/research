# How far can a complicated collision history be confined?

The [matching forests](rank-offset-forest.md) concentrate many
observations at one site. There is also a spatial restriction.
If even one collision mask has exponential factor ratio, then
either linearly many masks do, or exponentially many alignments
are necessary on a large set of surrounding edges. In the last
case **each** pair crossing a whole interval of cuts may need
to be considered. We can make this precise for the paired
collision ratio D as well.

Use the inverse packed lap with the root at time zero. Number
the sites from zero. The mask \(M_i\) is one when both sites
\(i-1,i\) have positive occupancy. Use \(M_0=M_n=0\). Also
allow its reflection
\[
                    N_i(t)=M_i(-t\bmod p).
\]
The root agrees at time zero. For any word W let \(g(W)\)
be the maximum distinct length-k factor count divided by k
over positive k without wrap, taking at least one. Use the same
notation for joint words of two or more fields. Write
\(E_i=g(M_i)\), \(E=\max_i E_i\), and
\(D=\max_{j<n}g(M_j,M_{j+1})\).

For two words U,V let \(H(U,V)\) be the
[offset count with margins](rank-offsets.md#requiring-agreement-around-the-patterns).
Use the version with middle m-words of least period greater
than \(m/8\). It counts how many different nearby displacements
occur between copies of two fixed patterns. Always take at
least one, including for exterior masks.

## Three possibilities

Fix \(\epsilon>0\). There is \(c>0\) depending only on
\(\epsilon\) such that at every sufficiently large n with
\(D\ge2^{\epsilon n}\) at least one of the following holds.

1. At least cn edges have \(E_i\ge2^{cn}\).
2. At least cn edges have \(H(M_i,N_i)\ge2^{cn}\).
3. There are two sets L and R of at least cn edges each,
   the first strictly to the left of the second, such that
   **for every** \(l\in L,\ r\in R\)
   \[
        \max\{H(M_l,M_r),H(N_l,M_r)\}\ge2^{cn}.
   \]
   The orientation attaining the bound may depend on the pair.

The edges witnessing any of these alternatives can all be taken
in a small linear neighborhood of the site with large ratio.
The result applies directly when \(E\ge2^{\epsilon n}\) by
taking a site incident to a large edge. Near the head only
the first alternative is needed. Near the right end one of
the first two suffices. Here ‘near’ means within a sufficiently
small fixed fraction of n depending on \(\epsilon\).

In particular a sufficient test for the
[two-mask counter](rank-local-pairs.md) allows exceptions. For
each \(\eta>0\) it suffices to have

* \(o(n)\) edges with \(E_i\) or \(H(M_i,N_i)\) at least
  \(2^{\eta n}\), and
* \(o(n^2)\) ordered pairs \(l<r\) meeting the displacement
  threshold \(2^{\eta n}\) in either orientation.

The proof below also gives a different test using only a sparse
grid of edges. None of these growth conditions is proved here.

## The two exterior edges of a strip

Fix any physical sites \([l,r)\) of width \(d=r-l\ge1\).
Write X for the inverse occupancy trajectory. Let \(F_i\)
denote the signed flux **to the right** across edge i. With
\(S_i=[X_i>0]\), the inverse update gives
\[
 F_i=X_{i-1}(1-S_i)-S_{i-1},\qquad
 X_j(t+1)=X_j(t)+F_j(t)-F_{j+1}(t).
\]
Exterior fluxes vanish. In particular
\(F_i=-1\) on a collision. On a noncollision, \(F_i\)
equals the excess over one of the pile at \(i-1\), or zero
if empty. So the strip evolves from its initial row given just
the **left flux** \(F_l\) and the **right mask** \(M_r\).
At the right end the left pile of that edge is in the strip,
so the mask suffices to compute \(F_r\).

On the packed lap the left flux can be read from \(M_l,N_l\)
and a single initial mass. Put
\[
 P(t)=\sum_{j<l} X_j(t),\qquad b(t)=t+n-P(t).
\]
Take cyclic extensions of both masks. Then
\[
    b(t+1)-b(t)=1+F_l(t),\qquad
    N_l[b(t),b(t+1))=
       \begin{cases}
           \text{empty} & M_l(t)=1,\\
           0\,1^{F_l(t)} & M_l(t)=0 .
       \end{cases}                                           \tag{1}
\]
Indeed the [reflected support rule](support-mirror.md#what-one-edge-sees)
reads the reflected pairs at times a from \(t-P(t)+1\)
through \(t+1-P(t+1)\), inclusive. Each such pair lies at
inverse time \(1-n-a\), so its collision bit is \(N_l(a+n-1)\).
The four emissions there give (1), including zero flux. At
the two exterior edges (1) is immediate.

Starting at t, the two masks determine the fluxes of k ticks
given \(P(t)\). On each noncollision consume one zero of the
reflected mask and then all immediately following ones. The
next emission of positive length always starts with zero,
since b is unbounded and nondecreasing. All required symbols
including the final lookahead lie in \([t,t+k+n]\) because
\(u\le b(u)\le u+n\).

Consequently for the **whole joint word** of all masks from
l through r,
\[
 g(M_l,\ldots,M_r)\le
   2(n+1)(n+2)\binom{n+d}{d}\, g(M_l,N_l,M_r).              \tag{2}
\]
The initial mass has \(n+1\) possibilities and the strip row
at most \(\binom{n+d}{d}\). A cyclic factor of length \(k+n+1\)
in the three exterior readings suffices with these data.
Wrapping adds at most \(k+n+1\) starts, also when the length
exceeds p. Finally \((k+n+1)/k\le n+2\).

## From three readings to offset counts

For any three fields X,Y,Z, the
[three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
bounds \(g(X,Y,Z)\) by a polynomial in n and the three pair
ratios. Indeed use X and Y as its two shared fields, and use
Z for both auxiliary readings and the desired output. The
ambiguity is one. Each pair ratio supplies a grammar polynomial
in n and that ratio by the [factor construction](local-history.md#4-bounding-the-number-of-phrases),
since \(p<4^n\). Equivalently, one can bound the grammar size
directly by grouping shortest fresh phrases into dyadic lengths
and balancing the resulting copies.

Apply the [offset theorem](rank-offsets.md) to each pair in
(2). We have \(g(N_l)\le E_l+1\) since the reflection differs
from reversal by a one-position rotation. Put
\[
  A(l,r)=\max\{E_l,E_r,H(M_l,N_l),H(M_l,M_r),H(N_l,M_r)\}.
\]
An absolute constant C suffices for
\[
      g(M_l,\ldots,M_r)\le
        \binom{n+d}{d}\big(2n A(l,r)\big)^C.                 \tag{3}
\]
For \(l=0\), the triple in (2) reduces directly to \(M_r\).
For \(r=n\), it reduces to the left edge and its reflection.

Take **any** partition of the sites into consecutive strips
of width at most d, and let A be the largest \(A(l,r)\) over
just its strips. Every adjacent mask pair is covered. This gives
\[
          \log_2 D=O\big(d\log_2(1+n/d)+\log_2(2nA)\big).
\]
Thus for \(d=o(n)\) one need only control the displayed
parameters on the grid, for example on every
\(\lceil\sqrt n\rceil\)-th edge plus the two endpoints.
The counter itself still takes only n as input.

## Proof of the alternatives

Choose j with \(g(M_j,M_{j+1})\ge2^{\epsilon n}\). Choose
\(\delta>0\) small enough that for \(d\le 2\delta n+1\),
\(\binom{n+d}{d}\le2^{\epsilon n/2}\) for all large n, using
\(\binom{n+d}d\le(e(n+d)/d)^d\).
For **every** \(l\le j<r\) of such width, (3) forces
\(A(l,r)\ge2^{\alpha n}\) with a fixed \(\alpha>0\).

Put \(b=\lfloor\delta n\rfloor\), taking \(\delta<1/4\).
If \(j<b\), take \(l=0\) and any \(j<r\le j+b\).
By (2) all b right edges have large individual ratios.
If \(j\ge n-b\), take \(r=n\) and any \(j-b<l\le j\).
All b left edges have large individual or reflected offset
counts, since offsets against a constant mask have count one.
In the remaining case use both b-element sets of edges.
If at least \(b/2\) of the left edges have large individual
or reflected offset counts, or at least \(b/2\) of the right
edges have large individual ratios, one of the first two
alternatives holds. Otherwise keep the remaining left and
right edges. Every crossing pair must satisfy the third
alternative. Decrease c to meet all size and exponent bounds.

## An averaged bound

For an explicit version allowing exceptions write
\[
  U_i=E_i H(M_i,N_i),\qquad
  V_{lr}=H(M_l,M_r)H(N_l,M_r).
\]
For \(1\le b\le n/4\), base-two logarithms give
\[
 \log D=O\left(
 b\log(1+n/b)+\log(2n)+
 \frac1b\sum_i\log U_i+
 \frac1{b^2}\sum_{l<r}\log V_{lr}\right).
\]
Indeed average the logarithm of (3) over the b by b choices at
a maximizing site in the interior, using
\(A(l,r)\le U_l U_r V_{lr}\). At either end fix one exterior
edge and average over the b choices of the other edge, since
there \(V_{lr}=1\).

The [checker](rank-spread-edges.py) verifies the reflected
decoder through two laps and also by restarting at every tick.
It checks all 2034219 strip transitions over the packed laps
through width 24, including the two exterior boundaries.

    python3 rank-spread-edges.py
