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

## Entropy and the time until insertion finishes

Take the [invariant deletion law](erasure-law.md) \(\mu_z\) at
\(0<z<1/\beta\), or at \(z=1/4\) even if \(\beta=4\).
Let \(N_h\) count ones in h raw deletion bits. Both \(\mathbb E N_h\)
and the entropy of the length-h record in nats are

* \(O(h^\theta)\) for some \(\theta<1\) at every interior z,
* \(O(\exp(C\sqrt{\log(2+h)}))=h^{o(1)}\) at \(1/4\).

Indeed the first h bits can be sampled by taking a covered row x
with probability \(z^{|x|}/V_{h-1}(z)\), by the
[positive quotient](erasure-law.md#a-positive-quotient-for-every-record).
The mean width bounds \(\mathbb E N_h\). For any larger r in
the convergence interval of this V,

\[
   \mathbb E |x|\le
     \frac{\log V_{h-1}(r)-\log V_{h-1}(z)}{\log(r/z)} .
\]

Use interpolation at a fixed \(z<r<1/\beta\) in the interior
and (1) at \(r=b_h\) for \(z=1/4\). The entropy of x is
\(\log V_{h-1}(z)-\mathbb E|x|\log z\). This also bounds the
entropy of the h ordinary terminal observations, since those
are a deterministic function of the h deletion bits.

Drive the singleton queue P by a sample w of this law. Let
\(M_j=1+N_j(w)-N_j(Pw)\) be its residual width after j steps,
and \(\tau\) its first empty time. There is an exact identity

\[
    z\,\mathbb E M_j=\Pr(w_{j+1}=1),\qquad
    \Pr(\tau>h)\le\frac{\mathbb E N_{h+1}}{z(h+1)} .
\]

Indeed apply \(S_*\mu_z+zP_*\mu_z=(1+z)\mu_z\) to \(N_j\),
where S shifts one bit, and use \(\Pr(w_1=1)=z\). Sum over
\(0\le j\le h\), observing that the queue stays empty once it
empties. Thus P changes only a finite prefix almost surely,
including in any interior regime with infinite records. At
\(1/4\) the empty time has every positive moment below one.
These estimates concern the invariant sampling law. They do
not bound the entropy on an individual packed lap.

## Separating two thresholds

The same operator distinguishes activation growth from unrestricted
erodible growth. For real \(z\ge0\), let \(E(z)=\lim_j D_j(z)\)
and use the operator norm on absolutely summable signed sums of
streams. Then

\[
\begin{aligned}
   \sup_j\|B^j\|<\infty
       &\quad\Longleftrightarrow\quad E(z)<\infty,\\
   \lim_{j\to\infty}\|B^j\|^{1/j}=1
       &\quad\Longleftrightarrow\quad z\le1/\beta.             \tag{4}
\end{aligned}
\]

Thus a gap between the two exponential growth rates would produce
an open interval of z with unbounded powers growing subexponentially.
These equivalences do not exclude that possibility.

### Reading complete erasures with a suffix of ones

Apply \(B^j\) to \(1^j\) and retain only outputs ending in \(1^j\).
The result is exactly \(T_j\) on this input. All operations here
read just finite prefixes, with each application of B increasing
the length by one.

Indeed consider any term of \(U_s\) in (3). Its source
\(y\Vert1\) has width \(m\le s\). Before processing the suffix
of ones, its output has \(m-|r|\) ones and the residual r is
nonempty. During the suffix, each prepended singleton adds one
to the head on sweeping, leaving zero in the next cell.
The head is never deleted. Thus the suffix emits at most
\(|r|-1\) ones. Each remaining B adds at most one by conservation,
giving at most \(m-1+j-s<j\) ones in total. This proves the
claim. By mass conservation the selected and remaining outputs
then give

\[
                        \|B^j\|\ge 2D_j(z)-1.                  \tag{5}
\]

For \(z>1/\beta\), summing
[the escape estimate (4)](erasure-traffic.md#a-negative-deletion-polynomial-forces-escape)
over \(0\le m\le j\) shows that \(D_j(z)\) grows at least
exponentially in j. At every z the bound also implies the
necessity of finite E for bounded powers.

### Two conjugation identities

Let \(Q_x\) process a bit stream through the driven queue starting
in row x. Thus \(Q_{x\Vert y}=Q_y Q_x\).
For a set of rows use a script letter for the sum of their
operators weighted by \(z^{|x|}\). Write \(\mathcal C,\mathcal E\)
for all Catalan and all erodible rows, including empty. Formally

\[
             B\mathcal C=\mathcal C L_0,\qquad
             B\mathcal E=\mathcal E L_0.                       \tag{6}
\]

For either family in the left side, \(L_0 Q_{x\Vert1}\) cancels
against \(L_0 P Q_x\) with the singleton's weight z.
The remaining zero terms and all one terms give precisely the
right side by taking the inverse sweep, since both families are
closed under the sweep and appending or removing a final one.

Let \(\mathcal F_j^+\) sum over rows covered by forward outputs
1 through j and \(\mathcal F_j^-\) over rows covered by inverse
times zero through \(j-1\). Let \(\mathcal S_j^\pm\) use the
corresponding rows with the terminal site missed, including empty.
The [rightmost miss split](erasure-law.md#a-positive-quotient-for-every-record)
gives \(\mathcal C=\mathcal F_j^\pm\mathcal S_j^\pm\).
Furthermore \(\mathcal S_j^+ L_0^j=L_0^j\mathcal S_j^-\), since
feeding j zeros produces no deletions and the j ordinary sweeps
give the bijection between the silent sets. Substitute into
\(B^j\mathcal C=\mathcal C L_0^j\) and cancel the silent factor,
whose constant term is the identity. This gives

\[
             B^j=\mathcal F_j^+ L_0^j(\mathcal F_j^-)^{-1}.
\]

By the [sorted block factorization](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row)
\(\mathcal F_j^-\) is a product of geometric series in the operators
of blocks of each height less than j. The inverse takes the
factors in reverse order, replacing each series by the identity
minus its block operator. Hence coefficientwise its norm is
dominated by the original scalar series, using the identity plus
the block operator at each height. The same proof works with
unbounded heights for \(\mathcal E\), since only finitely many
heights occur at any fixed width. Therefore

\[
                  B^j\preceq V_{j-1}^2,\qquad
                  B^j\preceq E^2.                             \tag{7}
\]

The second bound uses (6). It proves bounded powers when E
converges. For \(0\le z<1/\beta\) the first gives subexponential
growth by [interpolation](erasure-traffic.md#likelihoods-from-the-empty-row).
At \(z=1/\beta\) evaluate (7) at any \(0<r<z\) and multiply the
bound by \((z/r)^j\), using degree at most j. Let r increase to z
after taking j-th roots. The norm is always at least one, proving
(4).

## The packed even sector

The same results hold in [sector \(S_1\)](paired-erasure-clocks.md),
in units of pairs. Use \(K=A^2,\ \Gamma=G^2\), replace a singleton
by \(20\), and use the [paired insertion](erasure-polynomials.md#counting-by-pairs).
Let \(V_{h-1}^{(2)}\) count \(S_1\) rows covered at all physical
sites by ordinary outputs 1 through \(2h\), with one power per
pair. Let \(\beta_2\) be the supremum of their fixed-horizon
growth rates per pair, and let \(E^{(2)}_{m,t}\) count rows of
m pairs erasing in at most t paired steps. Then

\[
\begin{aligned}
  V_{h-1}^{(2)}\left(\tfrac4{27}
           \exp(c e^{-C\sqrt{\log(2+h)}})\right)&\le4,\\
  \lim_{m\to\infty}
  \left(E^{(2)}_{m,\lfloor m f(m)\rfloor}\right)^{1/m}
             &=\beta_2\qquad (f(m)\to\infty,\ f(m)=m^{o(1)}).
\end{aligned}
\]

Thus among both sectors at width \(2m\), including the packed
orbit, at most
\(8(27/4)^m\exp(-cm e^{-C\sqrt{\log(2+h)}})\) rows can activate
all sites during h ordinary outputs. Indeed inverse sweep sends
\(S_0\) to \(S_1\), costing one more output, and \(h+1\le2h\).
There is no bound here on how many phases need a larger horizon.

Here are the changes to the proofs.

* Every balanced cut of an \(S_1\) row is even. At an interior
  balanced cut the last site of the prefix is zero, since an
  initial positive even head and the complete staggered pairs
  through the preceding site have even mass. The first site of
  the suffix must be positive even by the staggered rule.
  Hence the pieces are in \(S_1\), and conversely concatenate
  freely there. The rightmost miss split and sorted inverse
  blocks therefore apply in this sector. The inverse window
  \(0,\ldots,2h-1\) has the same count by taking \(2h\) sweeps.
  A terminal miss throughout the forward window is equivalent
  to h zero paired deletions.
* In (2), a paired deletion removes \(20\) after K. A complete
  driver has doubled bits in ordinary time. The remaining queue
  after insertion is again exactly the residual of the extended
  row, so the cancellation is unchanged. For (1) use the
  [paired renewal estimate](rank-release-renewal.md) and the
  containing ternary tree series, whose value at \(4/27\) is
  \(3/2\). This proves the claimed finite-horizon bound.
* For the [traffic proof](erasure-traffic.md), the paired
  deletion law has the same positivity threshold argument with
  \(\beta_2\). In particular paired insertion sends \(1^h\)
  to \(0^h\), since physical arrivals keep growing the head of
  \(20\). Interpolation uses the sorted inverse blocks and
  Hölder's inequality with \(27/4\) in place of four and at
  most \(2h\) heights. This gives
  \(\log V_{h-1}^{(2)}(r)=O(h^\theta)\) for some \(\theta<1\)
  whenever \(0<r<1/\beta_2\).
* The paired queue reverses by \(\Phi=A\mathcal D\), with
  \(\mathcal D\) the [ordinary erasure reflection](reverse-erasure.md).
  It is an involution reversing K. For a paired deletion
  \(x\mapsto y\) the two ordinary deletions give
  \(\mathcal D x=\mathcal D y\Vert11\).
  The row \(A\mathcal D y=\mathcal D I y\) ends in zero when
  nonempty, since its terminal equals that of y. Hence
  \(\Phi x=\Phi y\Vert20\). Taking
  \(x=K^{-1}(y\Vert20)\) shows
  \(\Phi(y\Vert20)=K^{-1}(\Phi y\Vert20)\).
  In particular \(\Phi\) preserves the paired erodibles,
  generated from empty by K and appending \(20\) by reversing
  their erasures. For a paired service with no deletion,
  \(\Phi x\) cannot end in \(20\), since that would force
  \(\mathcal D x\) to end in one and thus the first ordinary
  sweep to delete. These identities give exactly the required
  reversal. Thus the likelihood and hitting arguments apply.

The two thresholds (4) also carry over. In (5) the residual on a
nonempty overflow has even mass. Feeding ones in pairs keeps its
head growing, so at least one pair's worth of departures is lost
by the paired output rule. In (6) use only \(S_1\) rows and
their driven queues on doubled bits.

Run `python3 -m unittest test_erasure_operators` for direct
checks of (2) through eight ticks with every four-bit tail
and of (3) on prefix probabilities through ten ticks. The tests
also check the suffix of ones through nine ticks and the covered
conjugation through width and horizon five. The paired checks
cover reversal through five pairs, the activation reciprocal
through eight paired ticks and the suffix through five.
Both insertion residence identities are tested through eleven
ticks in their respective units.
