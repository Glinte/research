# A tradeoff between orbit size and local history entropy

Use the [controlled swaps](paired-layers.md) at even width \(2m\).
Choose the starting phased tape by any law \(\mu\) on the two
phased 2-Dyck sectors. With natural logarithms put
\[
   \Delta=m\log(27/4)+\log 2-H(\mu),\qquad A=1+\Delta,\qquad
   B_u=\exp(C\sqrt{\log(2+u)}).
\]
Constants in B can increase between estimates. For a uniform phase
of the packed lap, \(H(\mu)=\log p_{2m}\).

**Theorem.** For \(T\ge A\), observe the rows at times \(0,\ldots,T\).
The joint Shannon entropy of the histories of any b consecutive
tape sites or any b consecutive marks is at most
\[
          C\left(b+\log(2m)+\min\{A B_T,\sqrt{TA}\,B_{T/A}\}\right). \tag{1}
\]
For tape sites omit the logarithm. The bound also holds for b
consecutive ordinary particle ranks on a uniform packed lap
when \(b\le T\). For \(b>T\) one may just use \(O(b+\log(2m))\).

Thus if \(\log p_{2m}=m\log(27/4)-o(m)\), **every** interval of
\(o(m)\) ranks has history entropy \(o(m)\) through any fixed
multiple of m ticks. This includes any fixed number of separated
ranks by subadditivity. A linear lower bound on even one such
entropy would force a strictly smaller exponential base along the
same widths. This leaves open high global entropy with low local
entropy. Shannon entropy gives no upper bound on the number of
very rare words.

At the stronger hypothesis \(\Delta=m^{o(1)}\), there is a second
consequence. With probability tending to one over the packed phase,
**all** marks stay within \(m^{o(1)}\) of their initial sites for
\(\exp(o(\log^2 m))\) ticks. The same holds for all ordinary ranks.
Even \(\Delta\le m^{1-\delta}\) forces
[long waits at shorter prefixes](#long-waits-at-shorter-prefixes).

We use the short time strategy of [trace capacity](rank-trace-capacity.md)
and a critical law as in [launches](mass-kernel-launch.md).
The two coordinate systems here have product comparison laws, so
the entropy deficit can be spent locally.

## Components of the controlled swaps

Take any finite set of marks on the integer line. For q successive
updates join consecutive marks if, before at least one update, their
scheduled bonds coincide or are consecutive bonds of that tiling.
Use the components of this union. Each component evolves in isolation
for all q updates. A mark outside could affect a swap only by sharing
the bond or occupying its preceding bond. In particular each component's
first mark is fixed.

Translate a component of k marks so its first mark is at zero, shifting
the phase too. Its sorted coordinates satisfy \(s_j\le3j\) in
**every** row, numbering from zero. At an update moving mark j,
its preceding bond contains mark \(j-1\), so its positions on both
sides of the update are at most the preceding mark's maximum plus
three. For a stationary mark with \(j>0\), use one of its joins
with \(j-1\). Induction gives the claim.

The resulting phased 2-Dyck word lifts to a native ordinary row of
width \(2k\) with all rank contacts by time \(q+k\). Odd cuts have
gap at most one by the good pairs. For the even cut \(2j+2\), use a
joining update from t to \(t+1\). Let \(H_i\) be the right endpoint
of mark i's scheduled bond, so \(H_{j+1}-H_j\le2\). These are the
[rounded coordinates](paired-history.md#the-binary-walks) at time
\(t+1\). At ordinary time \(t+1+k-1-j\) the gap is
\[
   s_{j+1}(t+1)-1-H_j+[H_j=H_{j+1}]\le1 .
\]
Indeed \(s_{j+1}(t+1)\le H_{j+1}\). The [finite cover bound](rank-gap-capacity.md)
therefore counts at most \(C(27/4)^k\exp(-ck/B_q)\) possible
normalized components when \(k\le 6q+3\), absorbing the time shift
into the constant in B.

## Two product laws

Use either of these finite input laws, with an independent fair phase.

* On a segment of at most \(6q+3\) sites take independent bits
  of mean \(1/3\), zero elsewhere.
* For at most \(6q+3\) marks starting at zero take independent
  positive spacings of law \(\Pr(g=d)=(2/3)^{d-1}/3\).

For a specified first site in the first law or first mark index in
the second, the chance of starting a component of k marks is at
most \(C\exp(-ck/B_q)\). To see this, let s be the length from
its first to last initial site inclusive and \(d=3k-s\ge0\).
The probability of its initial word on those sites is at most
\[
                 3(4/27)^k(3/2)^d
\]
in either law, ignoring the exterior. In the spacing case the
leading mark is free. For \(d\le c_0 k/B_q\) use the cover count
with small \(c_0\). Otherwise fitting k marks into the first
\(\lfloor 3k-c_0k/B_q\rfloor\) sites has probability at most
\(C\exp(-c k/B_q^2)\) by the binomial tail bound, allowing a forced
first success for the spacing law. Enlarge C in B.

For one specified site take K to be the largest size of a component
that visits it, or zero. For one specified mark take its component
size. There are at most \(3k\) possible starts for a relevant
size-k component in either case. Consequently, enlarging B again,
\[
                     \mathbb E\exp(cK/B_q)\le C .              \tag{2}
\]
For instance the tail sum before enlargement is bounded by
\(\min(1,C B_q^2 e^{-c r/B_q})\) at threshold r, so replacing
\(B_q\) by a constant times \(B_q^2\) suffices.

For the simultaneous displacement claim apply (2) to all marks
using \(q=T+2m\) and the site law on the whole tape. Here one may
equivalently take a union over all initial sites. The uniform
packed law has likelihood ratio at most \(e^\Delta\) relative
to this phased product law. Except with probability \(O(1/m)\),
all component sizes are \(O(B_q(\Delta+\log(2m)))\). Each mark's
range is at most three times that bound. The ordinary positions
follow by retiming, shifting the common start back by m ticks
and allowing one more site for rounding.

The site's bit history or the mark's q displacements have a
prefix code of length \(O(1+K)\). For marks give the normalized
component word padded to \(3K\), the local phase and index.
For sites give the initial positions in the radius \(3K\) interval
of all marks of components visiting the site, flagging the start of
each such component. Include phase and use a unary size header.
By isolation the indicated simulations suffice.

## Spending the entropy deficit at two boundaries

On the entire \(3m\)-site tape compare with independent bits as
above. Each valid phased tape has reference probability
\((4/27)^m/2\), so relative entropy is \(\Delta\).
In mark coordinates compare with the spacing law on m marks.
The last mark is at most \(3m-3\), so each valid phased tape has
reference probability at least as large and relative entropy at
most \(\Delta\). Both conclusions hold at the start of every
chunk of q updates since the phased map is a permutation.

For one output coordinate in a chunk restrict the input to sites
within \(3q\), or marks within q, clipping to the system. Exterior
marks may be dropped for this output. A bit update uses sites at
distance at most three. A mark update uses only its two neighbors,
since the preceding mark decides control whenever the partner is
vacant. In mark coordinates use the phase relative to the first
retained mark. This phase and the internal spacings suffice for
the displacements.

Write D for the relative entropy of the local input compared to
its product law including phase. By (2) and the relative entropy
inequality, \(c\mathbb E_\mu K/B_q\le D+\log C\).
The code thus bounds the chunk output entropy by \(C B_q(1+D)\).
Summed over any r candidate coordinates, their D's cost at most
\(r\log 2+(6q+1)\Delta\). The phase costs at most \(\log 2\)
per candidate, even if correlated with the input. For the bits or
spacings partition centers by residue modulo \(6q+1\). Each class
uses disjoint input blocks, whose marginal relative entropies sum
to at most the total by independence of the reference.

Choose r candidate boundary locations on each side of the b outputs.
For marks one boundary trajectory suffices per side. For sites take
three consecutive bits per boundary, using r successive starts and
the same estimate three times. If the exterior on a side is nearer,
simply keep the interval through that edge. Averaging the sum over
\(\lceil T/q\rceil\) chunks finds one fixed boundary on each side
of total history entropy at most
\[
             C(1+T/q)B_q(1+q\Delta/r).
\]
Partial final chunks may be extended. Keep also the initial interval
including the boundaries. Its cost is \(O(b+r+1)\) bits for sites.
For marks pay \(O(\log(2m))\) for the first coordinate, then
\(O(b+r+1+\Delta)\) for the spacings. Indeed their sum has a fixed
positive exponential moment costing \(\exp(O(b+r+1))\) under
the reference, so the expectation is \(O(b+r+1+\Delta)\)
by the same entropy inequality, and unary coding suffices.
Include the phase. The boundaries and the initial interval determine
the interior by iteration. Taking
\(q=\lfloor\sqrt{T/A}\rfloor,\ r=\lceil qA\rceil\)
proves the square-root term. Alternatively take one chunk of
length T and the immediate boundaries. Each such coordinate
has \(D\le\Delta+\log 2\) by projection, giving the \(A B_T\) term.

For ordinary ranks the [retiming formulas](paired-history.md#the-binary-walks)
use \(O(b+1)\) consecutive marks over \(T+O(b+1)\) updates
with a common shift of the start. Uniform orbit phase allows that
shift. When \(b>T\), apply the mark bound with the enlarged duration
and use \(\sqrt{u}B_u=O(u)\) for \(u\ge1\). This finishes the proof.

## Long waits at shorter prefixes

Start at a uniform phase of the packed orbit. For any \(2\le r\le m\)
and integer \(q\ge1\), outside a set of probability at most
\[
                 C\exp(\Delta-cr/B_{q+r}),                    \tag{3}
\]
there is a prefix of \(k<r\) marks with both properties below.

* Each of its internal cuts joins within the next q updates. The
  cut just to its right first joins at an update with index
  \(\tau\ge q\), indexing the first update by zero. These joins
  refer to the **actual packed trajectory**.
* The isolated phased cycle of this initial prefix has period
  strictly greater than \(\tau\). It may be a different cycle
  from the packed one at width \(2k\).

Indeed take k to be the size of the first component for q updates.
To decide \(k\ge r\) it suffices to keep the first
\(\min(m,r+q)\) marks, by the radius-one rule for mark updates.
If the test succeeds, even in this truncation the first component
for \(q+r\) updates has size at least r. Apply (2) to this first
mark with horizon \(q+r\) under the spacing law. The likelihood
ratio of the uniform packed law to the full spacing law with fair
phase is at most \(e^\Delta\), also after truncation. This proves
(3).

If \(k<r\), the indicated join must occur by the next packed row.
Until that update mark k stays fixed at its initial position a.
It has no control from the preceding bond, and sharing a bond
with its successor cannot move it. During the same interval
the first k marks follow their isolated orbit. If \(L_t\) is the
scheduled bond parity, the join test on the input to update t is
\[
         s_{k-1}(t)\ge a-[(a\bmod 2)\ne L_t]-2 .
\]
This just asks whether the last mark reaches the preceding bond
or the bond of a. The test only needs the isolated phased row and
a. Any period at most \(\tau\) would give an earlier positive test.

In particular suppose \(\Delta\le m^{1-\delta}\) for fixed
\(0<\delta<1\). Take \(r=\lceil m^{1-\delta/2}\rceil\) and
\(q=\lfloor\exp(c_\delta\log^2 m)\rfloor\) with \(c_\delta>0\)
small enough that \(B_{q+r}\le m^{\delta/4}\) for large m.
Then at a fraction \(1-o(1)\) of the packed phases some prefix
of fewer than r marks already has a wait at least q. An upper
bound on the **packed** periods at shorter widths alone would
not exclude these waits.

[Exhaustive tests](test_paired_critical.py) check isolation and the
span bound for all ten-bit inputs in both phases over six updates.
They compare the indicated contact times with ordinary sweeps on
normalized inputs of at most five marks in those ten sites. They
also check the long-wait test on every packed phase through width
twenty at four horizons.
