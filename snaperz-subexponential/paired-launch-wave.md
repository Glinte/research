# A fixed packed prefix supports every bounded attachment pattern

Use the [recursive splits](paired-launch.md#which-rows-and-attachments-to-count)
and [successive attachment test](paired-launch-density.md#several-successive-attachments-with-prescribed-right-tapes)
on one packed lap of width \(2m\). A single starting phase can
witness all the choices, on disjoint spatial intervals. The
exceptional count below is unconditional and allows logarithmically
growing parameters.

Fix positive integers K, d, r and a nonnegative horizon H. Set
\[
  \lambda=27/4,\qquad T=H+d(K+3r),\qquad k=1+\lceil T/2\rceil .
\]
Use **one specified bottom tape x** with k consecutive marks
starting at zero, in phase \(k-1\bmod 2\). Starting from x do
the following d times.

* On the current left tape let f be its latest first join, zero on
  a singleton. Let U maximize the last scheduled bond endpoint
  over \(0\le t<\max(f,H+1)\).
* Choose any level \(1\le L\le K\). Attach at \(a=U+2+L\)
  any normalized connected right tape of one through r marks with
  latest first join at most H. Use its required starting phase,
  shifted by a from the left tape. The assembled tape becomes the
  left tape for the next step.

Taking \(H\ge 2\lambda^r\) includes all connected right tapes
of these sizes. We allow smaller H with the indicated restriction.

**Theorem.** Every such prescription works in isolation. Each of
the d new cuts is a rightmost latest join in its assembled tape,
at a time in \((H,T]\). For any fixed interval I of at least
\(16(T+1)\) of the \(3m\) tape sites put
\[
             A_I=|I|\,2^{-dr}\lambda^{-T/2}/\sqrt T .
\]
Apart from at most
\[
                     2^{T+4}\lambda^m \exp(-c A_I)             \tag{1}
\]
starting phases of the packed lap, **each** prescription of
levels \(L_1,\ldots,L_d\) and right tapes occurs at least
\[
              c A_I(3/2)^{dK-\sum_j L_j}                      \tag{2}
\]
times inside I in the recursive split tree of that phase.
Here c is an absolute positive constant. The copies
for each prescription are spatially disjoint. In fact copies
for distinct prescriptions are disjoint too. These statements
count occurrences, allowing the same normalized x throughout.

For example take the whole tape with fixed H, d and r. The loss
in the exponent of the exceptional count is of order
\(m\lambda^{-dK/2}/\sqrt K\) once this dominates K. For
\(K=o(\log m)\) it is \(m^{1-o(1)}\). At
\(K\le (2/\log\lambda-\epsilon)(\log m)/d\) it still grows
as a positive power of m, taking natural logs.

In particular, at each fixed choice of parameters near-maximal
growth \(\log p_{2m}=m\log\lambda-o(m)\) forces positive density
of these simultaneous witnesses on almost every starting phase,
even in every interval of fixed positive relative length by a
union bound. For \(d=r=1\) these witnesses give split occurrences
counted by [the density bound](paired-launch-density.md) with
a specified packed left tape and a singleton right part.
Taking the whole tape at fixed H, the level-one copies alone
give \(E_K\ge c_H m\,3^{-K/2}/\sqrt K\) outside (1), since
the same bottom tape has all K levels in that very phase.

A uniformly missing prescription on actual laps would give a
strict growth gap, but there is no such obstruction in the
isolated dynamics, even at arbitrary fixed depth. The bound
does not control the number of phases passing all tests.

## A mark at the front for every right continuation

Write \(c_0=k-1\). Extend x on the right arbitrarily. Through
input time \(2k-2\) there is a mark at \(c_0+t\), the left site
of a scheduled bond. Here and below marks are unlabelled in
this statement. A controlled swap of two occupied sites still
leaves its right site occupied.

First, at \(0\le t\le k-1\) every nonnegative scheduled left
site through \(c_0+t\) is occupied. The first \(k-t\) sites
are still full by unit speed of vacancies. For a new left
site \(j\ge3\), the previous left sites \(j-3,j-1\) supply
a control and a mark, so the [swap rule](paired-layers.md)
leaves a mark at j. At \(j=2\) the control comes from site
zero in the bond starting at \(-1\). Sites zero and one when
scheduled are covered by the full prefix, since at \(t=k-1\)
the phase is zero. This proves the assertion by induction.

At \(t=k-1\) there are k consecutive scheduled left sites
occupied through \(c_0+t\). Each further update preserves such a
string one shorter, ending one site farther right. This proves
the front assertion. The last endpoint is consequently at least
\(k+t\) through time T, exactly that for x alone by unit speed.

Number the attached heads \(a_1,\ldots,a_d\). Initially
\(U=k+H\). Until an attachment joins, its right part runs
in isolation so its last endpoint is at most \(a_j+3r-2\)
by the [component bound](paired-critical.md#components-of-the-controlled-swaps).
Hence inductively
\[
                 a_j\le k+H+2+\sum_{i=1}^j L_i+3r(j-1).
\]
Indeed given this head position, the isolated left endpoint
reaches \(a_j-2\) by time \(a_j-2-k\le T\) by the front assertion.
That first crossing is exactly the first join. It occurs after H
and at least as late as the previous f by definition of U.
The new right tape has joined internally strictly earlier.
Thus the cut is the rightmost latest join, and the next U uses
only times strictly before this crossing, giving the induction.
Write \(T'=T-dK+\sum_j L_j\) for the time bound using
the chosen levels. Throughout the inputs up to the final join
the rightmost mark is at most \(a_d+3r-3\le k+T'-1\).

## Keeping the prescribed interval separate

Place the constructed word starting at site zero in local
coordinates, with the appropriate phase. Fix all bits from
zero through \(k+T'+2\), using zeros elsewhere in this range.
A mark farther right cannot join by the final joining time.
Indeed the next head remains fixed up to such a join and
the separation is at least four.

Require site \(-1\) vacant. On the preceding \(3(T+1)\)
sites require every suffix of length s to contain at most
\(s/3\) marks. If earlier sites are blank, no mark on this
left piece can reach beyond \(-4\). For any list of initial
sites \(b_1<\cdots<b_j\), mark j stays at most
\(\max_{i\le j}(b_i+3(j-i))\) by induction, since each move
requires a preceding mark at distance at most three from the
output. Apply this to the last mark of the piece, using
\(3(j-i+1)\le -1-b_i\). The unprescribed sites farther left
cannot affect sites \(-3\) and later through T by the radius
three of a bit update. This proves separation for both exterior
cuts, including at the final joining input.

All internal cuts therefore join strictly earlier than either
exterior cut. The ambient packed tape is connected, so the
recursive splitting first removes both exteriors when present.
The constructed interval is a node, with the prescribed
descendants. The tree is laminar. Two different occurrences at
the same depth d of this construction cannot nest, because
each prescribed node has exactly d internal cuts with first
times above H, and every proper descendant has fewer.
The tree recovers the prescription by its d left steps.

## Counting the exceptional phases

Use independent bits of probability \(1/3\). The left suffix
condition has probability at least \(c/\sqrt T\). To see this,
read right to left, using steps \(+1\) for vacancies and \(-2\)
for marks. With probability bounded below the sum over the
\(3(T+1)\) sites lies between \(\sqrt T\) and \(2\sqrt T\)
by the central limit theorem for large T. For a positive total
s at least s cyclic starts have nonnegative partial sums.
Indeed after rotating at a minimum take the last visits to
levels zero through \(s-1\). Each exists by the unit upward
steps and starting immediately there works also across the seam.
Rotation invariance proves the estimate, reducing the constant
for bounded T.

The fixed part including site \(-1\) has probability at least
\[
      3^{-k}(2/3)^{T'+4}2^{-dr}
           \ge c\lambda^{-T/2}2^{-dr}(3/2)^{T-T'},
\]
since beyond x there are at most dr required ones.
In a block of \(8(T+1)\) sites try k consecutive origins
starting at offset \(3T+4\), retaining those of the correct
parity. There are at least \(T/4\) trials. They fit inside
the block and are mutually exclusive since the packed prefix
is immediately followed by a vacancy. Thus each independent
block succeeds with probability at least
\(c\sqrt T\,\lambda^{-T/2}2^{-dr}(3/2)^{T-T'}\) for the
given prescription.

By the binomial lower tail the chance of fewer successes than
(2) is at most \(\exp(-c A_I)\), decreasing c as needed.
There are at most \(2^{T+3}\) prescriptions since the T+3 bits
after x suffice, padding each isolated word with zeros. In each
phase every legal m-mark row has
probability exactly \(\lambda^{-m}\) on the full \(3m\) sites.
The packed lap visits distinct phased rows, proving (1).

### Cost of specifying a common bottom tape

The exponential rate in K for fixed d, r and H is sharp for
the product-law cost of the rarest prescription at a given
origin with one prescribed bottom tape. Indeed choose only
singleton attachments at level K, with \(K\ge2\). For any
bottom of size b, \(U\ge b-1\). The first join takes at least
two ticks since the endpoint increases by at most one per tick.
After each attachment the next U equals \(a_j+1\) since
both parities of the stationary singleton occur before joining.
Thus \(a_d\ge b-1+dK+3d-1\). Yet \(a_d\le3(b+d-1)\)
by connectivity. Consequently \(b\ge(dK+1)/2\), and at
least dK vacancies are prescribed through the last head.
The probability is at most
\(3^{-dK/2}(2/3)^{dK}=\lambda^{-dK/2}\).
This concerns one fixed prescription under the comparison law.
It does not bound its frequency on a packed lap.

### An upper bound allowing every possible bottom tape

At \(K\ge2\) take just d successive singleton attachments, all at
level K. In one starting phase let M be the highest multiplicity
in I of this prescription with any one normalized phased bottom
tape. Maximize over **all** sizes b and choices of that tape.
Put \(Q=|I|\lambda^{-dK/2}\) and \(b_0=\lceil(dK+1)/2\rceil\).
For each integer \(s\ge4\), the number of packed phases with
\(M\ge s\) is at most
\[
             8\cdot 8^{b_0}\lambda^m (eQ/s)^s.                 \tag{3}
\]
Indeed, for each fixed phased bottom the assembled word is unique.
Occurrences of that word as nodes cannot nest since they have
equal size. Thus s occurrences supply s disjoint site intervals,
with at most \(\binom{|I|}{s}\) choices of their starts.
For each valid choice the product probability is at most
\[
           \left(\lambda^{-dK/2}3^{-(b-b_0)}\right)^s
\]
by retaining the extra marks in the preceding calculation.
There are at most \(2\cdot 8^b\) phased bottoms of size b since
each is connected and fits in \(3b\) sites. Sum over
\(b\ge b_0\) using \(8/3^s<1/2\), and allow both ambient
phases. This gives (3) without fixing a maximum bottom size.

For fixed d and H and \(Q/\sqrt K\) sufficiently large compared
with K, take \(s=\lceil4eQ\rceil+4\) and combine (3) with
(1) at r=1. Outside at most
\(\lambda^m\exp(-c_{d,H} Q/\sqrt K)\) packed phases we get
\[
                 c_{d,H} Q/\sqrt K\le M\le C Q.
\]
Thus on the retained phases the specified packed bottom is
within a factor \(O_{d,H}(\sqrt K)\) of the most frequently
repeated bottom of *any* size for this choice of levels. The
upper bound only concerns repetitions of a common bottom.
The total count can include many different bottom tapes.

## A simultaneous example

At m=25 use H=0, K=2 and d=r=1, giving k=4. Starting at the
packed root and applying 47,767 rows, the two prescriptions occur
in that single phase. Level one starts at site 24 with mark index
8, and level two starts at site 46 with mark index 16, numbering
from zero. The [checks](test_paired_launch_wave.py) verify the
exterior joining times directly. They also test the front against
all k-bit extensions through k=8 and the nested splits with
separated exteriors for several parameter choices.
