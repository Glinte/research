# Hidden currents with zero net flux and full rank reflection

An open native strip admits the [large current codes](rank-mask-passages.md)
even when all its ordinary mask pairs have bounded factor score.
Here the boundary data are free, subject to the same conservation,
reflection and current bounds as in the interior.

**Theorem.** For \(r\ge 8\), take \(n=40r\) and \(s=2^r\).
There is a single periodic sequence of width-n Catalan rows in
the alternating even sectors, with primitive strip period below
\(2^n\), satisfying the following conditions.

* The inverse update holds at sites \(4,\ldots,8r-1\). Piles
  here are at most five. At cuts \(4\le j\le8r\) the true prefix
  masses P evolve by the correct currents F. Over one period the
  net current is zero at each cut. Over **any** interval the
  absolute value of its sum is at most eight.
* The [packed rank reflection](rank-section-root.md#what-survives-the-return-test)
  holds at every such cut and every rank h,
  \[
                  [P_j(t)\ge h]=[P_j(h-n-t)\ge h].
  \]
* Every ordinary pair of masks on those cuts has cyclic factor
  score bounded by an absolute constant.
* At **each** \(2r\le l\le6r\), use \(b=r\) in the definition
  of \(A_b(l)\). There are s disjoint windows with exactly the
  same observations, even on all retained supports. Their
  \(F_l\) words have pairwise edit distance at least s after
  deleting \(2n+2\) ticks at each end. In each window there
  are s disjoint interior intervals where the current has
  least period greater than s, also after erasing all collisions.

Thus the growth restriction on \(A_b\) cannot follow from these
strip conditions alone. The examples have high local density.
There is no claim of the inverse update in the exterior or a
visit to the packed root. The current words themselves are made
from simple repetitions, so a large code alone gives no lower
bound on counting work.

## Two readings of one stream

Take an arbitrary periodic binary stream X on the integers.
Define hole times h and gaps g by
\[
 h_{2a}=10a+1,\qquad h_{2a+1}=10a+5+2X_a,\qquad
 g_q=h_{q+1}-h_q .
\]
Thus consecutive **pairs** of gaps are 46 or 64. Write
\(\theta=2-8r\). For site j and tick t find q and d by
\[
             j+t=h_q+d,\qquad 0\le d<g_q,
       \qquad v=\theta+j-q .
\]
Use these piles and incoming currents,
\[
\begin{array}{c|ccc}
 &d=0&d=1&d\ge2\\\hline
 x_j &0&g_{v-1}-2&g_{v-1}-1\\
 F_j &g_{v-1}-2&0&-1 .
\end{array}                                                     \tag{1}
\]
The support only sees the forward hole sequence. The adjustable
labels of the [rigid transport rule](ring-transport.md) read the
gaps of the same stream backwards.

Indeed at \(d=0\) the preceding site has pile \(g_{v-1}-1\),
at \(d=1\) it is empty, and later both sites are occupied.
This verifies \(F_j=x_{j-1}[x_j=0]-[x_{j-1}>0]\). Define
\[
 P_j(t)=n+h_q+h_v-2j+
 \begin{cases}
 0&d=0,\\
 \max(d,2)-g_{v-1}&d>0 .
 \end{cases}                                                    \tag{2}
\]
It decreases by \(F_j\) at the next tick, including the step
into the next gap. Also \(P_{j+1}-P_j=x_j\). To see this,
at \(d=0\) both values of P agree by direct substitution.
Both the spatial difference and the proposed pile in (1)
then change by \(F_j-F_{j+1}\) through this gap. In detail the
pile gains \(g_{v-1}-2\), then one, stays until the last
tick of the gap and drops to zero. This proves conservation
and the inverse update.

Since \(|h_q-5q-1|\le1\) we have
\(6+3j\le P_j\le14+3j\). The correction in (2) is at least
\(-4\). It can be positive only for \(d=5\), when it is one
and \(g_q=6\) implies \(h_q\le5q+1\). On the retained strip the prefix
bounds hold, and periodicity gives the current assertions.
Holes occur only at odd \(j+t\). The site after a hole is
positive even and all other positive piles are odd. Also P
is even at every odd \(j+t\), by (2).

To complete any individual row, retain the sites in \([a,c)\)
where \((a,c)=(3,8r+1)\) at even t and \((2,8r+2)\) at odd t.
These are complete aligned pairs. Use the prefix
\((P_a,0,0)\) or \((1,P_a-1)\), respectively. Follow the
retained sites with \((0,n-P_c)\) and zeros. These are native
Catalan rows by the bounds above. The extra sites include both
neighbors needed to verify the strip update.

## Reflection at every cut

At a fixed cut put \(T_q=h_q-j\) and \(B(t)=t+n-P_j(t)\).
On one gap beginning at \(T_q\), equation (2) reads
\[
 B(T_q+d)=
 \begin{cases}
 -T_v&d=0,\\
 -T_{v-1}-1&d=1,\\
 -T_{v-1}&2\le d<g_q .
 \end{cases}
\]
This is a nondecreasing function. The last u with
\(B(u)\le -t\) is exactly \(-B(t)\). For the three cases
in order it is \(T_v,T_{v-1}+1,T_{v-1}\), by the same table
and \(\theta+j-v=q\). Thus \(B(t)\le-u\) if and only if
\(B(u)\le-t\). Set \(u=h-n-t\) for the asserted rank identity.

## Independent choices and a single large code

At cut \(l=4r\) use frame a beginning at \(10a+1-l\).
If \(X_a=0\), the flux word for its ten ticks is one of
\[
 A=(4,0,-1,-1,2,0,-1,-1,-1,-1),\qquad
 C=(2,0,-1,-1,4,0,-1,-1,-1,-1),
\]
according as \(X_{-2r-a}\) is zero or one. On any number m of
consecutive frames starting at zero we can fix the ordinary
observations by setting X to zero there and on r extra indices
on both sides. The m reflected bits are independent and give
\(2^m\) different current words. Take a long enough period to
avoid overlap. This version allows arbitrary hidden choices.

For the theorem, we instead force a low score even on the
part of X representing these choices. Set
\[
           D=64s^2,\qquad m=s(D-2),\qquad K=4sm.
\]
Give X period K. For \(0\le a<sm\) put
\[
             X_{-2r-a}=[D/4\le a\bmod D<D/2].
\]
Set all remaining letters to zero. This is a reversed piece
of a periodic two-run word and one zero stretch. Its only
longest cyclic zero run lies across the latter stretch,
so K is primitive. A support period preserves the ordered
hole gaps. It must translate their indices by an even number
since equal adjacent gaps occur and can occur only across
a pair boundary. It therefore translates X by a period.
The primitive support period is \(10K<2^n\), also a period of
the full construction.

The factor score of a single mask is \(O(1)\). Each is a shift
of the stream replacing each X letter with the ten ticks of
its two collision gaps. A k-factor crossing either end of
the reversed piece costs at most \(2k\) choices. Within that
piece, a factor crossing either run boundary of its periodic
extension has at most \(2k\) choices by the offset of such a
boundary. All other factors are in ten-periodic words.
Every pair of masks consists of two shifts of the same word.
For a pair separated by u the same argument applies, with
at most four end boundaries and four run boundaries per
period in the two coordinates. More explicitly, on each
of the at most four intervals cut out by the ends, the
two fields have a fixed joint periodic extension of period
\(10D\), with at most four run boundaries per period.
Away from boundaries the pair has at most 40 possible
ten-periodic patterns.

## Separation on the windows

At any \(2r\le l\le6r\), take s windows of \(10m\) ticks
beginning at \(10im+1-l\), \(0\le i<s\). They fit disjointly
in one cyclic period. Since X is zero on \([-r,sm+r)\), all
the observed supports on these windows agree. Indeed every
site from 3 to \(8r\) uses hole indices within this margin
in ten-tick frames.

Write \(l=4r+2z-e\) with \(e=0,1\), so \(|z|\le r\).
In frame k of window i, the reversed indices in (1) read
the bit
\[
             Y_i(k)=[D/4\le (k-2si-z)\bmod D<D/2]
\]
on the interior used below, since \(im\equiv-2si\pmod D\).
For even l the flux frame is A or C according to this bit.
For odd l the first discharge uses \(Y_i(k)\) and the
second uses \(Y_i(k+1)\), with A and C interchanged when
the two bits agree. These follow by substituting the two
successive q values in (1).

In each of the s stretches numbered \(0\le h<s\), use
the interior region of frames
\[
                 hD+[D/8,3D/8).
\]
They all fit with more than \(2n+2\) ticks of margin and
all required reversed indices lie inside the prescribed
piece. In region h the first bit switch in window i occurs
at \(k_i=hD+D/4+2si+z\). It has long constant stretches
on both sides, with at most one mixed frame. A period at
most s would have to be a multiple of ten on the initial
constant stretch since each frame has a unique four.
Repeating it into the switched stretch is impossible.
After deleting collision ticks the same argument uses a
multiple of four and the frames \((4,0,2,0),(2,0,4,0)\).

For \(i<j\), the \(2s-1\) frames beginning at \(k_i\)
read opposite constant bits in the two windows, even allowing
the one-frame lookahead. On this interval one sees repeated
A and the other repeated C. These words are not rotations,
as the distance from four to two is different cyclically.
An edit alignment of cost less than s displaces matched
positions by less than s. Trim s ticks off each end of this
interval on the first word. Each exact-match run there has
length at most nine since its image stays inside the opposite
pattern. There are at most s such runs, and fewer than s
unmatched or substituted positions. This cannot cover
\(10(2s-1)-2s>10s\) ticks. It proves the claimed distance.

[Random access](rank_mask_open.py) uses arithmetic in r-bit
scale parameters. The [checks](test_rank_mask_open.py)
verify the local equations and reflection on all four-bit
messages and probe the boundaries of the long examples.
