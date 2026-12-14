# Recovering negative charges from positive episodes

Use the inverse packed lap of width n. Fix any receiving site
\(1\le i<n\). At transition t into an occupied episode let h
be the incoming pile, a the number of initial occupied ticks
with the left neighbor absent, and b the number of subsequent
left collisions. Write \(e=t+a+b\) for its final occupied
tick. The [signed charge](rank-clock-charges.md) is
\(u(t)=b-h\), zero elsewhere. Record only **positive** charges
in two words, zero off the indicated transitions.
\[
                 B(t)=(b-h)_+,\qquad D(e)=(b-h)_+ .
\]
Thus B marks the birth and D the drop. Write
\(\bar X(t)=X(-1-t)\) with cyclic indexing.

There are two reconstructions on arbitrary intervals of K
transitions, with \(O((n+1)^2)\) possible initial data each.

* The signed charge word needs only K letters of B and
  \(K+n\) of \(\bar D\), at the same starting tick.
* The input to an adjusted terminal can be changed so that
  only B and \(\bar B\) are needed, with the same lengths.
  This preserves the prefix's physical piles before the terminal
  and its support at the terminal.

The second result applies at the **right** boundary in the
[strip recurrence](rank-prefix-input.md#exact-evolution-on-a-strip).
It does not replace the seven simultaneous signed words used for
the left input in the [eight-charge argument](rank-charge-bands.md#a-strip-costs-eight-charge-words).

There are unconditional bounds on the **number of patterns**
of these inputs. At any cut, even pooling over cuts of the same
width, the joint forward word \((B,D)\) has at most
\[
 O\left((n+1)^2\lambda^K\right)
 \quad\text{distinct K-factors},\qquad
 \lambda=\begin{cases}
     1.919 &\text{in general},\\
     1.498 &\text{at even widths}.
 \end{cases}                                                     \tag{1}
\]
For the binary indicator of **any fixed set of positive values**
in either B or D the bound is \(O(1.428^K)\), or \(O(1.254^K)\)
at even widths. These bounds use simultaneous local motion and
hold without reflection. They remain exponential. In fact a
fixed positive indicator per cut can have positive entropy in the
[alternating local dynamics](rank-native-collision.md).

## Reflecting an episode

Let P count particles before the site, \(F=P-P'\) the incoming
flux, and \(z(t)=t+n-P(t)\). For every integer r,
\[
                     \#\{v:z(v)=r\}=1+F(-r).
\]
Indeed z is nondecreasing. By [rank reflection](rank-block-reflection.md#columns-between-two-clocks),
\(z(v)<r\) is equivalent to \(v\le-z(1-r)\), so the first
crossing of r is \(1-z(1-r)\). Subtract successive crossings.

At a birth put \(z_0=z(t)\). The next h levels of z after
\(z_0\) are skipped, the following a levels each occur once,
and the next one occurs \(b+1\) times. This follows from
the flux h, then a zeros and b copies of \(-1\), with a
nonnegative flux on the next empty tick. Thus the reflected
episode is
\[
       s=-z_0-1-a-h,\qquad e^*=-z_0-1,\qquad
       (h^*,a^*,b^*)=(b,a,h).                                  \tag{2}
\]
Indeed its flux at s is b, followed by a zeros and h collisions,
then a nonnegative flux since the level \(z_0\) occurs. It is
a complete episode since the left neighbor remains present
through the drop. Applying the same rule twice recovers the
original episode, or equivalently use the correspondence between
each maximal run of collisions and its reflected birth.

## Two clocks with strict records

Let \(p=P(t)\) on the empty tick just before a birth, and
\(p'=p+b-h\) the prefix mass just after the drop. Use the
following two adjusted masses on the occupied ticks.
\[
                m=p',\qquad R=\max(p,p').
\]
On empty ticks put both equal to the current P. Both are in
\([0,n]\). For either mass W define \(w(v)=v+n-W(v)\).
Use a **strict record** to mean \(w(v)>\max_{s<v}w(s)\).
The maximum exists because \(s\le w(s)\le s+n\).

**Signed births.** Use \(W=m\), whose first difference is u.
Every empty tick t is a strict record. Indeed \(w(t)=z(t)\),
and on any earlier occupied tick v we have
\(w(v)<z(v)\le z(t)\) by the remaining collisions. On an
earlier empty tick z increases by at least one on the next
step. By (2) a negative charge \(-d\) at t corresponds to
\(\bar D(w(t))=d\). Conversely every positive entry of
\(\bar D\) marks just such a level. Only one strict record
can attain that level. Therefore
\[
                 m(v+1)-m(v)=B(v)-[v\text{ is a record}]
                                              \bar D(w(v)).       \tag{3}
\]
The test for a record matters since the adjusted clock can
move backwards.

**An alternative terminal.** Use \(W=R\). It takes a positive
charge at the birth and a negative charge only at the drop.
Every negative drop e is a strict record of its clock. For any
\(v<e\), each positive jump of R in \([v,e)\) has size d and
uses a distinct episode of length at least \(d+1\) completed
before e. Hence \(R(e)-R(v)<e-v\).

For every positive entry \(B(s)=d\), mark the level
\(-s-1-d\) with d. These levels are distinct, since a positive
birth forces the next birth to be at least \(d+2\) ticks later.
Write J for the level word, zero at unmarked levels. At the
corresponding negative drop e of (2) we have
\[
             w(e)=e+n-p=z_0+a+b=-s-1-d.
\]
Thus (3) works for R with J in place of \(\bar D\).

To replay a strip ending here, keep \(R-P\) as its terminal
pile. It is zero on empty ticks and positive otherwise, since
it is the remaining collision count plus \((h-b)_+\) on the
episode. Its update adds the incoming flux and the first
difference of R. Hence an isolated inverse sweep on the strip
with this terminal, followed by the incoming adjustment at the
left and the change in R at the right, is exact. Only terminal
support is used by the preceding pile.

For either scan, at a starting tick A supply \(W(A)\) and the
previous running maximum minus A, in \([-1,n-1]\). Use clock
levels relative to A. In (3) all queries for K steps fit in
the \(K+n\) reflected letters starting at A. For J build the
marks from just the supplied letters of \(\bar B\), moving
each letter d left by d. No needed mark is omitted. At a true
negative drop e the reflected birth time in (2) is
\(s=P(e)-n-e\), with \(P(e)\le n-1\). Hence its source index
\(-1-s\) lies between e and \(e+n-1\). The record test
prevents an extra mark from causing a false update.

For example, with g the nonwrapping factor ratio on a lap,
the signed input satisfies
\[
                g(u)\le O((n+1)^3)\,g((B,\bar D)).
\]
Use cyclic factors of the simultaneous word of length \(K+n\)
and then divide by K. The analogous bound holds for the
first difference of R using \((B,\bar B)\). For K of order n
one can bound the two separate factor counts by multiplication.

## Short positive episodes and their neighbors

A positive episode of charge d occupies a block from its
birth transition through its drop, of length
\[
                   1+a+b=d+1+a+h\ge d+2.                        \tag{4}
\]
Call it minimal at equality. It then begins with a unit pile
and immediately collides. The pile stays one until it drops,
sending nothing. No birth is possible at **either neighboring
site** during this entire block. The left neighbor is present
throughout, and the right one cannot receive.

The right neighbor remains empty until the next birth here,
including its first occupied tick. If that birth again has
positive charge, it must receive \(h\ge2\) and initially have
its left neighbor absent. Indeed a unit pile facing an empty
neighbor keeps one or vanishes, and gives \(b=1\). Immediate
collision facing an empty neighbor also gives \(b=1\).
Thus the next positive block has length at least \(d'+4\)
for its own charge \(d'\), unless another episode intervenes.
Such an unmarked episode needs at least two ticks.

At even widths the [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
require that births into i have \(i+t\) odd and drops have
\(i+e\) even. The first condition follows from the absent
receiving site. For the second, the left neighbor is still
present after a drop. The block length is even. When h is
odd the left neighbor is present at the first occupied tick,
so \(a=0\) and b is odd. For even h the left neighbor is
absent then. It must return by a birth at \(i-1\), forcing
a odd and b even. In particular every d is even.

## Counting the patterns

Use units of \(s=2\) ticks at even widths and \(s=1\)
otherwise. In the two-tick case align the units on the
possible births. Set \(c=2/s\). A positive block for \(d=s j\)
uses at least \(j+c\) units. Its label and length specify
both endpoints. The ordinary generating functions by length
in units for minimal blocks and all blocks, respectively, are
\[
             A(z)=\frac{z^{c+1}}{1-z},\qquad
             T(z)=\frac{A(z)}{1-z}.
\]
Allow a blank unit or a nonminimal block, of total weight
\(W=z+T-A\). On reading a minimal block, group it with the
following c blank units if available. If there are only
\(0\le j<c\) blanks before the next positive block, that
block has at least c extra units by (4) and the neighbor
argument. The grouped weight after the minimal block is at
most
\[
                V=z^c\left(1+(1+z+\cdots+z^{c-1})T\right).
\]
A final minimal block followed by fewer than c blanks is
allowed separately. The complete aligned words are therefore
bounded coefficientwise by
\[
              \frac{1+A(1+z+\cdots+z^{c-1})}{1-W-AV}.
\]
At \(z=1/1.919\) for \(c=2\), or \(z=1/1.498^2\) for \(c=1\),
the denominator is positive. For a clipped window, at each end
allow a partial block of arbitrary length carrying at most
one endpoint and one of n labels, or no endpoint. The two
extra generating factors cost \(O((n+1)^2)\) at the indicated
values of z. A window lying wholly inside a longer block is
also covered. Rounding out to whole units costs at most two
units and two possible phases. This proves (1).

For just the indicator of any positive labels, distances
between marked ticks are at least \(g=c+1\) units, for
either the birth or the drop record. After a gap of exactly g
the next gap has length at least \(g+c\). For births, the
first gap implies the previous positive block was minimal
and the following one started immediately. For drops, the
block ending the first gap was minimal. Apply the same
neighbor argument, allowing an intervening episode only if
there are at least c extra units. Thus consecutive gaps may
be grouped as single gaps above g or a gap of g and its
successor. Their weight is bounded by
\[
                     \frac{z^{g+1}+z^{2g+c}}{1-z}.
\]
This is below one at \(z=1/1.428\) or \(z=1/1.254^2\)
respectively. An optional final gap of g and the leading
and trailing blanks cost bounded factors at these z.

## Why these local bounds still allow exponential growth

In the [native collision code](rank-native-collision.md#four-temporal-word-pairs),
use the even-numbered message bits for data and set all
odd-numbered ones to zero. On every cut of residue r, at an
even-numbered word the following test reads the data bit.

| r | Offset inside the 24-tick word | Positive charge required |
|---:|---:|---:|
| 0 | 13 | 2 |
| 1 | 17 | 4 |
| 2 | 15 | 2 |
| 3 | 15 | 2 |

Take the differences of successive heights to get the incoming
flux. At each positive transfer count the negative flux ticks
until the next positive transfer to obtain b. On residue zero
the test with unrestricted bits means a one followed by a zero.
On the other residues it reads just the current bit. This checks
all four pairs of successive bits. In particular the finite
[erodible windows](rank-native-collision.md#many-finite-windows-separated-on-a-common-interval-of-edges)
still give \(2^{\lfloor7m/2\rfloor}\) different positive
indicator readings on **each** of the indicated \(48m\)
consecutive cuts within \(336m\) ticks at width \(18+864m\).
Use disjoint pairs of consecutive variable bits, fixing the
second bit at zero, so both full code words lie inside the
window. These tests use different starting Catalan rows.
This does not prove a lower bound on one packed lap.

The [checks](rank_birth_positive.py) recover both mass words
on the packed laps through width 28, test the mixed terminal
update, and verify the generating function estimates and the
native bit tests.

    python3 rank_birth_positive.py
