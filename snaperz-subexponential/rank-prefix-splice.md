# Moving one half of a packed trajectory in time

Take **one stretch** of an inverse packed lap. Keep the
piles strictly to the left of a site j. Take those strictly
to its right from a few episodes later in that same stretch.
The pile at j is fixed by total mass. How many different
delays still give legal motion?

If the [separate adjacent supports](support-mirror.md#one-extra-bit-on-the-transfer-list)
have subexponential factor ratios, a remaining exponential
cost in the marked transfer bound would require exponentially
many legal delays in a single stretch. Both sides must be
varying there. This uses the packed reflection twice. The
test itself is entirely in the original time direction.

## What makes a delay legal?

Read inverse time from the packed root until just before
its return. Fix \(1\le j<n\). Let \(L,S,U\) be the supports
at \(j-1,j,j+1\), using exterior zero. A record comprises
the preceding z empty ticks of S and a maximal run of m
positive ticks. Include only the initial zeros from the root
for the first record, and ignore trailing zeros. Put

* P and Q equal to the masses strictly left of j immediately
  before and immediately after the positive run,
* a equal to the number of initial positive ticks with L zero,
  \(b=m-a\), and h equal to the birth pile,
* \(\chi=1\) if there is more than one discharge on this run,
  zero otherwise. A discharge is a tick with \(S=1,U=0\).

Use the key
\[
                K=(z,m,P,Q),\qquad Q-P=b-h .
\]
The left mass is constant during the preceding empty ticks.
Indeed an empty site receives the entire positive flux from
the left and sends none. The [common surplus identity](rank-column-flux.md)
gives the displayed difference.

Take two lists of records of equal length with the same K
word. Use the prefix strictly before j of the first list
and suffix strictly after j of the second, matching ticks
in order. Start on the first empty tick, end on the empty
tick immediately following the final run, and include both
endpoints. That last tick may be the return. Fill site j
so the total is n. Require its support to remain S.

**Splicing rule.** This is a trajectory of Catalan rows
obeying every inverse update if and only if
\[
       a_{\rm first}=a_{\rm second}
       \quad\text{whenever }\chi_{\rm second}=1.                \tag{1}
\]
There is no requirement that the new rows belong to the
packed orbit.

Indeed the common masses make the center empty on every
prescribed empty tick. At birth it receives h of the first
list. On an episode with multiple discharges in the second
list, (1) makes both b and h agree. Therefore the center
receives the same pile and sees the same sequence of left
support as in that list, so sends exactly its transfers.
On an episode with only a final discharge in the second
list, the positive pile follows \(x'=x+1-L\) up to the drop.
It reaches
\[
                  h+a=m-(Q-P),
\]
independently of a. Again every outgoing flux agrees with
the second list. The left side sees S throughout. This
constructs the inverse updates and conserves mass, so the
center equals the prescribed difference and stays positive
on the occupied ticks. Prefix inequalities before j come
from the first row and those through j and farther right
from the terminal sums of the second row.

Conversely the right flux is fixed by the changes in suffix
mass. In an episode with multiple discharges the first one
occurs before the left support appears. If it is preceded
by f positive ticks then the amount sent there is \(h+f-1\).
Thus h must agree, forcing b and a to agree. Equivalently
at the last discharge,
\[
                    b=1+\gamma_{\rm last}-q_{\rm last},         \tag{2}
\]
where \(\gamma\) counts consecutive right collisions just
before the discharge and q is its outgoing amount. The
previous discharge reset the pile to one, and of these
\(\gamma\) ticks exactly \(b-1\) have L present.

## The test on one stretch

Fix a dyadic \(k\ge32\) and a stretch of \(2k\) records at
one site, locally indexed from zero. Set
\[
            J=[k/4,7k/4),\qquad J'=[3k/8,13k/8).
\]
Require that **both** a and \(\chi\) on \(J'\) have least
period greater than \(k/8\). Count the integers
\(0\le s\le k/16\) for which at every \(i\in J\)
\[
    K_i=K_{i+s},\qquad
    \chi_{i+s}=1\ \Longrightarrow\ a_i=a_{i+s}.                 \tag{3}
\]
Thus the right donor runs s records ahead. The tick delay
is constant throughout J because corresponding record lengths
agree. Take T to be the maximum count, with minimum one.

Let D be the largest factor ratio of a single adjacent
support word \((S_i,S_{i+1})\) on the packed lap. The ratio
is the maximum number of distinct length-k factors divided
by k, without wrap and with minimum one.

**Theorem.** From n alone the [pair counter](support_pairs.py)
finds the exact period and pulse count in deterministic
\(\operatorname{poly}(n,D,T)\) bit operations. The delays and
the two halves are for the proof only. Their growth, and that
of D, remain open.

## Why one stretch suffices

Write small for polynomial in \(n,D\). All separate adjacent
supports have small binary concatenation grammars by the
[factor argument](local-history.md#4-bounding-the-number-of-phrases).
On the record clock define \(m^*=a+h\). The following four
readings each have a small grammar.

| Anchor | Additional fields |
|---|---|
| a | \(z,m\) |
| a | \(m^*\) |
| \(\chi\) | \(z,m,\gamma_{\rm last}\) |
| \(\chi\) | \(m^*,q_{\rm last}\) |

The first and third rows come from the left and right
support pairs. Split at completed runs. Each grammar join
finishes at most one crossing record, storing counts and
boundary fragments at the ends. For the other rows use the
[reflected run](support-mirror.md#a-record-available-at-the-end-of-a-run).
In reversed record order the original initial absence a and
discharge count persist, and b is exchanged with h. Thus
reversing the m word gives \(m^*\). The
[reflected discharge list](idle-history.md#reflection-supplies-the-transfer-amounts)
exchanges first and last. The last amount q comes from the
collision length preceding the first discharge in the reversed
record, also supplied by the right support pair. The root
cuts no occupied run here. In particular on either side
\[
                       Q-P=m-m^*
\]
is determined by its two readings together. No small grammar
for their joint word is assumed.

It suffices to bound the factor ratio of \((a,\chi)\).
Indeed \((m,a)\) and \((m,\chi)\) are small, so the
[three-pair lemma](rank-gap-odd.md#synchronizing-the-lengths)
gives \((m,a,\chi)\) with polynomial cost in the additional
ratio and n,D. This supplies \((b,\chi)\), hence the marked
amounts by reversal. Apply the
[offset bound with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
to a and \(\chi\). We need only count the different offsets
\[
           d=y-x,\quad |d|\le k/32
\]
between fixed length-\(2k\) patterns at x and y, respectively,
whose middle k-words both have least period greater than
\(k/8\). Smaller scales \(k<32\) have only offset zero.

**Fix the annotations.** In any one of the four readings
there are only polynomially many length-\(2k\) words over
the given anchor pattern. Indeed a grammar of size g has
at most g rule seams to use for such a window, by descending
to the lowest rule containing it. Within a rule, two start
positions differing by at most \(k/8\) would give a period
that short on the middle anchor word. All starts straddling
the seam lie within \(2k\) positions. Thus there are at most
\(17g\) choices. This counts distinct annotations, regardless
of how often a rule occurs.

Choose one witness per distinct d. Group by all four
annotations and by the starting P of each of the x and y
windows. There are polynomially many groups. Within a group
K is fixed throughout the x window and separately throughout
the y window. Indeed the starting P and successive differences
\(m-m^*\) give all masses. Also the y readings fix a wherever
\(\chi=1\), by (2).

**Move all delays into one occurrence.** In this group take
a witness of largest offset \(d_0\) and use its x window as
the single stretch. For each d in the group put \(s=d_0-d\).
At \(i\in J\) its x record i matches y record \(i-d\) in
the d witness. That same y record in the chosen witness is
x record \(i+s\). All indices fit the two windows. The fixed
annotations therefore give both tests in (3). The middle
anchor words of the chosen x and y occurrences both fit
inside \(J'\) in the chosen stretch. This gives the two
period requirements. Hence the number of offsets per group
is at most T. This proves the claimed cost.
