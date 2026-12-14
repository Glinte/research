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

## What a large count would require

Take a stretch contributing \(t>1\) different shifts in (3).
Let d be the smallest positive spacing between them. Then
\[
                    d\le k/(16(t-1)).
\]
The entire K word on J has period d. For shifts \(s,s+d\)
and \(i,i+d\in J\), compare both keys via \(i+s+d\).
In particular there is one periodic input to the
[modified prefix](rank-prefix-input.md) throughout J. The
input in each record is zero except for \(Q-P\) on the last
empty tick. Its period in ticks is the sum of \(z+m\) over
d consecutive records. Its sum over a period is zero by
periodicity of P.

This forces many different states on **both** sides of the
empty site j in this one actual trajectory.

* At the starts of records \(k/4+v\), for multiples v of d
  from zero through \(k/8\), all the strict prefixes are
  distinct. Equal prefixes would give equal modified states
  since site j is empty at each start. The periodic input
  and (1) of the modified prefix rule would give equal left
  supports from those two starts through the common part
  of J, making their spacing a period of a on \(J'\).
* At the starts \(k/4+s\) for the t accepted shifts the
  strict suffixes are distinct. Otherwise splice them both to
  the same prefix at \(k/4\). The complete rows would agree
  there and hence throughout J by determinism. The two
  shifted \(\chi\) readings would coincide, making their
  spacing a period of \(\chi\) on \(J'\).

Both statements contradict the specified least periods if
two states coincide. All the indicated starting records have
the same P. Thus the strict prefixes use P particles, and
the strict suffixes use \(n-P\). In particular an exponential
number of delays needs linearly many sites and particles on
**each** side. This follows by bounding either side with w
sites and M particles by \(\binom{M+w}{w}\). If \(w=o(n)\)
or \(M=o(n)\) its logarithm is \(o(n)\).

## When the two neighboring sites already limit the delays

The right trajectory after a splice can have a different
internal state for every delay. Only a few bits of that state
are needed on some stretches. In a stretch as above let

* R count the positions in J with \(m^*=m+P-Q=2\),
* E count the positions there with \(a>1\) and
  \((a,b)\ne(3,1)\).

Then, allowing **arbitrary empty lengths**,
\[
                          t\le 3\,2^R 6^E.                       \tag{4}
\]
There is no multiplier for the period of the key. If all
the initial absences a are at most one, \(t\le2\) even
without counting R. Consequently a family with exponentially
many legal delays needs at least linearly many positions of
the two indicated kinds in total.

For (4), fix the original left data. In every splice we know
a and h of every record in J, since it is the left prefix
that supplies the birth. During an empty tick put d equal
to the right pile and v to the support one site farther
right. Use exterior zeros. Retain the three-state observation
\[
                        ([d>0],[d=1,\ v=0]).
\]
It persists between consecutive empty ticks. Indeed zero
stays zero and a positive d changes to \(1+dv\). When v
is zero the site beyond receives \(d-1\) from positive d.
This proves persistence even though v by itself can change.

Use the [five-state calculation](support-constant.md#five-states)
on the **last** empty tick before birth and the first one
after the run. Its one-run table uses no earlier empty ticks.
Outside the E positions it gives \(\chi\) from our three
states and the left data. To compute the next three-state
observation the omitted v matters only in two rows of the
table. For \(a=0\) the resulting right pile is \(h-1\).
For \(a=1\) with the right site initially occupied it is h.
Only a result of one can make v matter, requiring
\(a+h=2\) in either case. Hence one additional bit on each
R position suffices. At E positions simply supply \(\chi\)
and the next three-state observation. This gives (4), since
all the shifted \(\chi\) words on J are distinct.

If \(a\le1\) throughout, the
[backwards rule](support-repeat.md#a-backwards-rule-independent-of-the-period)
needs just one final right bit. Its two possible inputs give
the bound of two. Another case allowing large R is all
\(z=1\) and \(E=0\). Then the full five-state observation
passes to the next record without crossing any other empty
tick, giving \(t\le5\).

## A simpler sufficient test and measurements

Let L be the least positive integer with the following
property at all sites. Take any d-periodic interval of K.
Trim Ld records at each end. In what remains, at least one
of a and \(\chi\) has period qd for some \(1\le q\le L\).
The empty interval passes, as does a period at least the
remaining length. Then
\[
                         T\le\lceil L/2\rceil .
\]
Indeed for \(t>1\) as above, \(2(t-1)\ge L\) would give
\(Ld\le k/8\). The trimmed J would contain \(J'\), and a
period at most \(k/8\) on either mark there is forbidden.
The [scanner](rank-prefix-splice.cpp) uses the existing
[repetition scale calculation](repeat_scale.h) with one
piece. It also measures the same test using only \((z,m)\)
in place of K.

On widths 2 through 46 and 48, 50, 52, 56, 69, the scale
using only lengths reaches six at 39 and 45. With both
prefix masses included, **L is one except at the three
widths below**, where it is two. Thus T is one in this
sample. The intervals are inclusive and records count from
one, with sites still numbered from zero.

| Width | Site | Records failing at L equal to one | Period d |
|---:|---:|---:|---:|
| 42 | 23 | 10992–10995 | 1 |
| 52 | 28 | 28650–28653 | 1 |
| 69 | 32 | 63913–63916 | 1 |

For example the four keys at width 42 are all
\((17,5,28,28)\). The a values are \(3,1,3,1\) and the
\(\chi\) bits are \(0,0,1,1\). The two middle records
disagree on both marks. Moving the later right side to the
earlier left side fails (1), while the opposite swap works.

The [direct check](rank-prefix-splice.py) compares (1) with
actual sweeps on all 2,261,692 ordered pairs of records having
equal keys at the same site through packed width 25. It finds
2,728 rejections and 14,288 accepted pairs with different a.
It also verifies the reflected annotations on 35,098 records,
the one-run decoder on 31,158 of these and persistence of the
three-state observation across 100,513 empty steps.
The scanner compares with a direct definition of L through
width 25. These checks use the full lap for measurement.

    python3 rank-prefix-splice.py
    g++ -O3 -std=c++17 -Wall -Wextra -pedantic rank-prefix-splice.cpp -o /tmp/splice
    /tmp/splice --check $(seq 2 25)
    /tmp/splice $(seq 26 46) 48 50 52 56 69
