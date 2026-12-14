# Propagating factor bounds from the head

Work in inverse time on a full packed lap, starting at the root.
At site i write \(x_i\) for occupancy, \(s_i\) for positive support
and \(W_i=(x_i,s_{i+1})\), with exterior support zero. The
[site counter](local-history.md) takes polynomial work in n and
the largest individual occupancy factor ratio. Here we start
with just the **head** and identify where new factors enter.

At a tick with \((s_{i-1},s_i)=01\), site i begins a suffix
that evolves independently of the earlier sites until the left
neighbor becomes positive. One bit of its head motion is hidden
from \(W_{i-1}\). This bit equals the [split
mask](rank-separation.md) during a free stay in forward time.

We give a recurrence with coefficient **one** on the factor count
at the preceding site. It needs two further bounds, on errors in
predicting the hidden bits from nearby observations and on the
complexity of those bits inside long intervals. For the errors,
charging every long interval would already require a bound on the
period itself. The recurrence permits prediction from just one
visible end of a much longer interval.

## Parameters and result

A word's ratio is the maximum of one and the number of different
length-k substrings divided by k over positive k. Let \(D_0\) be
this ratio for the p letters of \(W_0\), without wrapping.
The single head occupancy word also suffices up to constant factors,
since \(s_1(t)=[x_0(t+1)>1]\) by the inverse rule.

Choose a radius \(R\ge0\) and a tail length \(1\le b<n\). Apply
the transfer at sites \(1\le i\le m=n-b-1\). Use all maximal
01 intervals \([a,c)\) at each such i. These do not cross time
zero since the packed row has no 01. The **profile** is the word
of bits \(1-s_{i+1}\) on this interval. Use cyclic contexts of the
preceding site word \(W_{i-1}\), with
\[
           l=W_{i-1}[a-R,a),\qquad r=W_{i-1}[c,c+R).
\]

* On intervals of length at most R, the key \((l,c-a,r)\) must
  determine the profile.
* On longer intervals the key l must determine the profile read
  from the start, and r must determine it read backwards from
  the end. Two intervals with the same l must agree through the
  length of the shorter profile. For r compare suffixes instead.

At each site allow the fewest exceptions \(E_i\) making these rules
possible on all remaining intervals. Count whole intervals once.
Write \(E=\sum_i E_i\). For each i pool the distinct length-k
factors of **all** its long profiles, including exceptions, without
crossing from one profile to another. Let H bound these counts
divided by k, with \(H\ge1\). Put \(h=n+2R+2\).

Let \(d_i(k)\) count length-k factors of \(W_i\) allowing wrapping,
even across several laps. Then
\[
 d_i(k)\le d_{i-1}(k+2h)+2+nHk+(2k+n+R)E_i.                 \tag{1}
\]
In particular from n alone the period, midpoint bit and physical
count take deterministic
\[
                  \operatorname{poly}(n,1+R,4^b,D_0,H,1+E)
\]
bit work. The counter needs none of these parameters, prediction
rules or profiles. This gives a sufficient criterion for
subexponential counting with \(b=o(n)\) and all the remaining
parameters \(\exp(o(n))\). No such growth bounds have been proved.

## The exact missing information

The [inverse equations](local-history.md#1-enough-local-information)
at site i, with \(L=s_{i-1},S=s_i,U=s_{i+1}\), are
\[
 x_i(t+1)=
 \begin{cases}
       \max(0,x_{i-1}(t)-1) & S=0,\\
       1-L+x_i(t)U          & S=1 .
 \end{cases}
\]
The word \(W_{i-1}\) supplies L and S. When both equal one the
next S is U. During a run with S zero the bit U remains fixed,
including the transition to the first positive S. Thus to
propagate the site histories it suffices to add U at 01 ticks.

More precisely, consider an inverse step from x to y and the
corresponding forward tick from y to x. At a 01 let j be the
number of particles strictly before site i in x. This number
does not change during the inverse step. Rank \(j+1\) stays at i
and its predecessor ends at or below \(i-2\). This is exactly
a free stay F by the [rank gate](rank-history.md#result).
Conversely on every F except the fixed first particle the
predecessor ends at least two sites to the left, giving exactly
this 01. Thus the intervals correspond to whole runs of F in
reverse order, with the same j throughout an interval.

At 01 the next pile size is \(y_i=1+x_i U\). Therefore the
profile bit is
\[
             1-U=[y_i=1]=[P_{j+2}(y)>i],
\]
where P denotes position and an absent follower is beyond all
sites. This is precisely the split bit on the input to the
forward stay. In particular for fixed i the pooled factors can
also be bounded by summing the factor counts of the individual
follower positions, with one cyclic seam per rank. At even widths
these followers have even rank since the 01 cut has even prefix
mass by the [sector pairs](defect-front.md).

### A smaller closed orbit behind each profile

Take the suffix starting at i when the interval opens. Read until
just before its first strictly negative prefix surplus, or to the
end if none. The retained nonempty segment is a Catalan row. In
fact the first negative step takes a zero from surplus zero, and
the whole suffix has nonpositive surplus. If a zero was excluded,
that first excluded site stays empty in the isolated suffix
forever. The terminal cell of the Catalan segment is at most one,
so it sends zero to the empty site and evolves exactly as with
an empty exterior. This proves the assertion by induction.

The incoming flow to i is zero throughout the interval. Its
profile is thus a segment of the head reset bits on this smaller
closed orbit. For example, intervals with retained length at most
u contribute at most \(\sum_{j=1}^u C_j<4^{u+1}\) factors of each
length, with \(C_j\) the Catalan number. The state at the start
of a factor determines all its bits. This bound costs no factor
for the number of such intervals. There is no assumption that
the isolated row lies on its own packed orbit.

## Proof of the transfer

Consider a target window \([t,t+k)\). Read \(W_{i-1}\) with
h extra places at both ends. We need U at positive S only on
\([t-n,t+k)\).

* A target lying wholly in a long interval uses at most \(nHk\)
  factors. Take the initial positive pile and the profile factor.
* Otherwise charge a window meeting any exceptional interval
  anywhere in \([t-n,t+k)\). For a short interval at most
  \(k+n+R\) starts can do so. For a long one charge only starts
  that do not put the entire target inside it. These lie within
  k positions of its start or within \(k+n\) of its end. These
  counts also bound the number of starts modulo p.
* On every remaining window, a short 01 interval that meets the
  required range has both its contexts visible. A long interval
  meeting that range has at least one endpoint there, since
  otherwise the whole target lies inside. A visible endpoint
  supplies its outside context and the first or last \(R+1\)
  letters of the interval to identify it as long. The endpoint
  prediction then supplies the needed bits, even when the other
  end is far outside the extended window. At 11 ticks read U
  from the next S.

The pile at t can now be recovered without an initial value.
Among the preceding n ticks at least one has S or U zero. Indeed
the initial string of occupied sites starting at i shortens by
one on each tick with \(S=U=1\). Its final positive site has
a positive left neighbor and empty right neighbor, and the
earlier sites of this string remain positive. A tick with S or
U zero fixes the next pile by the displayed equations. Scan
forward from there.

If the entire target has S zero, there are just two possible
constant words for \(W_i\). Otherwise the first positive S
supplies U throughout any preceding zeros. On entering a later
zero run the prior S was one and U was zero, and the new U
equals the test that the prior pile exceeded one. Hence every
extended input gives at most one remaining output. This proves
(1).

Iterating from the head increases k by at most \(2mh\). The
initial bound is \(d_0(k)\le (D_0+1)k\) by allowing the cyclic
seam. Summing the error terms of (1) gives a polynomial bound
on all ratios through site m. On the last b sites the input row
has total mass at most b, so there are at most
\(\binom{2b}{b}\le4^b\) possibilities. Given this row and a
factor of \(W_m\), the inverse flow through m drives the whole
tail deterministically. This gives the claimed cost by the
[site counter](local-history.md), including discovery. Width
one is direct.

## Why charging every long interval is stronger

Let M count **all** long intervals at the transferred sites,
plus the exceptions needed for short ones. Define
\(T=R+1+2mh\). Then
\[
             p\le (2M+1)4^b(D_0+2)T.                         \tag{2}
\]
Thus a subexponential head bound and a subexponential count M at
subexponential radius and sublinear b already force the period
itself to be subexponential.

To prove this, cut the cyclic time axis at every endpoint of
a charged interval. Discard times t whose neighborhood
\([t-mh,t+R+1+mh)\) meets a cut. This discards at most \(2MT\)
times. At most \(2M+1\) stretches remain, taking a single stretch
if M is zero. Within each stretch the set of active charged
intervals is fixed.

Let j be the leftmost site with an active charged interval, if
there is one. From the length-T head window reconstruct the
earlier site windows through site \(j-2\), dropping h on each
side at each step. The final window length is at least \(R+1\).
There is no exceptional interval on these earlier sites anywhere
in the required windows. The two constant possibilities in the
proof of (1) now reduce to one. If the current site is empty
throughout its target window, positive right support would give
a long 01 at the next site, still strictly before j. That would
be an active charged interval. The site \(j-1\) itself is zero
throughout the active interval. Thus the head window determines
the state of the entire prefix strictly before j at t.

Two equal head windows in this stretch would now give the same
prefix twice. It evolves autonomously between the two times
because its last site stays zero. Repeating this prefix cycle
forever would keep that last site empty independently of the
rest of the row. This is impossible on the packed lap, which
visits the all-one configuration.

When no charged interval is active, reconstruct \(W_i\) through
site \(m-1\) by the same argument. The occupancy at site m
is also determined, since the two constant possibilities agree
on it. For \(m=0\) the head is already supplied. Together with
the initial tail state this identifies the entire row, which
cannot repeat within the lap. Consequently every stretch has
length at most \(4^b d_0(T)\). Adding back the discarded times
proves (2). The key use of M here is that it fixes the first
active long interval, even if its entire profile was predictable
from either endpoint.

## Measurements

The [scanner](rank_factor_transfer.cpp) takes width, radius and
lap cap. It measures a complete lap literally. Its first line
gives p and the numerator and denominator attaining the head
ratio. Each subsequent line gives the site, interval count,
total 01 ticks, long interval count, long ticks, optimal short
exceptions, long exemptions found, and a numerator and denominator
for the pooled factor ratio there. Empty pools give 0/1. To
omit a tail keep only sites through \(n-b-1\).

For short intervals keep the most frequent profile per key. For
long ones put an edge between two profiles if they conflict at
either end. Process in order of decreasing length. Match a new
profile to an earlier unmatched conflict when possible and
remove both. To test a prefix against a group of longer words,
it suffices to test its lexicographically first and last words.
Use the same test on reversed profiles for suffixes. Removing
all matched endpoints gives at most twice the minimum number of
long exemptions, since the matching is maximal.

Use the [suffix array](local_history_measure.h) to name cyclic
contexts by common prefixes. For a profile pool separate the
members by a third letter. Each suffix gives one new factor
at every length greater than its common prefix with the preceding
suffix, capped by the distance to the next separator. Indeed if
that prefix already contains the desired factor then it contains
no separator through that length. Range additions over these
lengths give the exact pooled counts without any factors crossing
a separator.

Here \(E_s\) counts the short errors and \(E_l\) the matched
long endpoints. L counts all long intervals. The final column
gives the largest pooled ratio and its site. The last row uses
a shorter range of sites to illustrate the tail bound.

| n | b | R | \(D_0\) | \(E_s\) | L | \(E_l\) | H at site |
|---:|---:|---:|---:|---:|---:|---:|---|
| 26 | 1 | 104 | 34 | 34 | 10 | 10 | 24/10 at 16 |
| 31 | 1 | 124 | 89579/1874 | 528 | 314 | 244 | 19938/52 at 16 |
| 36 | 1 | 144 | 46 | 286 | 96 | 80 | 2470/88 at 16 |
| 42 | 1 | 168 | 54 | 1455 | 544 | 394 | 45746/100 at 16 |
| 50 | 1 | 200 | 315617/3282 | 3561 | 1303 | 958 | 85122/113 at 16 |
| 50 | 1 | 800 | 315617/3282 | 1791 | 147 | 12 | 3526/104 at 23 |
| 50 | 1 | 4096 | 315617/3282 | 0 | 23 | 0 | 16/7 at 40 |
| 69 | 1 | 276 | 502096/3288 | 21575 | 3423 | 2458 | 163542/102 at 16 |
| 69 | 1 | 1104 | 502096/3288 | 14419 | 299 | 8 | 4378/108 at 35 |
| 69 | 18 | 4096 | 502096/3288 | 0 | 52 | 4 | 4344/108 at 35 |

At width 69 with \(R=4096\) all 10,505 short exceptions over
the full range occur at site 51. The cutoff at site 50 recovers
the remaining sites at a theoretical cost factor of \(4^{18}\).
These measurements do not estimate the cost of the counting
algorithm in practice.

    g++ -O3 -std=c++17 rank_factor_transfer.cpp -o /tmp/transfer
    /tmp/transfer 50 4096 1200000
    /tmp/transfer 69 4096 1200000
    python3 -m unittest rank_factor_transfer_tests

The [tests](rank_factor_transfer_tests.py) check all Catalan rows
through width nine for the free-stay identity and isolation of the
smaller head. They also check local reconstruction through width
19, the measured keys and exact pooled counts through width 16
and refusal to use an incomplete lap.
