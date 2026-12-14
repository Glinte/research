# A numerical threshold for delayed attachments on packed laps

On the [paired tape](paired-layers.md) let \(S_k\) count 2-Dyck
words of k marks in **one** phase for which every internal cut
joins somewhere on the phased cycle. A join means that the two
marks' scheduled bonds coincide or are consecutive bonds, as in
[the history bound](paired-critical.md). The two phase counts
agree by one step of the permutation. Put
\[
             z=4/27,\qquad P=\sum_{k\ge1} S_k z^k.
\]

**Theorem.** If the packed periods satisfy
\(\limsup_m p_{2m}^{1/m}=27/4\), then for every fixed H the
following statistic on packed laps satisfies
\[
  \limsup_{k\to\infty}\ \sup_{m>k}
                  \frac{W_{m,k,H}}{R_{m,k}}\ \ge\ 1/P>2.4069 . \tag{1}
\]
Use zero for an empty denominator. The numerator counts distinct
ways a new mark attaches to a k-mark tape after a delay greater
than H. The denominator counts distinct k-mark tapes. Both come
from actual packed phases and use the recursion below. A uniform
upper bound of 2.4 for sufficiently large k at any fixed H would
give a strict exponential improvement for even periods. No such
bound is proved here.

This adapts [the ordinary launch decomposition](mass-kernel-launch.md)
to the swap rule. The main changes are the two starting phases,
the numerical threshold and closure on a separate family of
witnesses for **each** packed lap.

## Which rows and attachments to count

Begin with every phase of one packed lap on m marks. Number
updates from zero. Each starting tape is connected, since every
cut joins on returning to the packed marks. On a connected tape
record the first joining time of each cut. Let h be their maximum
or zero for one mark. At \(h>0\) split at the **rightmost** cut
having time h. Translate each part to start at zero, correcting its
bond parity, and recurse on both parts, stopping at \(h=0\).

All first times within each part are retained. Before update h the
two parts evolve independently because the exterior bonds are
separated, and the tests at h use its input. In particular every
row used is connected and 2-Dyck after translation, by
[the component bound](paired-critical.md#components-of-the-controlled-swaps).

For each k let \(R_{m,k}\) be the larger of the two counts of
distinct k-mark tapes in this recursion by starting phase.
At every split with k marks on the left and \(h>H\) record the
left tape and the initial site a of the first mark on the right,
both in the parent's normalized coordinates. Take \(W_{m,k,H}\)
to be the larger of the two counts of **distinct pairs** by parent
phase. The two maxima need not select the same phase. One may
replace the numerator by the sum of all possible delayed attachments
of the observed left tapes in the maximizing phase.

Indeed the right head stays fixed at a before the join, regardless
of its tail. Without a mark in the preceding bond it cannot move.
Write \(u_t\) for the right endpoint of the scheduled bond of the
last mark of the isolated left tape. The join first occurs when
\(u_t+2\ge a\). Thus the recorded pair determines the time, the
starting phase of the normalized suffix and the offset for reassembly.
If f is the maximum first time on the left, its possible delayed
attachments have count
\[
       \max_{t\ge0} u_t-\max_{0\le t<\max(f,H+1)} u_t .        \tag{2}
\]
Here H is a nonnegative integer. Each intermediate integral threshold
above the second maximum and up to the first is attained or
exceeded eventually. It gives \(a\le3k\) by the 2-Dyck bound.
Conversely each such a actually works on appending just one mark.
On a packed lap the observed choices can be a subset.

## Proof of the growth implication

Suppose \(W_{m,k,H}\le cR_{m,k}\) for all sufficiently large k,
uniformly in m, with \(cP<1\). For bounded k every attachment
occurs within a bounded time by periodicity of the isolated prefix.
Consequently, for some fixed L and all \(1\le n\le m\),
\[
 R_{m,n}\ \le\ D_n+c\sum_{k=1}^{n-1}R_{m,k}R_{m,n-k},       \tag{3}
\]
where \(D_n\) counts all phased tapes with maximum first time at
most L. For the other tapes take a maximizing starting phase and
use the recorded pair and right part. The suffix phase is already
determined, so no factor two occurs.

For fixed L the series \(D(t)=\sum D_nt^n\) converges beyond z.
Every initial spacing must be at most \(2L+3\) by unit speed.
Under independent positive spacings of law
\(\Pr(g=d)=(2/3)^{d-1}/3\), each 2-Dyck word has probability at
least \(z^{n-1}\), since its last mark is at most \(3(n-1)\).
The simultaneous spacing bound costs an exponential factor.

To use (3) without doubling the coefficient c, fix a cutoff J
on the **left** size. For \(k\le J\) enlarge L to cover all such
splits. Choose \(b>0\) with \(c(P+b)<1\) and fix J so large that
\(\sum_{n>J} S_n z^n < b(1-c(P+b))/2\).
Use \(A(t)=\sum_{n\le J} S_n t^n\).
The terms of size \(n>J\) absorbed by the enlarged L cost at most
\(\min(S_n,D_n)\) in the maximizing phase. Thus for some \(t>z\)
close enough to z,
\[
 \sum_{n>J}\min(S_n,D_n)t^n + cb(A(t)+b)< b .
\]
Induction on the truncation size bounds
\(\sum_{J<n\le m}R_{m,n}t^n\le b\), since both factors for
every split use smaller sizes. As \(p_{2m}\le2R_{m,m}\), this
proves the growth implication.

## Bounding the threshold

The [census](paired_launch.py) enumerates phased cycles and uses
(2) with \(H=0\) for all connected tapes. The two slacks of a
k-mark tape with last site s are
\[
           d=3k-3-s,\qquad e=3k-2-\max_t u_t .
\]
Appending a mark that eventually joins allows exactly the new
slacks \(e,\ldots,d+2\), by the same fixed-head test. Every
prefix of a connected tape is connected. In fact each first join
at a cut depends only on the prefix up through its right head.
Until that join the head stays fixed and the tape to its left
runs autonomously.

Put \(b=3/2\). The total critical weight of unrestricted 2-Dyck
continuations from slack d, including the empty continuation, is
at most \(F(d)=b^d/(2z)\). This follows by truncation since
\(F(d)=1+z\sum_{j=0}^{d+2}F(j)\).
Requiring connectivity for just the first additional mark gives
the bound \(z\sum_{j=e}^{d+2}F(j)=F(d)-b^e\) on nonempty
continuations. Thus an upper bound on P is the sum through k
plus \(z^k/2\) times the sum of \(F(d)-b^e\) over all connected
phased k-mark tapes. This also proves convergence.

| k | \(S_k\) | Mean (2) over both phases | Lower bound on \(1/P\), rounded down |
|---:|---:|---:|---:|
| 4 | 48 | 1.5729 | 2.1054 |
| 6 | 948 | 1.5058 | 2.2156 |
| 8 | 20,647 | 1.4720 | 2.3196 |
| 10 | 494,674 | 1.5312 | 2.4069 |

The means are for the whole connected population. They do not
control the averages in (1). Run `python paired_launch.py 10`
for the census with rational bounds. The [tests](test_paired_launch.py)
compare (2) and the permitted slack interval with literal one-mark
extensions of every phased 2-Dyck word through five marks.

## Observations on actual packed laps

For \(H=32\) the largest observed ratio across all \(k<m\) and
\(2\le m\le23\) is \(15528/15533\), at \(m=22,k=21\).
The average can hide several attachments to one left tape.
For example at \(m=18,k=11\) the ratio is only \(10/68\),
yet the phase-one tape with bit set encoded by the integer
89,428,165 has four delayed choices \(a=29,30,32,33\).
This rules out a uniform two-choice bound at that horizon
over these widths.

The scanner goes backward from the packed row, where all cuts
join, maintaining the next join of each cut. The first times
are inherited at every split, so each recursive call needs
only a subinterval of this same list. This scan pays for a
literal lap. The tests compare it with isolated forward
simulation through seven marks and check the four-choice example.

```python
from fractions import Fraction
from paired_launch import packed_splits

print(max((Fraction(w, r), m, k)
          for m in range(2, 24)
          for k, (r, w) in enumerate(packed_splits(m, 32)[:-1]) if r))
```
