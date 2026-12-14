# Bounding exterior histories by two moving cuts

Let n be the width, with zero-based sites, and put
\(\alpha=4\) for all Catalan rows or \(\alpha=\sqrt{27/4}\)
for the two even sectors. Write
\[
                B(u)=\exp(C\sqrt{\log(2+u)}).
\]
Constants in B can increase. For \(1\le m\le n\) and integer
\(T\ge0\), the following two counts are each at most
\[
             C\alpha^n\exp\left(-\frac{c m^2}{n B(T/m)}\right).       \tag{1}
\]

* Hide any fixed interval of m sites. Count distinct histories
  of **all remaining piles together**, including both endpoints
  of T steps, over all starts. Either direction of time works.
* Fix any band of m consecutive rank cuts. Count starts admitting
  [descending contacts](rank-ordered-capacity.md) across the band
  on strictly increasing ordinary ticks from 1 through T.

For a hidden interval of linear width the first bound removes
the factor \(1+T/n\) in the denominator of the
[exterior history estimate](rank-trace-capacity.md).
The second bound permits linear margins on both sides of the
band. At any polynomial T and \(m=\Omega(n)\) both save
\(\exp(\Omega(n^{1-o(1)}))\) over the ambient exponential.
This still leaves open subexponential counting over a packed lap.

Using the [net current estimate](rank-current-window.md)
in place of a global surplus bound improves the exponent
to [linear in the hidden width](rank-trace-width.md) at
fixed \(T/m\), even if \(m=o(n)\).

The idea is to use the stopped prefix twice. One moving cut
allows forward replay to its left. A second allows backward
replay to its right using only the times of pulls and pushes.
The cost of these times is small unless a marker moves fast
or the initial row has large surplus.

## Two directions of replay

Start an ordinary [marker](mass-kernel-cover.md) at a positive
site k. Keep the prefix strictly before the marker. Sweep it
internally and let a be its new last pile, using zero for an
empty prefix. The following table advances the prefix without
knowing anything else. The last column recovers the **old**
suffix starting at the old marker. To use it, first apply the
inverse sweep internally to the **new** suffix starting at the
new marker, obtaining z.

| Case | Marker | Prefix after the internal sweep | Old suffix from z |
|---|---|---|---|
| Idle, \(a=0\) | stays | keep | z |
| Pull, \(a=1\) | moves one left | remove the one | drop the first cell of z |
| Push, \(a\ge2\) | stays | subtract one at the end | subtract one from the first pile of z |

Indeed a pull takes the whole marked pile into its left
neighbor. The internal inverse on the enlarged suffix already
undoes this boundary gate, restoring the provisional one.
A push added one to the marked pile before the remaining
gates. The marker stays on a positive pile in all cases.
The prefix surplus, mass minus length, drops by one on
each push and is otherwise constant. Thus the initial
surplus bounds the total number of pushes.

## A uniform surplus bound

Use the [pile series](rank-trace-capacity.md#the-mass-in-large-components)
with \((z,b)=(1/2,2)\) or \((1/\sqrt3,3/2)\), respectively.
An interval of length k with mass at most r has at most
\(C b^k z^{-r}\) possible words, allowing either parity.
Here \(b/z=\alpha\).

Write \(H_i=\sum_{j<i}(x_j-1)\). For \(0\le u\le n\),
the number of starts with \(\max_i H_i>u\) is at most
\[
                    C\alpha^n\exp(-cu^2/n).                    \tag{2}
\]
To see this, sample unrestricted sites independently with
probabilities proportional to \(z^x\). In the paired case
sample complete good pairs independently with weight
\(z^{x+y}\), for a fixed choice of pairing, and sample up
to two end sites independently without restriction.
Each admissible row of total mass n has probability at least
\(c\alpha^{-n}\). Complete sites in the first case and
complete pairs in the second have mean surplus zero, since
the pair series is \((1-z^2)^{-2}\). Their surplus moment
generating functions are at most \(\exp(Cv^2)\) for
\(0\le v\le c_0\). The end terms have bounded exponential
moments. At a cut inside a pair the surplus is at most one
above that at the pair end. Apply the exponential maximal
inequality to the partial sums at block ends, exponentiating
with v and dividing by the product of the moment generating
functions so far. The probability is at most
\(C\exp(Cnv^2-v(u-1))\). Take \(v=cu/n\) with small c and
sum the two parities. This proves (2).

## Counting fast markers

Put
\[
 \mu=1+T/m,\qquad L=\exp(K\sqrt{\log(2+\mu)}),\qquad
 d=\lfloor m/L\rfloor,\qquad u=d/L^2 .
\]
Take a sufficiently large absolute K. We may suppose
\(m\ge 2L^5\), since otherwise (1) follows from the ambient
count by increasing C in B. In particular \(d\ge L^4\).
By (2) we can discard starts with maximum surplus above u
at the cost in (1), since \(u\ge m/(2L^3)\).

For a fixed initial marker site k, consider the remaining
starts on which the marker makes at least d pulls by T.
Their count is at most
\[
                       C\alpha^n e^{-c d/L}.                   \tag{3}
\]
Stop exactly at pull d. Record the initial suffix from k and
the residual prefix of length \(k-d\). Their masses are at
most \(n-k\) and \(k-d+u\), respectively. Thus their joint
count is at most \(C\alpha^{n-d} z^{-u}\). This use of
the mass series keeps both large margins at their ambient
rates. No time of stopping is needed given the record below.

Apply the [reverse instruction count](rank-ordered-capacity.md#paying-for-the-interruptions)
to these prefix steps. For clarity, write \(p\le u\) for the
number of pushes. The reversed record starts with growth,
since we stopped on a pull. After each reversed push the last
pile is positive, precluding a wait. The \(p+1\) intervening
runs are therefore empty or growth-first. In the paired case
[trim and pair](rank-ordered-capacity.md#pairing-the-runs)
within each run. Its excess is constant, and its prefixes
are prefixes of actual sector rows, so the parity argument
applies without a condition on k. This discards at most two
physical ticks per run and leaves a possible initial string
of paired waits, then a growth-first record in paired units.

Use duration units of one or two ticks respectively, and
\(\lambda=\alpha\) or \(\alpha^2\) per growth unit. Give each
retained time unit weight \(\exp(-1/(L M))\), where
\(M=1+T/d\le 3L\mu\). For a group of s growths and their
following waits, from any known starting word, the
[renewal estimate (4)](rank-release-renewal.md#the-cost-of-a-long-block)
after summing over durations bounds the total weight divided
by \(\lambda^s\) by
\[
                  C(LM)^2\exp(-c\log^2(s+1)).
\]
This is at most \(e^{-20}\) for \(s\ge L\) by choice of K.
Partition each run of at least \(\lceil L\rceil\) growths
into as many groups as possible of sizes from \(\lceil L\rceil\) through
\(2\lceil L\rceil\). At least \(d/2-(p+1)\) growth units
remain after trimming. Hence there are at least \(d/(4L)\)
such groups for large L. The uniform estimates multiply as
each preceding group determines the next starting word.

Short runs, trims and initial waits cost at most
\((CLM)^{C(p+1)}\) in normalized weight, by a geometric sum
for each initial wait count. The lists of growth counts cost
at most \(\binom{d+p+1}{p+1}\). Including the choices of p
and \(z^{-u}\), the logarithm of these costs is
\[
 O(d\log(2LM)/L^2+\log d)\le d/L
\]
for sufficiently large K. Removing the time weights costs
at most \(e^{d/L}\), and restoring the growth factors costs
at most \(\alpha^d\). Replaying the reversed instructions
recovers the initial prefix, so this proves (3).

## The two counts

For the second assertion of (1), use one-based ranks and
scan from rank j down to rank \(j-m\). The initial site k
of j satisfies \(j-1-u\le k\le j-1\) by the surplus bound.
By the [marker clock](mass-kernel-cover.md#the-accumulated-mass),
upon success the mass strictly before the marker is below
\(j-m\), so its position is at most \(j-m-1\). This requires
at least \(m-u\ge d\) pulls. Sum (3) over the at most
\(1+\lfloor u\rfloor\) possible k. This factor is absorbed
by reducing c in (3).

For the first assertion it suffices to work in ordinary time
since a sweep permutes each ambient class. In the hidden
interval choose two initially positive sites, one between
fractions \(1/4\) and \(1/3\), the other between \(2/3\)
and \(3/4\). Both exist because a run of zeros has length at
most u. Exclude starts where either marker makes d pulls by
T. Summing (3) over at most m candidate sites still costs
at most \(C\alpha^n e^{-c d/L}\).

On the remaining starts save the initial prefix strictly
before the first marker, say of length a, and the final suffix
from the second marker's final position, say of length b'.
Both markers remain inside the hidden interval throughout,
and \(a+b'\le n-m/4\). The prefix has mass at most
\(a+u\), and the final suffix has mass at most b' by the
Catalan condition. The number of choices is at most
\[
                 C\alpha^{n-m/4} z^{-u}
\]
for each pair of lengths. Give the marker locations and
the times and types of the second marker's nonidle ticks.
There are fewer than \(d+u\le 2d\) such ticks. The log cost
including the locations is
\[
 O\big(\log m+d\log(2+T/d)\big)
   = O\big(\log m+m\log(2+L\mu)/L\big).
\]
For example, choose up to \(2d\) times out of T and mark each
as pull or push. The locations are inside the given interval.
This cost and \(u\log(1/z)\) together are at most
\((m/8)\log\alpha\) for K sufficiently large. The replay
table recovers all observations on the left forwards and
on the right backwards, so the remaining count is at most
\(C\alpha^n e^{-cm}\).

Combining the bounds gives (1), taking B large enough to
absorb \(L^6\). In particular one may pool any polynomial
number of choices of observed sites with a common linear
lower bound on the largest unobserved gap at polynomial T,
retaining the stated saving up to changes of constants.
