# A strict growth bound for linear-time ordered covers

Start with a Catalan row of n particles. For ranks \(1\le a<j\le n\),
look for contact at cuts \(j-1,j-2,\ldots,a\) in order on strictly
increasing **positive** ordinary ticks. Contact means an output gap
of at most one. Let \(D(n,a,j,h)\) count initial rows succeeding by
tick h. Use either all rows, with \(\alpha=4\), or the two even
sectors, with \(\alpha=\sqrt{27/4}\).

**Theorem.** With \(b=\max(a-1,n-j)\) and absolute constants,

\[
 D(n,a,j,h)\le C\binom{n+b}b^C\alpha^n
                  \exp\left(-cn\exp(-C\sqrt{\log(2+h/n)})\right). \tag{1}
\]

In particular for \(b=o(n)\) and any fixed linear deadline the
exponential base is strictly less than \(\alpha\). For the full scan
the binomial factor disappears. The result also bounds descending
rises, since each rise is a contact. The [unordered bound](rank-gap-capacity.md)
has h in place of \(h/n\). The [erasure bound](rank-release-renewal.md)
uses this same ratio for a balanced prefix. Here the prefix before
the starting particle can have arbitrary excess.

## Using the initial span

Let k be the site of rank j, starting the sites at zero, and let
\(d=n-k\). The number of rows with this k is at most
\[
             C\binom{n+b}b\alpha^n e^{-c d}.                    \tag{2}
\]
Record the positions of the at most b particles **strictly** beyond
site k as a nondecreasing list. There are at most \(\binom{n+b}b\)
lists including all lengths. For the first \(k+1\) piles evaluate
the mass series at \(z=1/2\) and multiply by \(z^{-n}\), giving
\(2^{n+k+1}\). In either even sector use \(z=1/\sqrt3\).
A complete pair has series
\[
       \sum_{v\ge0}z^{2v}+\sum_{u,v\ge0}z^{2u+2v+2}
          =(1-z^2)^{-2}=9/4 .
\]
At most two single cells cost a constant, giving
\(C(\sqrt3)^n(3/2)^k\). This proves (2).

## Separating pushes

By the [marker clock](mass-kernel-cover.md), the scan duration is
the maximum of \(j-a\) and the first time the prefix strictly
before the marker has mass below a. Stop the record at that first
time. If its residual word has mass m and length l, then
\(l\le m\le b\), since it remains an initial segment of the actual
Catalan row. Save this word and the **initial** suffix starting
at k. Their total number of possibilities is at most
\(C4^{b+d}\), by counting weak compositions with the given bounds
on length and mass. In particular the suffix mass is at most d.

Sweep just the current prefix. A terminal zero means wait, a one
means pull and delete that cell, and a larger pile means push and
subtract one there. If c is the initial prefix mass there are
\(k-l\) pulls and
\[
                 p=c-m-(k-l)\le c-k\le d
\]
pushes. Reverse these instructions from the saved residual word,
writing \(I\) for the inverse sweep **on its given length**.

* Reverse a pull by \(v\mapsto I(v\Vert1)\), called growth.
* Reverse a wait by \(v\mapsto I(v)\) when the last pile is zero.
* Reverse a push by \(v\mapsto I(v+e_{\rm last})\) when the last
  pile is positive.

The last operation leaves a positive terminal pile, since the
inverse gate subtracts at most one there. Hence the next reverse
operation cannot be a wait. The very first operation cannot be a
wait either, by the stopping condition. Splitting at the p pushes
therefore gives \(p+1\) runs, each empty or starting with growth.
The instructions recover the initial prefix, so together with
the saved suffix they identify the row.

## Pairing the runs

Only the even-sector estimate needs this step. Within a forward
run without pushes, the excess e of prefix mass over length is
constant. Let r be the parity of the first cells of the aligned
pairs. It switches each tick. Odd prefix mass requires a cut
inside an odd-odd pair, as the possible single head has even
mass. Consequently odd mass implies \(r=e\bmod 2\). It also
forces a pull on the next step if that step is in this run.
Indeed the effective pile just before the pair in the sweep is
even. This holds at the head and propagates through each complete
pair by the gate rule. The first odd pile thus remains positive
after the gate on its left, and a push is excluded.

Group consecutive steps by twos starting at \(r\ne e\bmod2\),
trimming at most one tick at each end. Prefix mass is even at
both ends of each group. A first pull forces a second pull and
a first wait must be followed by a wait. Reversing therefore
gives pairs of identical instructions. Save the two trims,
including whether they occur, and the number of initial paired
waits exposed by trimming. What remains is a growth-first record
in paired units, possibly empty. Each paired wait requires both
physical waits to be legal.

## Paying for the interruptions

Put \(\mu=\max(1,h/n)\), \(L=\lceil\exp(K\sqrt{\log(2+\mu)})\rceil\)
for a sufficiently large absolute K. We may suppose
\(n\ge L^4,\ b\le n/4\). Otherwise the sector bound \(C\alpha^n\)
suffices for (1) with the constants enlarged. For \(d>n/L^2\)
sum (2). For the remaining d we have \(p\le n/L^2\).

Use ordinary or paired units as appropriate, with
\(\lambda=\alpha\) or \(\alpha^2\) respectively. Give each unit
of time weight \(\exp(-1/(L\mu))\), leaving the pushes and
trims unweighted. For s growths in a growth-first record, the
[uniform estimate (4)](rank-release-renewal.md#the-cost-of-a-long-block)
bounds the sum of weights divided by \(\lambda^s\), from **any**
starting word, by
\[
             C(L\mu)^2\exp(-c\log^2(s+1)).
\]
The bound includes the empty record. It is at most \(e^{-20}\)
when \(L\le s\le 2L\), by choice of K. If \(s\ge L\), split
the growths together with their following waits into
\(\lfloor s/L\rfloor\) groups of such sizes, fixed by s.
The starting word for each group is determined by the past, so
these bounds multiply.

There are at least \((k-l)/2-(p+1)\ge n/3\) growth units after
trimming. Thus there are at least \(n/(3L)-(p+1)\ge n/(4L)\)
large groups. Short runs, trim flags and initial paired waits cost
at most \((CL\mu)^{C(p+1)}\) in normalized weight, using a geometric
sum for each initial wait count. For fixed p the list of growth
counts has at most \(\binom{n+p+1}{p+1}\) possibilities. Its
logarithm is \(O(n\log L/L^2)\). The logarithms of all these
costs, including \(4^d\) and summation over k and p, total
\(O(n\log(2L\mu)/L^2+\log n)\le n/L\) for large enough K.

Restoring the time weights costs at most \(e^{n/L}\), and restoring
the growth factors costs at most \(\alpha^n\). This gives
\(C4^b\alpha^n e^{-3n/L}\) for small d. Combine with (2), absorb
\(4^b\) into the binomial power and use \(L^4\) in the final
denominator to cover small n. This proves (1).

## Origins in the packed counter

Use [one chain per isolated interval](rank-cover-chains.md) with
descending contacts or rises and \(r\ge1\). Let \(G_h\) count
distinct retained normalized origins for a fixed range of width w
whose next link has duration at most h. For \(w\ge 2b\), ambient
width n and \(B(u)=\exp(C\sqrt{\log(2+u)})\), we have
\[
           G_h\le C\binom{n+2b}{2b}^C\alpha^w
                        \exp(-cw/B(h/w)).                       \tag{3}
\]
Indeed the range is isolated at the origin by the preceding link,
and through the next link. Thus it evolves autonomously until
the selected contacts. Cut the isolated cycle at all permanent
holes. The [block containing the band](mass-kernel-cover.md#the-central-particles-are-in-a-single-stopped-basin-block)
is Catalan after translation and padding, with mass
\(m\ge w-2b+2\). For even ambient width the isolation cuts are
even ranks because odd cuts always meet. Cutting and translating
preserves the two sectors, with a missing partner filled by zero.
The same reasoning applies to permanent holes in the isolated
cycle.

Use (1) on the block with margins at most \(b-1\). Record also
the offset of its first site, the numbers of particles outside
on the two sides, and their positions. These fit in the binomial
power in (3). When \(b\le w/4\) use \(m\ge w/2\), and otherwise
the binomial factor absorbs the claimed saving. This gives (3).
For the remaining origins the retained links are time-disjoint
over the lap for this range, so with period p one obtains
\[
              N(b,r)\le n\max_{2b\le w\le n}
              \left(C\binom{n+2b}{2b}^C\alpha^w e^{-cw/B(h/w)}
                                      +p/(h+1)\right).
\]
Here N is the [repeated-cover count](rank-release-images.md).
The long links and even the improved short-link exponential base
still leave subexponential growth open.

## A critical gap estimate

Take n particles starting at zero with independent intervening gaps
of probabilities \(2^{-1-i}\) for \(i\ge0\), evolved in isolation.
The probability of completing the full descending scan by h is
at most \(C\exp(-cn/B(h/n))\), increasing C in B. Indeed a successful
row is Catalan by the [maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
Its probability is \(4^{1-n}2^{n-1-k}\) for last position k.
At slack \(n-1-k\le c_0n/B(h/n)\) use (1) with sufficiently small
\(c_0\). Above that threshold the lower tail of the sum of the
\(n-1\) gaps costs \(\exp(-\Omega(n/B(h/n)^2))\), by their mean
one and finite exponential moments. Absorb the square by increasing
C. In particular any fixed linear deadline has exponentially small
success probability.

## Checks

The [encoder and decoder](rank_ordered_capacity.py) implement both
systems of units. The [tests](test_rank_ordered_capacity.py) compare
with direct contact scans for every band on every Catalan row through
width eight, with horizon twice the width, and on the packed cycles
through width twenty for full and one-particle margins at three times
the width. They test the exact finish against a deadline one tick
earlier and reconstruct the initial rows.

    python3 -m pytest -q test_rank_ordered_capacity.py
