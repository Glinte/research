# A renewal bound for erasure with a time limit

Write \(H(x)\) for the time to empty under G, the ordinary sweep A
followed by deletion of a final one. Take \(H=\infty\) on failure.
This clock differs both from the ordinary period and from the time by
which every site has first been occupied. Write \(I=A^{-1}\).

**Theorem.** For \(T\ge n\ge1\) the number of width-n Catalan rows
with \(H\le T\) is at most

\[
 C\alpha^n \exp\left(-cn\exp(-C\sqrt{\log(2+T/n)})\right),       \tag{1}
\]

with absolute constants \(c,C>0\). Here \(\alpha=4\), or
\(\alpha=\sqrt{27/4}\) when restricted to the
[two even sectors](paired-layers.md). Thus any fixed linear time
limit gives a strictly smaller exponential base. For any polynomial
time limit the saving is \(\exp(-n^{1-o(1)})\).

The proof gives the same estimate for extending an **arbitrary**
given prefix, once n is large compared with its time allowance per
new site. The initial prefix may have unbounded mass. This feature
allows estimates for crossings inside rank covers.

## Reversing the eroder

In ordinary units a record consists of growth steps and waits.
Read records from an initial word v, using

* growth \(v\mapsto I(v\Vert1)\),
* wait \(v\mapsto I(v)\), allowed if v ends in zero.

Only records starting with growth are counted. There is one empty
record. Equivalently a nonempty record is specified by its gaps
\(j_1,\ldots,j_m\), each counting a growth and the waits immediately
following it. From the empty word these are exactly the reversed
[complete erasure records](deletion-code-counting.md), in bijection
with the erodible rows. Write \(E_{k,T}\) for the number of records
from empty of k growths and duration at most T, including
\(E_{0,T}=1\).

We also use paired units. A growth means two growths, a wait two
legal waits, and duration counts pairs. This is the reversed
[paired erasure](paired-erasure-clocks.md#2-a-closed-paired-erasure-map).
From empty it produces precisely the erodible staggered rows
in \(S_1\) of physical width \(2k\), with physical duration
twice the duration of the record. Use \(E_{k,T}\) in these units
as well. The reference growth per unit is

\[
       \lambda=4\ \text{in ordinary units},\qquad
       \lambda=27/4\ \text{in paired units}.
\]

For either choice, put \(\tau(v)\) equal to the largest legal first
gap. In ordinary units it is the first positive time when
\(I^t(v\Vert1)\) ends in a positive pile. In paired units it is
the first \(j\ge1\) when the word \(I^{2j}(v\Vert2,0)\) or its
next inverse sweep ends in a positive pile. Indeed two growths
give \(I^2(v\Vert2,0)\), and a paired wait tests both phases.
Both times are finite by recurrence on a fixed mass shell, since
the initial singleton is positive in the ordinary case and
\(I(v\Vert2,0)=I(v\Vert1)\Vert1\) in the paired case.

**Independence up to the deadline.** After one growth from v,
additional operations through time \(\tau(v)\), including this
time, act on the appended tail exactly as from empty. More
precisely the old enlarged prefix undergoes its closed inverse
sweeps. Until a second growth one may wait at that prefix. From
the second growth on, all operations also constitute a fresh
record on the tail. This holds since at every intervening physical
input after the first growth the enlarged prefix ends in zero
until the deadline. Its outgoing inverse gate is inert, also
within a pair of operations.

## Encoding completed blocks

For a fixed starting word v of arbitrary nonnegative occupancies,
let \(R_m(v,h)\) count its records with m growths and **exact**
duration h. Set

\[
    E_T(z)=\sum_{k\ge0} E_{k,T}z^k.
\]

For \(1\le h\le T\) and \(m\ge1\) one has

\[
          R_m(v,h)\le [z^m]\,\frac{z E_T(z)}{2-E_T(z)}.          \tag{2}
\]

Use the largest k for which \(s_k=j_1+\cdots+j_k\le\tau(v)\).
The gaps \(j_2,\ldots,j_k\) are a fresh record ending in a
row u with duration \(s_k-j_1\).

If \(k<m\), put \(r=\tau(v)-s_k\). Then

\[
                0\le r<\tau(u).
\]

Otherwise the next growth would exhaust its allowed gap in
the fresh system by time \(\tau(v)\), whereas \(j_{k+1}>r\).
In paired units the failed wait might test the terminal cell
one physical sweep **after** the deadline. The newly grown
tail has at least two cells, and this one-sweep terminal test
depends only on its last two cells, so it still agrees.
In particular \(k=1\) causes no problem, since \(\tau(\varnothing)=1\).
Encode this completed block of k gaps by the single fresh record

\[
                j_2,\ldots,j_k,r+1.
\]

Its duration is \(\tau(v)-j_1+1\le \tau(v)<h\). Its first
k−1 gaps and the deadline therefore determine the omitted \(j_1\)
as well. Replay the decoded k gaps from v and repeat from that
new word.

In the final block \(k=m\) relative to the remaining growths.
Encode just \(j_2,\ldots,j_k\), since the remaining duration
determines \(j_1\). This gives a sequence of positive-size
blocks with series \(E_T-1\), followed by one with series
\(zE_T\). Summing proves (2). The bound is uniform over v.
It counts possible records without assuming a fast way to find
their deadlines.

## The cost of a long block

The following two bounds are uniform in finite T, with some
\(\delta,c>0\).

\[
 \sum_{k\ge1} E_{k,T}\lambda^{-k}\le 1-\delta,\qquad
 E_{k,T}\lambda^{-k}\le C(T+1)\exp(-c\log^2(k+1)).              \tag{3}
\]

For the first bound, the sum for all nonempty Catalan rows at
\(1/4\) equals one, and some rows fail erasure. For example
\((1,2,1,0)\) has a permanently zero terminal site. In paired
units the containing family of staggered rows has counts
\(\binom{3k}k/(2k+1)\), whose nonempty sum at \(4/27\) is \(1/2\)
by the ternary tree series.

For the second bound, follow the ordinary closed trajectory from
each fresh row up to its erasure time. The erasing prefix remains
balanced and passes through every width, by
[prefix coupling](eroding-prefix-invariant.md). Thus every
zero-based rank i attains position i. Apply the
[reversible pebble proof](mass-kernel-rank.md#a-line-of-reversible-pebbles)
with one run of unit increments over the whole word. It gives
an output with simultaneous maxima, one per nested scale, or
many separated maxima on the initial row. The
[same Catalan count](mass-kernel-rank.md#counting-at-many-simultaneous-maxima)
costs \(\lambda^k\exp(-\Omega(\log^2(k+1)))\), including the
locations. To recover the original row include the output time,
at most \(2T\), and invert the ordinary sweeps. No first-cover
assumption is needed for this use of the pebble argument.

Consequently (2) gives, with possibly different constants,

\[
          R_m(v,h)\le C\lambda^m (h+1)
                         \exp(-c\log^2(m+1)).                   \tag{4}
\]

Indeed take \(T=h\) in (2) and normalize each coefficient by
\(\lambda^m\). Contributions from at least \(\log^2(m+1)\)
completed blocks have the asserted saving by the first part of
(3) and geometric summation. With fewer blocks, at least one of
the fresh records has at least \((m-1)/(1+\log^2(m+1))\) growths.
Sum the second part of (3) on this tail, reducing c. All other
records cost at most their total normalized weights, and one
may sum over all positions and numbers of blocks by the first
part of (3).

## Multiplying the savings

Put \(\mu=T/n\ge1\). Work for now in either system of units,
with n growths. For

\[
        b=\lceil \exp(K\sqrt{\log(2+\mu)})\rceil
\]

and sufficiently large absolute K, (4) gives uniformly in v and
\(b\le m\le 2b\)

\[
 \lambda^{-m}\sum_{h\ge1} R_m(v,h)e^{-h/(b\mu)}
       \le C(b\mu)^2 e^{-c\log^2 b}\le e^{-4}.
\]

If \(n\ge b\), split the list of gaps into
\(\lfloor n/b\rfloor\) consecutive groups of sizes from b through
\(2b\), fixed before reading the gaps. Each group starts with
growth, and the next starting word is determined by the past.
Multiply the uniform estimates, then remove the exponential
weight at total cost at most \(e^{n/b}\) for records of duration
at most T. This proves

\[
    \sum_{h\le T}R_n(v,h)\le \lambda^n e^{-n/b}
              \quad (n\ge b) .                                  \tag{5}
\]

For the fresh rows in (1), the crude containing family bound
\(\lambda^n\) suffices when \(n<b\), with a constant multiplier
in (1). In paired units replace n by half the physical width and
round the time limit down to pairs. For a row in the other sector
\(S_0\), its first ordinary sweep gives a distinct \(S_1\) row
and does not delete. This proves (1) on both sectors.

## Checks

The [tests](test_rank_release_renewal.py) encode and decode all
growth-first records of at most nine ordinary or six paired
operations from every prefix of up to three cells with occupancies
through three. They verify the fresh records against direct
G erasure through physical width eight and duration twelve.

    python3 -m unittest test_rank_release_renewal
