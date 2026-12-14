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

[Allowing initial waits](rank-erasure-scales.md) and then
[grouping waits on different grids](rank-erasure-weights.md)
sharpens the scale \(\exp(C\sqrt{\log(2+T/n)})\) in (1)
to \(\exp(2\sqrt{\log 2\ \log(2+T/n)})\) times a power of
\(\log(2+T/n)\).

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

## Fixed durations

Let \(F_m\) denote the Catalan count \(C_m\) in ordinary units,
or the staggered count \(\binom{3m}m/(2m+1)\) in paired units.
Then for arbitrary v and \(m,h\ge1\)

\[
 R_m(v,h)\le F_m,\qquad
 h R_m(\varnothing,h)\le \sum_{i=1}^m E_{i,\infty} F_{m-i+1}
                       \le C\lambda^m (m+1)^{-3/2}.              \tag{6}
\]

To see the first bound undo the record from its final word by
ordinary forward sweeps, keeping the suffix instead of deleting.
After the specified time the result is v followed by a Catalan
suffix. Indeed the suffix starts empty. In the forward direction
each physical wait sweeps it and each growth prepends a singleton
then sweeps, by the zero and singleton boundary cases of
[prefix coupling](erasure-profiles.md#2-propagating-profiles-through-a-completion-jump).
The argument only uses the exact zero or one at the boundary, so
v itself may have arbitrary mass. In paired units two growths
prepend \((2,0)\) then sweep twice, preserving the staggered
sector. Knowing the suffix determines the full initial word of
these forward sweeps by invertibility. It also determines the
record, since each step back from a valid reverse extension
is forced by the terminal bit after sweeping.

For the second bound sum the durations of all fresh records of m
growths and total time h. To charge the ith gap take the fresh
prefix ending at width \(i-1\), say in word v. Its duration
is fixed by v. The number of possible continuations at the
remaining duration is at most \(F_{m-i+1}\) and each ith gap
costs at most \(\tau(v)\). Sum over v, using
\(\sum_v\tau(v)=E_{i,\infty}\) by extending each prefix by one
growth and its allowed waits. Finally use
\(E_{i,\infty}\le F_i=O(\lambda^i(i+1)^{-3/2})\) and split the
convolution at its middle.

## Slow rank crossings and finite activation

Take a width-w [first-cover witness](rank-release-speed.md).
The short-crossing count there can now use any fixed ratio
\(\gamma\) of ticks to sites. In fact for a crossing by m sites
in at most T ticks, the estimate on distinct endpoints admitting
such a witness is

\[
      \operatorname{poly}(w)\,\alpha^w
         \exp(-cm\exp(-C\sqrt{\log(2+T/m)})).                    \tag{7}
\]

No long left margin is needed. Use a constant-level interval
through the crossing, leaving the site immediately preceding
the final marker at the same level. Encode as before the prefix
at the end and the suffix at the beginning. Given the prefix,
undo the marker steps in reverse, starting with the move that
first reached the destination. This is exactly a growth-first
record with the prescribed, possibly unbalanced, source. Use
(5) when its size condition holds. Otherwise the exponential
saving in (7) is bounded by a constant and the ordinary
endpoint count suffices.

For the paired estimate, trim the beginning and end to the
alternating phases with forced even relative cuts as in the
[paired argument](rank-release-speed.md#counting-a-short-crossing).
Between them visits have the prescribed parity at both ends
of each two ticks, so the two bits agree. Record the trimmed
bits and the length of any final run of paired waits separately.
Undo these waits before applying (5) to the remaining pairs.
This loses at most two moves and a factor \(O(T+1)\). For
\(\log(T+2)\le c_0\log^2(m+1)\) with sufficiently small
fixed \(c_0\), the saving absorbs this factor after a change
of constants. Above this range enlarge C to use the crude
endpoint count.

Let \(B_n(T)\) now count Catalan words of width n on which each
site is positive somewhere in inverse times \(0,\ldots,T\).
In either ambient class one has

\[
 B_n(T)\le C\alpha^n \exp\left(
       -c\sqrt n\exp(-C\sqrt{\log(2+T/\sqrt n)})\right).          \tag{8}
\]

Indeed every prefix cut j must attain surplus zero. Otherwise
take the first later cut k with initial surplus zero, possibly
the full width. While j stays positive in surplus, all
intermediate surpluses stay positive and the zero pile just
before k stays zero. This follows directly by applying the
inverse gates from the right, since a positive pile with empty
right neighbour hands that neighbour all but one unit and
leaves the surplus there equal to its left surplus. Conversely
surplus zero before a site forces its occupancy positive.

Take \(m=\lfloor\sqrt n/10\rfloor\). At least m zero surpluses
on the initial row cost \(\alpha^n\exp(-\Omega(m))\) by the
[record count](rank-release-speed.md#many-disjoint-starts)
with constant level zero. Otherwise there is an interval
of m+2 consecutive interior sites with no initial visits.
Begin at a visit to its rightmost site and follow the marker
under A toward time zero. It crosses m sites within T ticks.
Code that crossing exactly as in (7), recording also the
visit time to recover the input. The polynomial in n and
factor \(T+1\) needed for this replay can be absorbed by
increasing C in (8) when \(\log(T+2)\le c_0\log^2(n+1)\)
for a sufficiently small fixed \(c_0\). Above that range,
increase C again so the crude containing family bound suffices.

In particular (8) saves \(\exp(-n^{1/2-o(1)})\) at any
polynomial activation horizon. Separate time windows may
serve different gaps in the initial row. The argument does
not give the linear-horizon strict base of (1) for activation.

## Checks

The [tests](test_rank_release_renewal.py) encode and decode all
growth-first records of at most nine ordinary or six paired
operations from every prefix of up to three cells with occupancies
through three. They verify the fresh records against direct
G erasure through physical width eight and duration twelve,
check the suffix injection in (6), and compare activation to
cut visits on all Catalan rows through width eight.

    python3 -m unittest test_rank_release_renewal
