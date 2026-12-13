# Polynomial site periods and exponentially many rank endpoints

For **every sufficiently large width n** there is a Catalan input with

\[
 \begin{aligned}
   p &= 2^{\Theta(n)}, &
   M &= O(n\log^2 n), &
   D &\le M, &
   J &\ge 2^{\Omega(n)} .
 \end{aligned}
\]

Here p is the primitive lap length, M is the largest primitive
occupancy period of any single site, D is the
[individual history ratio](local-history.md) and J counts
[distinct rank contact endpoints](rank-merge.md) on that lap.
On the first \(n-O(\log n)\) ranks **every internal cut has
contact in every \(O(\log n)\) consecutive sweeps**. For infinitely
many widths this holds on the full row. Even the
[adaptive statistic](rank-cover.md) \(M_b\) is exponentially large
at every margin \(1\le b\le n/2\).

Thus the [site period algorithm](site-periods.md) recovers p in
polynomial time directly from the row, without being told its
structure. The construction strengthens both the
[silent products](local-history-products.md) and the
[binary feedback example](local-history-feedback.md). Its scanners
have a permanently empty tail after their final join. These are
off-root examples, giving no estimate of M, D or J for the packed
orbit.

## 1. Nonlinear instructions

Use the [four register states and marker](local-history-feedback.md#1-four-states-with-a-common-clock)
with the [ordinary scanner and active joins](local-history-seams.md).
The controller holds bits \((a,b)\). Each instruction selects one
lane A or B and reads a tape bit x. It emits the old selected bit.
The new selected bit is x for an ordinary instruction or
\(x\mathbin{\mathrm{XOR}}(a\mathbin{\mathrm{AND}}b)\) for a
starred instruction. The other bit is unchanged.

The [new table](local_history_spectrum.py) gives the zero runs
and positive letters surrounding the two data letters \(1+x,2-x\).
Between them put 771572 zeros for an ordinary instruction. For a
starred one put 1743798820 zeros, a one, then 1526223174 zeros.
The resulting lengths and masses are

| Instruction | Tape letters | Mass |
| --- | ---: | ---: |
| A | 3657287 | 8 |
| B | 15385232 | 9 |
| A* | 3284982738 | 11 |
| B* | 3282691607 | 11 |
| Marker | 27433 | 4 |

The finite calculation in certificate checks all 32 transitions
and the four marker inputs by the
[ordinary sweep verifier](local_history_seams.py). For each
positive letter it compares the output and all physical tail
samples. Each zero run uses a verified register return within
500 sweeps on at most nine sites. In particular every ordinary
and starred instruction leaves the last retained site empty at
all corresponding sample times. The marker emits itself and
restores the controller. Precisely on input \((0,0)\) it gives
the fifteen runs of 48 ones needed at the join.

## 2. A counter and its active marker

Use b bits with \(b\ge2\). The
[period spectrum circuit](period-spectrum.md#1-a-local-circuit-implementing-all-the-multipliers)
adds one and exchanges zero with the prescribed modulus q,
encoding \(q=2^b\) as zero. Its clean states from zero have
primitive circuit period q for any \(1\le q\le 2^b\). Apply
the [two-stream schedule](frontier-six.md#2-a-layout-avoiding-the-exceptional-input)
with the new instructions. Put the marker before the first
instruction. Its identity action leaves the schedule unchanged.
The period spectrum calculation gives

    g = 26b-8 gates,        L = 4956b-2106 passes per application.

Each lane has L−1 instructions, of which 12g on A and g on B
are starred. With one marker per pass, the table gives the
following exact costs independent of q.

    S = 1203098230626 b - 381268254396        tape length
    C = 85240 b - 36119                       tape mass
    N = 543(S-1)+C+10                         physical width and mass
      = 653282339315158 b - 207028662173680
    T = 1627 S + C                            sweeps per pass
    K = L T                                   sweeps per application

The primitive physical period is \(Kq\). Any physical return
requires a scan boundary by the section code and then a whole
number of passes by the unique marker letter four. As in the
[stream return proof](frontier-six.md#3-period-and-occupancy),
the fixed \(A_0=1\) excludes a shift by \(2,\ldots,L-1\) since
those original positions were zero. A shift by one is excluded
by the initial \(A_1=1\) moving to position two, with no nonlinear
changes on the first pass of an application. Thus a return requires
whole applications, where the clean counter is recovered exactly.

At the start of pass s the controller contains
\((A_{-s},B_{-s})\) with indices modulo L in the
[moving streams](frontier-circuit.md#2-two-streams-and-a-clock).
The instruction schedule changes only \(A_1,A_2,A_3\) and data
bits in B. Thus A is supported on positions 0 through 3 and B
on indices congruent to 0, 1 or 5 modulo ten in its first 60b
positions. The remaining stream positions are zero. Every five
consecutive cyclic indices contain a simultaneous zero. Indeed
the longest possible run of the union is 0 through 3, and the
unused suffix separates the end from index zero. Consequently
there is an active marker among every five successive passes,
uniformly over q and all data.

## 3. Joining the counters

Take r distinct primes and let \(q_1,\ldots,q_r\) be their
largest powers at most \(2^b\). Use \(2r-1\) counters in order

    q_1, 1, q_2, 1, ..., 1, q_r.

The modulus-one counters limit the period seen by a single site.
With \(i=542(S-1)\) retain \(i+13\) sites per scanner and move
all discarded zeros to the end of the product. Offset successive
marker starts by \(i+2\). The common T and the certified marker
and tail timings meet the
[active join conditions](local-history-seams.md#3-active-joins)
for all passes. At a left hit the right scanner has header 220
just before each group of three hits. The interaction affects
only the left last site and the first two right sites and restores
the separate prediction on the third tick. Clipping the modified
last site to one recovers its isolated value. Hence the product
is Catalan and, by recovery of the isolated scanners in order,
has primitive period

\[
       p=\operatorname{lcm}_j(Kq_j)=K\prod_j q_j .
\]

Any site depends on its own isolated scanner and at most one
neighbor. The outgoing modification of the last site uses just
its own marker schedule, and the first two sites can additionally
use the previous scanner's schedule. Every neighboring pair
contains a modulus-one scanner. Thus every site has a period
bounded by \(K\max q_j\), which also bounds the number of factors
of any length at that site. This holds under time reversal,
omission of the initial state or inclusion of cyclic factors.

Every retained site is used in each interval of \(H=6T\)
consecutive output rows. Indeed the first five passes worth of
rows contain an active marker start for each scanner. The
[physical timing](local-history-seams.md#2-timing-the-last-occupied-site)
then uses all retained sites within T ticks. The last of the
prescribed hits is at offset \(i+13+111\cdot14+47<T\). An incoming
interaction leaves the two head sites untouched at the marker
start, while an outgoing one preserves positivity of each hit.
If a rank cut stayed free for the entire interval, its right
particle would be stationary and the preceding site empty
throughout, contradicting coverage.

Each disjoint H-tick block therefore provides a first endpoint
at which all cuts have seen contact since the block started.
These outputs are distinct by primitivity and normalization
leaves the first particle at site zero. Since \(6\mid L\),

\[
      J\ge p/H=(L/6)\prod_j q_j .
\]

## 4. Fitting the width

Let \(b=\lceil\log_2 n\rceil\) and \(U=2^b\) for the desired
width n. Choose the largest r such that \((2r-1)N\le n-4\).
For all sufficiently large n this gives \(r=\Theta(n/\log n)\).
The [elementary lcm estimate](period-spectrum.md#3-order-and-linear-representations)
gives \(\operatorname{lcm}(1,\ldots,U)\ge 2^{U-1}\).
Its prime powers each contribute at most b bits to the logarithm.
There are therefore at least \((U-1)/b\) primes through U, enough
since \(N>b\) and \(rN\le n-4\). Every chosen largest power
exceeds \(\sqrt U\). Otherwise its prime is also at most
\(\sqrt U\) and one more multiplication would fit. Hence

\[
   \prod_j q_j > 2^{br/2}=2^{\Omega(n)},\qquad
   K\max q_j\le K U=O(n\log^2 n).
\]

Append the [silent period-three padding](period-spectrum.md#2-pricing-the-program)
of width \(s=n-(2r-1)N\), with \(4\le s<2N+4\). The preceding
product has permanently empty terminal sites so the joining
rank cut is always free. The suffix has period three dividing K,
so the joint period remains p. The same distinct endpoints on
the first \(n-s\) ranks still witness J. Their block starts
also witness the adaptive bound for every margin at most
\((n-s)/2\). For larger margins through \(n/2\) take the full
rank range. The last s cuts are then outside the required band
since \(s=O(\log n)\), so the same starts still work. For a
sequence without padding, instead take \(r=\lfloor(2^b-1)/b\rfloor\)
and \(n=(2r-1)N\). All ranks then participate and the estimates
hold since \(n=\Theta(2^b)\).

The constants make literal rows impractical. For example at
\(n=2^{64}\) there are 443 scanners and the integer lower bound
for J has 13321 bits. The [checks](test_local_history_spectrum.py)
use the compressed tape, local sweep calculations, the stream
schedule, prime powers and exact integer costs.

    python3 -m unittest test_local_history_spectrum test_local_history_feedback \
        test_local_history_seams test_period_spectrum test_frontier_six

## 5. A small example with complete erasure

Even when every site is active, a full period need not appear at
any one site. Consider the width-19 row

    (2,0,6,1,0,0,1,2,0,0,0,0,1,1,2,0,1,1,1).

It erases to empty in 84 steps of the
[eroding prefix map](eroding-prefix-invariant.md). Its primitive
ordinary period is 438, and its individual site periods, in order,
are eleven copies of 146, one 73, and seven copies of 219. The
terminal site is occupied 16 times. Thus even two consecutive
sites together always have period strictly less than 438.

The [literal check](test_local_history_spectrum.py) uses ordinary
sweeps until the first return and tests each site period against
every divisor of 438. At the cut after twelve sites the prefix
surplus has period 73. Starting from the displayed row it is zero
except at phases 56 through 59, where it is 2, 2, 2, 1 in order.
The short boundary period allows different periods on its two
sides. This example leaves the asymptotic separation on erodible
rows open.
