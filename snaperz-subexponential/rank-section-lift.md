# How far can a repeating gap count lift the period?

Use the [binary delay equation](rank-section-endpoints.md).
Each section has weight 438 and gaps in \(\{h,h+d\}\) for
\(h=3,4\) and \(d=1,2\). The first and last gaps are free.
Suppose the number of gaps per section repeats a block of
p positive integers. Write s for the delay in gaps and put
\[
           D=s+1,\qquad F=D(D+1)/2.
\]

**Theorem.** After F complete valid blocks, the gap word has a
unique forward continuation with this same drive. It is periodic
from the beginning. Its least period in whole blocks is r with
\[
        \log r=O\big(\sqrt{s\log(2s)}\big).
\]
Given the first s marker bits Z and a concatenation grammar for
one block of counts, the [algorithm](rank_section_lift.py) decides
infinite compatibility and finds r in polynomial time in s and
the grammar size.

Thus for \(s\le n-17\), a drive with \(p=\exp(o(n))\) produces
only \(\exp(o(n))\) distinct factors at any one length. This
also holds on a shorter stretch, which has at most \(146 Fp\)
gaps until the theorem applies. Each section gives a fixed-length
physical interval of 468 ticks in the
[section mask](rank-section-binary.md), so its factors obey the
same bound. The hypotheses here are local. We have no bound on
the complexity of the count drive on a full packed lap, and
the physical suffix may place extra restrictions.

## Finite verification and pure periodicity

A queue q holds s upcoming Z bits. Each gap removes the head
and appends the corresponding Y bit. Given a prescribed count
m the [one-section formula](rank-section-linear.md#a-formal-queue-map)
is affine over the rationals and also modulo 257. On binary
input the two tests are that the head is one and that the
computed first long indicator a satisfies \(a(a-1)=0\).
A valid step is injective. Reverse the queue and read the gaps
backwards, interchanging Z with Y. The reversed step has the
same prescribed count and the formula determines its output
uniquely.

In homogeneous coordinates \(v=(q,1)\) let M be the matrix
for one block. The validity tests anywhere in a block are
linear forms on \((v_i v_j)_{i\le j}\) at the start of that
block, by composing with the formal prefix matrices. The
lifted columns for \(v,Mv,M^2v,\ldots\) evolve under one
linear map in dimension F. The first F span the whole
sequence, since at the first linear dependence their span
is invariant. Hence all tests keep passing once F blocks
pass. This works modulo 257, where passing the tests on
binary inputs has the exact integer meaning.

There are finitely many queues and the valid steps are
injective, so the trajectory is periodic from the start.
Its least queue period in blocks equals the least such
period of the gap word. The queue determines the next
block, and the next s gaps with their boundaries determine
the queue. Any final partial block in the original stretch
agrees by the uniqueness of each step.

## Bounding the order

Work over the rationals on the span of the actual orbit of
v. The restriction of M has order exactly r, since fixing v
also fixes every iterate. Its minimal polynomial divides
\(X^r-1\), which has distinct roots. Thus r is the least
common multiple of the orders e of its eigenvalues, and
\[
                    \sum_{e\ \mathrm{distinct}}\varphi(e)\le D .
\]
Here is the degree argument. A monic irreducible rational
factor f of \(X^e-1\) containing a primitive root z has
integer coefficients. Indeed clearing denominators and
taking primitive factors preserves content one by reduction
modulo every prime, so the leading coefficients must be
units. For a prime \(p\nmid e\), let g be the analogous
factor containing \(z^p\). Then f divides \(g(X^p)\).
Modulo p the latter is \(g(X)^p\), so distinct f and g
would give a repeated factor of \(X^e-1\) in that field.
Its derivative precludes this. Iterating over primes shows
that f contains every primitive e-th root. Different orders
supply disjoint sets of roots, proving the inequality.

For each prime dividing r take its maximal power q in r and
assign it to one e divisible by q. Except for \(q=2\), the
totients in each group are at least two, so their product
dominates their sum for a nonempty group. The product divides
\(\varphi(e)\) by coprimality. Consequently
\[
     \sum_q\varphi(q)\le D+1,\qquad
     \sum_q q\le 2D+2=B,\qquad r\mid U=\mathrm{lcm}(1,\ldots,B).
\]
In fact \(\log\mathrm{lcm}(1,\ldots,X)=O(X)\). From k to
\(2k\) each new maximal prime power adds one factor of its
prime. That factor divides \(\binom{2k}{k}\) by counting the
multiples of the power in the factorials. Sum the resulting
log bounds over dyadic k. The powers \(q\le X\) therefore
contribute \(O(X)\) to \(\log r\), and the rest contribute
at most \((B/X)\log B\). Take \(X=\lceil\sqrt{B\log B}\rceil\).

## Exact computation

Double the grammar root until it specifies at least F
repetitions. Apply the [polynomial verifier](rank_section_linear.py)
once, keeping the matrix M for the original root. Begin with U
and remove prime factors whenever \(M^{U/p}v=v\), using the
current U at each test. Every comparison is exact modulo 257
because all actual columns are binary. The sieve only needs
primes through B, and U has \(O(B)\) bits.

For a faster implementation, eliminate the columns
\(v,Mv,\ldots\) modulo 257 until the first monic relation
\(f(M)v=0\). Then \(M^k v=v\) exactly when \(X^k=1\bmod f\),
by polynomial division and independence of the earlier
columns. The [checks](test_rank_section_lift.py) include
direct small orbits, powers of a block of length \(2^{140}\)
sections and an invalid continuation after a valid first block.

## One boundary alignment makes the counts automatic

Suppose two section starts are exactly \(s-1\) gaps apart.
Call their sections A and B. The marker equation forces gap
j of B to equal gap \(j-1\) of A for
\(1\le j<\min(|A|,|B|)\), numbering from zero. If B is
shorter, its first gap would have to equal the sum of at
least two remaining gaps of A. If A is shorter the same
argument compares its last gap with at least two gaps of B.
Both contradict \(h+d<2h\). Thus the counts agree, and the
first gap of B equals the last of A. B is A rotated one
place to the right.

The two next starts have the same spacing, and reversal
gives the argument for the two previous sections. Hence a
single such alignment determines a periodic continuation
through the entire stretch. Each block of the sections
between the starts rotates each of its words one more place.
Conversely these rotations always satisfy the marker
equation. The final Y of each section meets the next
corresponding first Z, and all other bits match by rotation.
The exact block period is the least common multiple of the
individual rotation periods, a divisor of
\(\mathrm{lcm}(1,\ldots,146)\).

For example take \(h=4,d=2\) and counts
\(79,83,89,97,101,103,107\), with all short gaps before
the \(219-2m\) long gaps of each section of count m.
Here \(s=660\). The words have distinct prime lengths and
both sizes occur in each. The block period is
**63,009,974,049,301**, computed directly by `rotations`.
This example is for the marker equation alone.
