# A typical interval mass suffices for exact counting

Choose a spatial interval uniformly from all nonempty proper
intervals of the n sites. At each tick record just the **total
number of particles** in that interval. Let E be the largest
number of distinct k-letter factors divided by k in this one
history, over positive k. Use inverse times from the packed
root through the last row before its first return. Time factors
do not wrap.

**Theorem.** A sufficient condition for subexponential counting,
at every width, is
\[
                        \mathbb E[\log_2 E]=o(n).
\]
Equivalently for every fixed \(\epsilon>0\), a fraction tending
to one of the intervals have \(E<2^{\epsilon n}\). The equivalence
uses \(1\le E\le p<4^n\). The counter starts with n alone. It does
not need to sample intervals, compute any scores or know which
intervals are simple. This is a sufficient condition and its
growth on packed laps is open.

In fact it suffices to study two lengths, and we can specify how
many exceptions are allowed. The argument works even if every
individual site and every prefix are among the exceptions to
a proposed bound on E.

## Three scalar observations

For convenience allow intervals to wrap in **space**. At the seam
between site \(n-1\) and site zero keep the actual flux zero.
The word of a wrapping interval has exactly the same score as
its nonwrapping complement, since the total is n. The fraction
of exceptions changes by at most a constant factor. There are
\(n(n-1)\) cyclic choices. A proper ordinary interval has at
most two preimages on replacing wrapping intervals by their
complements.

Split a short spatial interval into two adjacent nonempty
pieces. Write A and B for the mass words of the two pieces and
C for the mass of the union. Suppose each score is at most Q.
Then the joint word of the two masses has factor ratio
\(\operatorname{poly}(n,Q)\). Indeed the
[phrase bound](local-history.md#4-bounding-the-number-of-phrases)
gives separate grammars of polynomial size since \(\log p=O(n)\).
Apply the [addition theorem](additive-history.md) to \(A+B=C\).
This use of the third measurement matters. Two independent
small grammars can have a very large joint word.

Consider k consecutive ticks. Supply the initial piles in the
union and the k-letter **joint** mass factor. This determines
the entire k-row history of the union. To see it, use the
[inverse flux](local-history.md#1-enough-local-information)
through cut j just before site j,
\[
       F_j=x_{j-1}[x_j=0]-[x_{j-1}>0],\qquad
       x_j'=x_j+F_j-F_{j+1}.
\]
The three cuts from left to right are l, m and r.
At a step the input piles give every internal flux including
\(F_m\). At the seam use zero even if both end sites are
occupied. Conservation gives
\[
       F_l=A'-A+F_m,\qquad F_r=F_m-(B'-B).
\]
All piles can now be advanced. Iterate for the first \(k-1\)
steps. No outside history or extra letter at the end is needed.

For a union of w sites there are at most \(\binom{n+w}{w}\)
initial lists of total at most n. The same argument controls
the joint history of all its sites, even if they have no
common short period. In particular every single site inside
has factor ratio at most
\[
                      \binom{n+w}{w}\operatorname{poly}(n,Q).   \tag{1}
\]
The polynomial is absolute, independent of w.

## How many exceptions are harmless?

Let \(D\) be the largest individual occupancy score including the
root. For \(1\le b<n/2\), let \(N_b(Q)\) count spatial starts
whose b-site mass ratio exceeds Q, allowing spatial wrap. Then
\[
    2N_b(Q)+N_{2b}(Q)<2b
    \quad\Longrightarrow\quad
    D\le\binom{n+2b}{2b}\operatorname{poly}(n,Q).             \tag{2}
\]
Fix a site i. There are \(2b\) starts of unions of length \(2b\)
containing it. Split each into halves. An exceptional b-site word
can spoil at most two of these choices, as the first or the second
half. An exceptional union spoils one. Hence some triple passes
and (1) applies. Different sites may use different triples.

The [site counter](local_history.py) takes polynomial work in
n and D, since removing the root only reduces the factor counts.
Thus it suffices to have (2) at just one \(b=o(n)\) and
\(\log Q=o(n)\). Indeed
\(\log\binom{n+2b}{2b}=O(b\log(2+n/b))\). In particular one
may ignore \(o(b)\) exceptional positions at each of the two
widths. Neither b nor Q is an input.

For the typical-interval statement suppose \(D\ge2^{\epsilon n}\)
on a subsequence. Choose sufficiently small positive constants
\(\delta<1/8\) and \(\eta\) in terms of \(\epsilon\). For all
large n on this subsequence the right side of (2) is below
\(2^{\epsilon n}\) for **every** integer
\(\delta n\le b<2\delta n\) at \(Q=2^{\eta n}\). Thus
\[
             2N_b(Q)+N_{2b}(Q)\ \ge\ 2b
\]
for each such b. The two bands of lengths are disjoint. Summing
gives \(\Omega(n^2)\) different high-score spatial intervals,
also after taking nonwrapping complements. This proves the
theorem. The same argument can use only even lengths by
taking b even.

## At even widths one odd length is enough

Suppose n is even. For any odd b with \(1\le b<n\),
\[
         N_b(Q)<b \quad\Longrightarrow\quad
         D\le 2\binom{n+b}{b}Q .                              \tag{3}
\]
Only the mass word of a **single** covering block is used
for each site. No additional paired reading or addition
theorem is needed.

Indeed let \(P_j\) be the mass strictly before site j,
with \(P_0=0,P_n=n\). At inverse time t call cut j
paired if \(j+t\) is even. By the
[alternating sectors](support-alphabet.md#two-ticks-at-even-width)
the two sites across an interior paired cut have piles
\((0,\text{even})\) or \((\text{odd},\text{odd})\).
Prefix masses on unpaired cuts are even since the complete
pairs and any unpaired head before them have even mass.
Hence on a paired cut
\[
                        F_j=-(P_j\bmod 2).
\]
This holds at the fixed seam too.

The two exterior cuts l and r of the odd block have opposite
parities, also through the seam. The block total S differs
from \(P_r-P_l\) by zero or n. Therefore **the flux on the
paired side is exactly minus the parity of S**. The other
flux follows from \(S'-S=F_l-F_r\). As before one starting
row recovers the block history, with just an extra bit for
the starting time parity. The b starts covering a site
give (3). In particular an exponential D forces a positive
density of exponential scores also among odd lengths on
even packed laps.

For even b this single-step reconstruction can fail. On the
inverse width-12 lap, at times 14 and 24, sites 5 and 6
both start at \((1,1)\). Their six successive totals are
\(2,2,2,2,2,1\) in each case. The next rows on these sites
are respectively \((2,0)\) and \((1,1)\). The three-word
argument above avoids this ambiguity.

## Measurements

The [literal scanner](rank_block_mass.cpp) measures every
nonempty proper ordinary interval, including single sites.
It uses one suffix array at a time and stores the prefix
masses of one lap. This is a measurement tool with
\(O(n^2p)\) work and \(O(np)\) storage. It is separate from
the counting algorithm.

    g++ -O3 -std=c++17 rank_block_mass.cpp -o /tmp/snaperz-block-mass
    /tmp/snaperz-block-mass 21

Each line gives the length, zero-based starting site,
distinct factor count and maximizing k. The final line
gives n, p and the mean of \(\log_2 E\). These samples
show substantial variation and establish no growth rate.

| n | p | Mean log score in bits |
|---:|---:|---:|
| 14 | 198 | 3.766 |
| 19 | 936 | 4.527 |
| 21 | 1,874 | 5.009 |
| 24 | 942 | 4.735 |
| 27 | 5,634 | 6.273 |
| 30 | 4,702 | 5.383 |
| 33 | 36,536 | 8.791 |
| 36 | 37,586 | 7.763 |
| 40 | 21,606 | 8.190 |
| 42 | 185,444 | 10.229 |

The [tests](test_rank_block_mass.py) check all interval
scores against explicit factor sets through width 12.
They also verify the reconstruction for all spatial starts
and lengths through width 16 on the reversed scalar laps,
including blocks crossing the seam and the ambiguity above.
