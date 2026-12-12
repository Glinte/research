# A growth dichotomy from geometric renewal

Write S_m for the size of the [stopped root basin](peak-gap-stopped.md),
and b(x) for the zero-based last site. On the whole integer line take
i.i.d. occupancies of law

    P(X_i=a)=(1-q) q^a,      0<q<1,

and evolve by the [stationary inverse rule](bulk-stationary-law.md).
A permanent zero means a site that stays zero at all nonnegative times.
Let lambda(q) be its probability at the origin.

**Exact criterion.** With reciprocal infinity interpreted as zero,

    1 / lambda(q) =
       sum_(m>=1) q^(m-1) sum_(basin x of width m) (1-q)^(b(x)+1).     (1)

When lambda(q)>0, the entire process splits almost surely into finite
independent systems at the permanent zeros. At a separator the next
system has mean length 1/lambda(q), including its right separator.
Every finite spatial window has periodic time history almost surely.

**Growth consequence.** Suppose limsup S_m^(1/m) < 4. Then for some
epsilon>0 the decomposition holds throughout

    0 < q < 1/2 + epsilon,

with exponential tails in both system width and mass, also when the
system is sampled at a typical spatial cell. In particular every fixed
window's temporal history has finite total Shannon entropy in this range.

Thus failure of almost sure local periodicity at criticality, or at
supercritical parameters arbitrarily close to criticality, would prove
limsup S_m^(1/m)=4. Even lambda(1/2)=0 would suffice. These are
conditional implications. The [critical zero entropy theorem](critical-records.md)
is unconditional and uses temporary records.

## One-sided words

Start at a fixed left boundary with an infinite i.i.d. word to its
right. Stop at the first permanent zero, counting the zero itself in
the stopping length W. Allow W=infinity. Permanence at a site is
decidable from the prefix through that site. While its occupancy is
zero the inverse gate to its right fixes it, so a finite prefix
permutation decides whether that site is ever positive. This test
also applies on the whole line, with the entire past in the spatial
direction in place of a finite prefix. In particular the event of a
permanent zero at the origin is independent of the sites to its right.

The successful stopping words are exactly the
[blocks](periodic-tree.md) of mass m and width w, having a single
permanent zero at their end. They form a prefix code and w<=m+1.
The only mass-zero block is a single zero. For m>=1 the blocks of
mass m are in bijection with the S_m basin rows. From a basin row x
take all sites through the first permanent zero, appending one if
needed. The width is B(x)+2, using the
[cycle maximum](peak-gap-tree.md). Conversely pad by zeros or drop
the final zero to get a width-m Catalan row. All proper prefixes of
a block have mass at least their length, because the first strict
deficit would be a permanent zero. These operations preserve all the
initial site histories by isolation at the permanent zero.

There is a second bijection. The finite words having no permanent
zero and ending in a positive letter are exactly the basin rows
trimmed through site b. Indeed every such word has nonnegative
prefix surpluses by the same first-deficit test. Padding by zeros
does not destroy any first activation, and trimming does not create
a permanent hole. A word of length r+1 satisfies these conditions
precisely when its length-r prefix has survived and its last letter
is positive. Thus the sum of the probabilities of these finite words
is

    sum_(r>=0) q P(W>r) = q E W.

Using the second bijection gives the series on the right of (1)
for E W.

## Passing to the stationary line

If lambda>0, spatial ergodicity gives permanent zeros in both
directions with frequency lambda. Conditional on one at zero, the
word to its right is fresh i.i.d. The successive blocks are independent
copies of the stopping word by prefix stopping. Their mean length is
1/lambda by the spatial frequency and the strong law, since infinite
mean would give zero frequency by truncation.

Conversely, if E W is finite, concatenate independent stopping words
in both directions with a boundary immediately before the origin.
Make this law stationary by choosing the central block with probability
proportional to length times its stopping probability, then choosing
the origin uniformly in that block. Equivalently, if T is the spatial
shift and Y the concatenation with fixed boundary, the new expectation
of a bounded function f is

    E [ sum_(j=0..W-1) f(T^j Y) ] / E W.

It is stationary by telescoping, since T^W Y has the original
fixed-boundary law. Its unmarked word is i.i.d. To see this take f
a cylinder on sites 0 through k. The right side of the fixed-boundary
concatenation is an i.i.d. word by construction. Average f along that
word through the first N blocks. The empirical average tends to the
i.i.d. expectation. Grouping by blocks also gives the displayed
expectation in the limit. The group sums are integrable and depend
on at most k+1 consecutive independent blocks, so the strong law
applies along each residue modulo k+1. Stationarity covers translated
cylinders as well.

Every block evolves by its finite permutation, since the boundary
zeros stay zero. Its interior sites all become positive somewhere on
their finite laps. Therefore the marked boundaries in this stationary
construction are exactly the permanent zeros, of intensity 1/E W.
This proves (1), including the infinite case by contraposition.
The same decomposition works for both time directions by finite
invertibility and the almost sure forward inverse.

The [subcritical renewal](bulk-renewal.md) already gives a coarser
partition when q<1/2, with exponential tails by its Catalan formula.
Each new block then ends no later than the next strict deficit from
its own start. At q=1/2 the first strict deficit from a fixed start
still occurs almost surely, since the probabilities of the possible
balanced prefixes sum to C(1/4)/2=1. Hence W is almost surely finite
on the half-line at criticality, with mean still to be determined.
Blocks here may have mass above their width. The obstruction to a
stationary partition into Catalan words each followed by a zero does
not apply to this larger class.

## Critical exponential tails and analytic continuation

Write s_(m,d) for the number of blocks with mass m and degree
d=m-w+1, and M for the mass at stopping. At q=1/2,

    P(M=m) = sum_d s_(m,d) 2^(d-1-2m) >= S_m / (2 * 4^m)     (m>=1).

In fact **M has exponential tail exactly when limsup S_m^(1/m)<4**.
For the remaining implication choose eta>0 sufficiently small that
2^eta limsup S_m^(1/m)<4. The terms with d<=eta m have exponential
decay in m. For larger d bound s_(m,d) by the number of compositions
into w nonnegative parts, binom(2m-d,m). For any t>1 each such term
in the probability is at most

    (1/2) t^(-m) ((1+t)/2)^(2m-d).

The logarithm of t^(-1)((1+t)/2)^(2-eta) has derivative -eta/2
at t=1, so a fixed t close enough to one gives exponential decay
even after summing the at most m+1 degrees.

Now consider the total probability of stopping as a power series in
the two letter weights, evaluated at q and 1-q,

    sum_(blocks) q^m (1-q)^w.

In a sufficiently small complex disk about 1/2 this converges
absolutely and uniformly, by the critical exponential bound and
w<=m+1. Indeed a disk of radius a adds at most a factor
(1+2a)^(2m+1) to the mass-m bound. The sum is analytic there and
equals one on the subcritical real interval, so it remains one on
the entire disk. The same estimate gives exponential tails of M and
W at its real parameters, and length bias preserves exponential
tails. This proves the claimed extension.

Finally, a block and offset at a typical cell can be encoded in
O(1+M+W) bits by writing occupancies in unary with delimiters and
recording the offset. This finite-mean description determines the
entire cell history. A finite list of such codes suffices for any
fixed window. In particular its entropy rate is zero. This argument
concerns the product law. The [correlated transport sectors](ring-transport.md)
and [critical positive-entropy laws](critical-shift.md) have different
spatial distributions.
