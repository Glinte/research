# One parity of a diagonal minimum in both directions

Use the [diagonal theorem](rank-mask-diagonals.md), including
its zero clock q on edge l. First **merge the letters zero and one**
of the diagonal minimum by putting
\[
              U(q)=(H_{l,b}(q)-1)_+ .
\]
Encode U by \(s=\lceil\log_2(n+1)\rceil\) ordinary bits. For
\(r\in\mathbb F_2^s\) take just one binary reading
\[
         Z_r(q)=r\cdot U(q)\pmod 2,\qquad
         D_r=E(Z_r(q),Z_r(-q)).
\]
Use the **same** r in the two directions. All logs below are
base two. A list of probes is admissible if for every two
nonzero s-bit vectors v and w at least a fraction \(\delta>0\)
of its entries r satisfy \(r\cdot v=r\cdot w=1\). Use fixed
absolute \(\delta\). All vectors work with \(\delta=1/4\).
A list of \(O(\log n)\) probes suffices, as shown below.

**Theorem.** In the [comparison at a chosen cut](rank-mask-diagonals.md#a-quantitative-comparison-at-a-chosen-cut),
with its notation and hypotheses, we have
\[
 E(M_i,N_i)\le \operatorname{poly}(n)\,2^{O(b+1)} C^2 G^4
                    2^{(2/\delta)\mathbb E_r\log D_r}.         \tag{1}
\]
The expectation samples the admissible list uniformly. In
particular, under the ordinary average assumption of the
diagonal theorem, exponential adjacent score forces
\(\mathbb E_r\log D_r=\Omega(n)\) for every fixed b at all but
\(o(n)\) cuts of the same linear interval, with the exponent
independent of b. Thus a positive fraction of the probes have
exponential scores there. This follows by the
[interval argument](rank-mask-diagonals.md#from-one-cut-to-an-interval)
unchanged, using \(\log D_r\le2n\).

The [lag test](rank-mask-lags.md) now uses only the individual
binary score \(F_r=E(Z_r)\) and the lag weight \(W_r\) of
\(Z_r(q),Z_r(-q)\). In particular
\[
 \inf_{b\ge0}\limsup_n \frac1n
       \mathbb E_{l,r}\log(F_r W_r)=0                         \tag{2}
\]
together with the ordinary average assumption suffices for
subexponential counting. The two lag orientations are allowed,
with arbitrary partitions into uniformly subexponentially many
classes. Equivalently use \(D_r\) in (2), by both lag bounds.
Neither the probes nor the partitions are inputs to the counter.
Growth on the packed laps remains open.

## A simultaneous separation lemma

Let two fixed words A and B have letters in \(\mathbb F_2^s\)
and lengths at least \(10a\). Let T be a set of N distinct
integers with diameter at most \(a/(s+1)\), such that no positive
difference in T is a period of either word. For each probe r,
let \(K_r\) be the largest size of a subset of T satisfying
the same requirement for the two projected words \(rA,rB\).
Then
\[
                   \mathbb E_r\log(2K_r)\ge\delta\log N .      \tag{3}
\]
We give the proof for \(N\ge2\). The claim for a singleton
is immediate.

### Recording the offsets for one word

For A we assign to each member of T a tuple of coordinates
distinguishing all N members. To each coordinate attach a
nonzero vector v. Given r, retain the coordinates with
\(r\cdot v=1\). A difference at any retained coordinate
will imply that the positive distance is not a period of rA.

Consider the linear forms whose projection on A has a period
at most \(a/(s+1)\). If they span a proper subspace, choose a
nonzero v orthogonal to that subspace. Use the integer itself
as the only coordinate. This gives the stated implication.

Otherwise take a basis of such forms and extend their readings
periodically to the full integer line. These s readings define
a periodic vector word extending A. Write p for its least
period, and \(p_r\mid p\) for the least period of its projection
by r. If any positive difference d in T is a period of the
finite rA, then \(p_r\mid d\). Indeed subtract the d-periodic
extension of rA from the projected infinite word. The difference
is a sum of at most \(s+1\) periodic binary words with periods
totalling at most a. It vanishes on the original interval, so
vanishes everywhere. To see this, the product of the operators
\(1+E^h\), one per summand of period h with E the shift,
annihilates the difference. Its highest and constant coefficients
are one, giving propagation in both directions.

Use as coordinates the residues modulo the full prime powers
dividing p, one per prime. They distinguish T because p would
otherwise divide a difference, giving a period of A. For a
prime \(\ell\mid p\) the vector word changes somewhere under
the shift \(p/\ell\). Use the nonzero difference vector there
for v. A probe retaining this coordinate has \(p_r\nmid p/\ell\),
so \(p_r\) contains the entire \(\ell\)-power. This proves the
required implication. Construct the coordinates for B separately.

### Keeping distinct coordinates on both sides

Use any fixed order of the coordinates on each side. Take a
uniform random member t of T. On its path through the prefix
tree of the tuples for A, give each coordinate weight equal
to minus the log of its conditional probability given the
earlier coordinates. These nonnegative weights sum to
\(\log N\) **at each t** by telescoping. Do the same for B.
Let \(I_A(t,r)\) and \(I_B(t,r)\) be the respective sums of
retained weights. Admissibility for every pair of coordinates
gives
\[
 \mathbb E_r[I_A(t,r)I_B(t,r)]\ge\delta(\log N)^2,\qquad
 \mathbb E_r\min(I_A(t,r),I_B(t,r))\ge\delta\log N,            \tag{4}
\]
since neither weight sum exceeds \(\log N\).

Fix r and any one value of the retained A tuple. Then
\[
                 \sum_{t\text{ with this value}}2^{I_A(t,r)}
                    \le N .
\]
Indeed, divide by N to get the sum of products of transition
probabilities **only at unretained steps**. This is at most
one by taking the prescribed child at retained steps and
discarding a path if that child does not exist.

Choose a maximal list of members of T with retained A tuples
all distinct and retained B tuples all distinct. Its size is
at most \(K_r\). By maximality every member shares one of the
listed A or B tuples. Thus
\[
       \sum_{t\in T}2^{\min(I_A(t,r),I_B(t,r))}\le 2NK_r.
\]
Taking logs of the mean and using (4) proves (3). This step
ensures that the **same subset** works on the two words.

## Applying the lemma on the zero clock

Follow the diagonal proof through the
[change to zero indices](rank-mask-diagonals.md#changing-to-zero-indices).
There are fixed ordinary and reflected minimum patterns, with
respective origins x and y, on intervals containing
\([-5a,5a]\). Two samples have a mismatch of the reflected
pattern at equal offsets from x, and an ordinary mismatch at
equal offsets from y. In each mismatch the compared minima are
both positive. Indeed the corresponding currents differ with
common supports, so the two paths must survive all the required
moves by [the support argument](rank-mask-diagonals.md#what-two-equal-support-strips-imply).
This is why merging zero and one retains both mismatches.

Use the resulting patterns of U and its reversal as A and B.
The integers \(y-x\) are distinct. Their pairwise distances
cannot be periods of either pattern, since each mismatch
compares two positions that far apart in the same pattern.
Conversely a distance failing to be a period supplies the
corresponding mismatch somewhere inside the pattern. This
converse works also after projection. Split the displacements
in \([-a,a]\) into \(O(s+1)\) bins of diameter at most
\(a/(s+1)\). Apply (3) in each bin. For a subset attaining
\(K_r\) the [overlap bound](rank-mask-diagonals.md#a-bound-for-two-overlapping-patterns)
applies to the projected pair, so
\(K_r=O((m/a)D_r^2)\). Since \(m/a=O(n)\), each bin contains
at most
\[
       \operatorname{poly}(n)\,2^{(2/\delta)\mathbb E_r\log D_r}
\]
samples. The other costs in the offset proof are unchanged,
proving (1).

## Discarding the most common amount for each diagonal shape

There is a stronger choice of U. At a positive minimum H
write the entire list in the defining minimum as
\[
        (H+\pi_{-b},\ldots,H+\pi_b),\qquad \min_j\pi_j=0.
\]
Choose **any** permutation \(f_\pi\) of \(\{0,\ldots,n-1\}\)
for each shape. Use
\[
           U(q)=
           \begin{cases}
             0 & H=0,\\
             f_\pi(H-1) & H>0.
           \end{cases}
\]
All conclusions above hold for this choice. Indeed, at each
of the two required mismatches the common supports force
the same additive difference on **every** transfer along
the compared segments. By the
[path identity](rank-mask-diagonals.md#the-path-in-the-other-time-direction)
these are exactly the diagonal entries, so the two shapes
agree. Applying the same permutation preserves the mismatch.
One can also use just the nested minima
\((H_{l,c}(q)-H_{l,b}(q))_{0\le c<b}\) as the shape, since
they are functions of \(\pi\).

In particular send the most frequent positive minimum of
each shape to zero. This removes every occurrence of a shape
with only one amount, regardless of how irregularly such
occurrences are placed. Of the occurrences with several
amounts, only deviations from that prediction need to be
tested. This uses ordinary mask data alone. The choices can
depend on the whole lap and vary with l and b. Make them
before averaging over r.

If J deviations remain, every \(D_r\le1+2J\). The two binary
words together have at most \(2J\) nonzero positions per lap,
so at most \(2Jk\) starts of length-k factors can see one
for \(k\) up to the period. Longer factors give score at
most one. In particular exponentially many deviations are
necessary at each of the cuts forced by (1), even under the
best shape-dependent choice of the discarded amount.

## A short list independent of the lap

Use \(k=128s\) independent uniform forms. For fixed nonzero v,w
let J count simultaneous hits. Then
\(\mathbb E[2^{-J}]\le(7/8)^k\). Hence the expected sum of
\(2^{k/8-J}\) over all ordered pairs v,w is at most
\(2^{2s}(2^{1/8}\cdot7/8)^k<1\). Choose each form in turn to
minimize the conditional expectation. Exact rational arithmetic
and enumeration of all forms and pairs take polynomial time
in n. At the end each J exceeds \(k/8\), giving
\(\delta=1/8\). The list may contain repetitions.
