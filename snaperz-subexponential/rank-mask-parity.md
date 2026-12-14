# Counting from separate delayed parities of collision masks

Take the inverse packed lap of width n from the root. Use cyclic
time, exterior zeros and
\[
 M_j(t)=[x_{j-1}(t)>0][x_j(t)>0],\qquad N_j(t)=M_j(-t).
\]
Score each word separately by its maximum distinct k-factor
count divided by k over positive k. Use cyclic factors here.
Removing the seam changes the score by at most one.

**A grid of strips.** Cover the sites by strips \([l,r)\) of
maximum width w. For each strip choose an integer \(a\ge1\)
and read the five **one-bit** words
\[
 U_h(t)=M_l(t)\oplus N_l(t-h)\oplus M_r(t-2h),
 \qquad h\in\{0,a,2a,3a+1,4a+2\}.
\]
Let Q be their largest individual score over the cover and T
the largest a. The [pair counter](rank-local-pairs.md) finds
the packed period, midpoint bit and pulse count from n alone in
deterministic bit work polynomial in
\[
                 n,\quad T,\quad Q,\quad \binom{n+w}{w}.
\]
Thus \(w=o(n)\) and \(\log(TQ)=o(n)\) suffice at every width.
All five delays can be far apart, even by much more than n.
No bound on any single mask is assumed. The growth of these
parity scores on the packed laps remains open.

**One site.** At each site j one may instead read just
\[
                 M_j(t)\oplus M_{j+1}(t-h)
\]
at three distinct nonnegative delays \(h_0<h_1<h_2\). Put
\(q=\gcd(h_1-h_0,h_2-h_0)\). This bounds the score of the
pair at j by \(2^q\operatorname{poly}(1+h_2,Q)\), where Q
now measures just those three words. The same holds for
\(M_j,N_{j+1}\) and their three parities, giving the
[opposite direction test](rank-clock-opposite.md) when used
at every site. This parallels the [integer delay
test](rank-block-grid.md) using only binary addition.

## A bound for binary filters

Let X be a column of b periodic binary words with a common
period. Write z for the backward shift \(zX(t)=X(t-1)\) and
use polynomials over the field of two elements. Take
\[
                 W=A(z)X
\]
with \(2b-1\) rows and entry degrees at most L. Suppose every
b-row square submatrix has nonzero determinant as a polynomial.
Hold b fixed. Put \(D=bL\) and let E be the largest individual
score of any row of W. Then the **joint** score satisfies
\[
                 E(W)\le\operatorname{poly}_b(1+D,E).       \tag{1}
\]
Let G be the gcd of the square determinants after discarding
all powers of z, and \(s=\deg G\). We also have
\[
                 E(X)\le 2^s\operatorname{poly}_b(1+D,E).
                                                               \tag{2}
\]
The determinants need only be nonzero before reducing shifts
modulo the period. In particular there is no coprimality
condition involving the unknown packed period.

### A first difference in many rows

For any set I of b rows and any other row j, the adjugate
identity gives
\[
     \det(A_I) W_j = A_j\operatorname{adj}(A_I) W_I .
\]
All polynomials here have degree at most D. If the determinant
starts at power u, evaluation at \(t+u\) recovers \(W_j(t)\)
from its own preceding at most D bits and \(W_I\) on
\([t-D,t+D]\).

Compare two starts of W first disagreeing at offset \(d\ge D\).
At least b rows have their first difference in \([d,d+D]\).
Indeed, otherwise some b rows I agree through \(d+D\). Applying
the preceding identity to a row j differing at d gives a
contradiction. This argument uses the first difference of the
**measured tuple**. It avoids paying for D unknown bits in
each raw input.

Also, given \(W_I\) through \(d+D\), the first D letters of
each omitted row suffice to reconstruct W through d by the
same identity. These extra letters cost at most
\[
                  C=((1+D)E)^{b-1}
\]
choices in total, using the individual scores.

### Counting children

Use the [branch bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length)
on each row. Write \(B_i(d)\) for its increase in distinct
factor count from d to \(d+1\), starting with one empty word.
Then \(B_i(d)\le18E^2\). At most
\(2\sum_{v=d}^{d+D}B_i(v)\) row factors of length \(d+D+1\)
have a prefix of length in \([d,d+D]\) admitting two next
letters. Specify the last such prefix and the chosen next bit.
The rest is forced.

Count the children of branching d-factors of W, for \(d\ge D\).
Compare one start witnessing each child with one for a sibling.
Choose b differing rows as above. Each row factor of length
\(d+D+1\) has such a branching prefix. These b factors leave
at most C possibilities for the child, giving
\[
       B_W(d)\le C\sum_{|I|=b}
                  \prod_{i\in I}\left(2\sum_{v=d}^{d+D}B_i(v)\right).
\]
The right side is polynomial in \(1+D,E\), uniformly in d.
The number of joint D-factors is at most
\(((1+D)E)^{2b-1}\), which also bounds the count at smaller
lengths. Summing the increments proves (1).

### Charging only the common recurrence

Triangularize A by invertible polynomial row operations. Start
at the first column and work down the diagonal. To replace two
nonzero entries u and v below the previous pivots by their gcd
g and zero, multiply their rows by
\[
               \begin{pmatrix} c&d\\ v/g&u/g\end{pmatrix},
                     \qquad cu+dv=g .
\]
The determinant is one. Euclidean division allows c and d
of degrees at most the larger input degree, by reducing c
modulo \(v/g\). Also allow row swaps. The number of operations
is bounded in terms of b, and each at most doubles the largest
degree in the augmented matrix \([A\mid I]\). We obtain
\([T\mid R]\) with degrees bounded by \(m=O_b(D)\), where
\(TX=RW\) and T has an upper triangular top square with
nonzero diagonal and zero rows below.

The gcd of maximal minors is invariant. Each new minor expands
as a polynomial combination of old ones by multilinearity and
the inverse operations give the converse. Hence the product of
the diagonal entries after removing initial powers of z equals
G. Write \(s_j\) for the corresponding normalized degrees, so
\(\sum_j s_j=s\).

Solve from the last coordinate to the first, numbering from
zero. To recover \(X_j\) on \([-jm,k+jm)\), supply its preceding
\(s_j\) bits. If the diagonal entry starts at power u, evaluation
at \(t+u\) recovers \(X_j(t)\) from these earlier bits and the
already known higher coordinates and W within distance m of t.
Thus W on \([-bm,k+bm)\) and s seed bits suffice. This gives
at most \(2^s(k+2bm)E(W)\) possibilities, proving (2).

## Choosing the delays

For the site take \(b=2\), with rows \((1,z^h)\). Each
normalized determinant is \(1+z^{h_j-h_i}\) for \(i<j\).
Their gcd is \(1+z^q\) by ordinary Euclidean division of
the exponents.

For a strip take \(X=(M_l,N_l,M_r)\) and rows
\((1,z^h,z^{2h})\). Every triple of distinct delays gives a
nonzero Vandermonde determinant. After removing powers of z
it is the product over its three pairs of
\(1+z^{|h-h'|}\). The first and last triples in the displayed
five delays have normalized determinants
\[
                   (1+z^a)^4,\qquad(1+z^{a+1})^4 .
\]
Their gcd is \((1+z)^4\). Every triple has at least one pair
at even distance, so all determinants contain this factor.
Thus (2) costs just **four initial bits** beyond its
polynomial factor. More generally any five distinct delays
between zero and \(o(n)\) work, since then even D is \(o(n)\).

Finally the [strip replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
uses the joint word of those three masks, one initial prefix
mass and one initial strip row. It bounds every neighboring
pair in the strip by
\(2(n+1)(n+2)\binom{n+w}{w} E(X)\). Applying this on the cover
proves the counting statement.

## Checks

The [tests](test_rank_mask_parity.py) triangularize the filters
and reconstruct finite windows from measured letters and exactly
s initial bits. They cover every strip through width 13 with
cyclic margins, synthetic inputs with irregular delays, and
first differences where exactly b rows change.

    python3 -m pytest -q test_rank_mask_parity.py
