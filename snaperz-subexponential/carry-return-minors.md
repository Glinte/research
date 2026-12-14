# Matching and sparse row reduction for phase determinants

The [phase series counter](phase-series.md) uses square matrices
whose entries are zero or \(z^a\), possibly with very large binary
exponents. It asks for orders of their determinants at zero and
one over \(\mathbb F_2\). The [matching oracle](carry_return_minors.py)
can answer just one of these questions at a time. It uses assignment
parity, small independent blocks, common divisors of matching-weight
differences and reductions of sparse polynomial rows. The full
determinant may have far more terms than any row in these calculations.

    from carry_return_minors import MatchingMinors
    from phase_series import packed
    oracle = MatchingMinors()
    print(packed(8, oracle))
    print(oracle.work)

The original [sparse minor oracle](phase_minors.py) handles
remaining blocks. Its costs, or equivalently sufficient bounds
for avoiding it with the methods below, are still relevant to
a subexponential algorithm.

## 1. Parity and matching components

Call the exponents prices and omit zero entries from the graph.
The value at one is the parity of all perfect matchings. A binary
rank test therefore certifies order zero there whenever this
parity is odd.

Use a minimum-price perfect matching. Its absence gives an
identically zero determinant. Otherwise subtract optimal assignment
potentials from the row and column prices and permute the matched
columns to the diagonal. The reduced prices \(r_{ij}\) are
nonnegative, with zeros on the diagonal. The removed monomial has
exponent equal to the optimum \(m\). Thus at zero the answer is
\(m\) precisely when the zero-price edges have an odd number of
perfect matchings. Again a binary rank test suffices.

Contract the diagonal and direct each remaining edge from its row
to its column. Every permutation uses only edges within strong
components, since its cycles are directed circuits. Conversely
each internal edge is used by a permutation, taking a simple cycle
through that edge and fixing all remaining vertices. Hence the
reduced determinant factors over the strong components. This
removes even the nonmatching edges that connect blocks in the
undirected incidence graph.

## 2. Compressing a block

For a strong component choose shortest-path distances \(a_i\)
from a common vertex. Put
\[
  w_{ij}=r_{ij}+a_i-a_j,\qquad
  g=\gcd\{w_{ij}:\ ij\text{ present}\}.
\]
All \(w\)'s are nonnegative and have the same matching sums as
\(r\). The gcd is exactly that of **all differences of matching
prices**. Indeed it divides every matching price in this block
with the zero diagonal. Conversely every closed walk decomposes
into simple cycles and their sums are matching prices. Each
\(w_{ij}\) is the difference of two closed walk prices, taking
the two routes to \(j\) and a common return path.

For \(g>0\) the block determinant has the form \(f(z^g)\) using
the divided prices \(w_{ij}/g\). If the two orders of \(f\)
are \(v_0,v_1\), the orders after substitution are
\[
                      g v_0,\qquad 2^{\nu_2(g)}v_1.
\]
At one this follows by removing the odd exponent first, which
has a simple root in \(1+z^{g/2^{\nu_2(g)}}\), then applying
Frobenius. A zero gcd means all reduced prices in the block
vanish. Add the orders of the blocks, adding \(m\) only at
zero. A zero determinant at any point in this calculation
has infinite order at either place.

## 3. Sparse leading rows

Use \(u=z\) at zero and \(u=1+z\) at one. Store a polynomial
row as an exponent-to-bitmask dictionary in the **original**
variable \(z\). Its order \(h\) and leading vector \(v\) are
specified by
\[
                           R=u^h(v+O(u)).
\]
At zero use the smallest dictionary key. At one split at the
largest power of two \(b\) not exceeding the degree, writing
\(R=L+z^b H=(L+H)+u^b H\). If \(L=H\), increase the order by
\(b\) and continue with \(H\). Otherwise \(L+H\) has degree less
than \(b\), and its first term in \(u\) is the required first
term. Recurse on \(L+H\) until a single monomial remains.
This takes polynomial work in the dictionary size, row width
and exponent bit length, independent of the expanded sizes in
\(u\).

Take the row of least order, breaking ties by the highest leading
column, the highest set bit of \(v\). Freeze the row if this
column has no pivot. Otherwise its pivot \(P\) has order \(b\le h\).
Use the replacement
\[
                         R\gets R+u^{h-b}P.              \tag{1}
\]
This eliminates the leading bit. At one the multiplier is a
product of \(1+z^{2^k}\) over the set bits of \(h-b\), so use
successive shifts and exclusive ors. A zero row certifies a zero
determinant. If all rows freeze, the leading vectors are independent
by distinct highest set bits. The sum of the orders then gives
the determinant order exactly.

## 4. Using an earlier version of the same row

There is another legal choice in (1). When a row returns to the
same leading column at **strictly larger** order, use its own
stored earlier version \(P\) of order \(b\). As with a pivot,
this cancels the leading bit. Only snapshots of the same still
unfrozen row are substituted this way.

Indeed, modulo the span of frozen rows, the earlier snapshot
equals a unit times the present row. This holds inductively
over the local ring of rational functions regular at the chosen
place. Adding a multiple of a frozen row changes nothing in the
quotient. Adding \(u^{h-b}\) times an earlier version with unit
ratio \(c\) multiplies the row there by \(1+u^{h-b}c\), another
unit. Hence the determinant order is preserved and the unit
relation continues to hold for every earlier snapshot. The
quotient argument remains valid as more pivots freeze. The
strict order test is needed for the unit assertion.

For example, write a dot for zero and show the exponents of all
other entries. Let \(D=2^{450}\) and process columns from right
to left at equal order as above. Consider
\[
 \begin{pmatrix}
 D+1&0&0\\ D+1&1&0\\ D&0&D+2
 \end{pmatrix}
 \quad\text{at zero},\qquad
 \begin{pmatrix}
 \cdot&1&\cdot\\ 0&0&0\\ D&\cdot&0
 \end{pmatrix}
 \quad\text{at one}.
\]
The two orders are \(D\). After one elimination each example
has a pivot \((0,1+u,0)\) in polynomial notation and a remaining
row \(X+Y\) with \(X=(0,1,0)\) and \(Y\) of order \(D\) with
nonzero first component at that order. Repeated use of the
pivot gives \(u^j X+Y\), one step per exponent until \(j=D\).
After the first such use, the stored row instead gives
\[
                    uX+Y+u(X+Y)=(1+u)Y.
\]
Both calculations now finish after a total of three
eliminations. The example tests the row procedure directly,
before the matching shortcuts.

## 5. Eliminating a recurring column

The history rule by itself can still require exponentially many
reductions in a fixed orientation. An optional third operation
is used on a third visit to the same leading column \(j\).
Take the actual frozen pivot \(P\) of order \(b\), and set
\[
                R\gets P_j R+R_j P.                     \tag{2}
\]
This clears the entire column, so the two copies of \(P_jR_j\)
can be omitted in the sparse multiplications. The determinant
order rises by exactly \(b\) on a nonzero determinant. Record
this correction and discard all earlier snapshots of \(R\),
since \(P_j\) need not be a unit. Subsequent snapshots within
the new epoch satisfy the same unit argument as above.

Here is an explicit family testing the distinction. Take
\(k\ge3,\ D=2^k,\ m=D/2\) and work at zero. In column order
\(d,c,a_0,\ldots,a_{k-1},q,r\), use the following rows in
order, where \(e_j\) is the corresponding unit vector.

* The first row has ones except at \(a_0,r\), where it has zeros.
* The second row is all ones.
* Next come \(e_{a_i}+z^{2^i}e_c\) in order.
* The last rows are \(e_q+e_d,\ e_r+z^D e_d\).

The diagonal is optimal. The matched graph is strongly connected
and the cycle through \(c,a_0\) gives gcd one. With the smaller
row index breaking a final tie, the second row freezes at \(r\)
and the first at \(q\). Reducing the last two rows against them
gives \(e_c+\sum_{i>0} e_{a_i}\) and \(e_{a_0}+z^D e_d\),
respectively. The auxiliary rows then freeze, reducing these
two to
\[
   \left(1+\sum_{i=1}^{k-1} z^{2^i}\right)e_c,\qquad
   z e_c+z^D e_d .
\]
The former freezes at \(c\). In particular the determinant order
is \(D\).

Write \(s=z^2\) and let \(P_0=P_1=1\),
\(P_{j+1}=P_j+sP_{j-1}\), using subscripted \(P\)'s for these
polynomials only. The identities
\(P_{2j+1}=P_j^2,\ P_{2j}=P_j^2+sP_{j-1}^2\) follow by
induction in characteristic two. Thus \(P_{m-1}=1\) and
\(P_m=1+\sum_{i=1}^{k-1}z^{2^i}\). Before any reduction
against the pivot at \(c\) the last row's \(c\) entry is
\(zP_{m-1}\). The first reduction gives \(zsP_{m-2}\).
At step \(j\), for \(0\le j<m\), the entry is
\[
                        zs^j P_{m-1-j}.
\]
Indeed each subsequent history reduction adds \(s\) times
the preceding snapshot by the recurrence. The orders of the
displayed entries increase by two and stay below \(D\).
The other entry retains order \(D\) throughout. The next
history step after \(j=m-1\) clears \(c\), so this takes
\(m-1\) history steps in addition to the first pivot step.

In contrast (2) clears \(c\) on its third visit, leaving only
the \(d\) entry of order \(D\). The test at \(k=70\) takes
76 reductions altogether, including the preliminary ones.
Transposing the input can also change the number required.
This family gives no lower bound for other pivot orders.

## 6. Work bounds

For an \(s\)-row block let \(B\) be the sum of the largest
exponents in each original row. A nonzero determinant has order
at most \(B\). At every stage the sum of row orders less the
accumulated corrections from (2) is a lower bound on this
same determinant order. Exceeding \(B\)
therefore certifies zero even when shifts have increased the
current polynomial degrees. Each reduction either increases
the corrected sum or decreases its leading bit index at equal
sum, since (2) cancels the leading bit at order \(h+b\).
Hence there are \(O(sB+s^2)\) steps even on a singular input
when using this cutoff. This bound can still be exponential in
the bit length.

The implementation charges steps and sparse dictionary sizes
separately. A supplied budget aborts the row test if exceeded,
never returning an unproved order. The default oracle tries both
orientations with (2) and snapshots, then with just snapshots,
then with neither, at a budget of \(8s^2\) per test. It uses
sparse fraction-free elimination if needed. All prices in the
bounded tests require only polynomial bit length. The maximum
degree over all rows and stored versions can at most double in
one step, since a shift uses an order difference bounded by the
current maximum degree.

Thus the oracle takes polynomial bit work per queried matrix
whenever the bounded tests finish. More generally the cost is
polynomial in the input and the largest support of a stored
minor in any fallback. This follows from the sparse product
and exact-division bounds of the phase series method. The gcd
and row reductions contain no uniform bound on that last size.

Run the checks in test_carry_return_minors and test_phase_minors.
They include random matrices compared with permutation expansion,
the two large gaps, assignment parity and gcd checks, and
end-to-end phase counts through a selection of widths up to eight.
