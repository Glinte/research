# Learning visit times by ranks of monomial matrices

Write \(F(x)=z^t\) if the first inverse visit to \(x\) from the packed
root is at time \(t\), and zero if no visit occurs. Work over
\(K=\mathbb F_2(z)\). This is a tensor on the cells of a state. At a
cut after \(i\) cells, fix their total mass \(m\) and make the matrix
\(F(pq)\) with prefixes of mass \(m\) and endings of mass \(n-m\).

* Let \(r\) be the largest **rank over \(K\)** of these matrices.
* Let \(s\) be the largest number of nonzero terms of a determinant
  of size at most \(r+1\) in one such matrix. Include also all time
  prefixes, setting entries after any chosen time to zero. Count
  terms after cancellation in characteristic two.

**Theorem.** From \(n\) alone one can compute the period and physical
count in deterministic \(\operatorname{poly}(n,r,s)\) bit work. More
precisely the work is \(\operatorname{poly}(n,r)\) given an oracle
returning the orders at zero and one of determinants of matrices
of monomials or zeros. Every query has size at most \(r+1\) and
exponents of \(O(n)\) bits. The [sparse oracle](phase_minors.py)
gives the stated unconditional dependence on \(s\).

    from phase_series import packed
    print(packed(10))

The [learner](phase_series.py) has no restriction on the number of
overlapping paths in the resulting representation or the times they
predict before cancellation. It stores only actual first-visit
labels and pivot indices. The representation can have rational
functions with long series expansions internally.

This gives a sufficient growth condition. Both bounds
\(r,s=\exp(o(n))\) are open on packed laps. Since
\(s\le\min((r+1)!,1+(r+1)(p_n-1))\), even \(r=o(n/\log n)\)
alone would suffice. The maximum here is taken **within one mass
block**. Without this distinction the sum of ranks at the first
cut is already \(n\), since all head sizes occur.

## Interpolation over the valuation ring

Write \(\nu\) for the order at zero, \(\nu(0)=\infty\), and \(O(T)\)
in this note for terms of order at least \(T\). The functions of
nonnegative order form a ring. For a matrix \(M\) of such functions,
use ordered pivot row and column lists \(U,V\), with \(P=M(U,V)\)
invertible. The residual at an entry is

\[
 D(p,q)=M(p,q)+M(p,V)P^{-1}M(U,q).
\]

Start with empty lists. Append a pair where the nonzero residual
has **least order**. Its order \(e\) is the new pivot order.
The residual equals a bordered determinant divided by \(\det P\).

The pivot orders are nondecreasing. All coordinates of
\(M(p,V)P^{-1}\) and \(P^{-1}M(U,q)\) stay in the ring. Moreover
\(\nu(P^{-1})\ge-e\) entrywise after the last pivot of order \(e\).
Indeed the next residual update adds the outer product of the
selected residual column and row divided by the pivot. Both
divided vectors are integral by minimality. Interpolating a row
on the new basis uses its old coordinates plus that divided
residual times the correction for the selected row. The same
holds for columns. The block inverse formula adds an outer
product of the old integral coordinates with one appended unit,
divided by the new pivot. These prove all three assertions.

If \(M\) is known modulo \(O(T)\) for \(T>e\), truncating its
entries there preserves these bounds and changes all residuals by
\(O(T)\). Indeed for a perturbation \(E=O(T)\) of the pivot
matrix, \(1+P^{-1}E\) and \(1+EP^{-1}\) have integral inverses.
This preserves the bounds on both interpolation vectors. In
the difference of the two interpolation products, a change to
either bordering vector therefore costs \(O(T)\), as does a
change to the middle matrix by the inverse difference formula.
In particular one can discover a pivot from a time prefix through
its own order and keep it permanently.

## The stored entries and the trial

Assume \(n\ge2\). At every interior cut choose pivots as above,
separately by mass. Combine the blocks as a direct sum. Start with
the order-zero pivot from the root \(R=(n,0,\ldots,0)\) at every
cut. Write \(U_i,V_i\) for the lists at cut \(i\). Use one empty
prefix at zero and one empty suffix at \(n\).

The stored table \(B\) is exact through some known time \(b\)
on the probes specified below. Thus every entry is a monomial of
degree at most \(b\) or zero. Initially \(b=0\). Use

\[
 P_i=B(U_i,V_i),\quad P_0=P_n=(1),\quad
 A_i(a)=B(U_i\,a\,V_{i+1}),\qquad 0\le i<n.
\]

Here \(a\) is a letter and each matrix uses all pairs of the
indicated lists. Define two equivalent products by the factors

\[
 L_i(a)=A_i(a)P_{i+1}^{-1},\qquad
 R_i(a)=P_i^{-1}A_i(a).
\]

The trial \(H(w)\) is the product of the \(L\)'s on the word,
equivalently of the \(R\)'s by cancellation. Its value across
any split is \(L(p)P_i R(q)\), where the products follow the
positions of the prefix and suffix. All factors have nonnegative
order by the pivot bounds. Every path respects total mass.
The root prefixes are the sole pivots at mass \(n\), since the
only ending there is all zeros. Thus \(H(R)=1\) and all other
words starting with \(n\) have value zero.

### Probes through a gate

For this section write \(I\) for the inverse sweep and \(A\)
without a subscript for its forward inverse. Sweep a word of
any length, including a one-letter word. Include the entries of
the grids \(P_i,A_i\) and the word \(A(R)\) as probes. Also
include both words of each pair below. In each pair \(y=I(x)\).

* At \(0\le j<n\), take \(u\in U_j,v\in V_{j+1}\) and a letter
  \(c\). Use \(x=u\,A(cv)\), \(y=I(uc)\,v\).
* At \(1\le i<n\), take \(u\in U_{i-1},v\in V_{i+1}\) and
  letters \(a,b'\) with \((c,d)=I(a,b')\). Use
  \(x=u\,a\,A(b'v)\), \(y=I(uc)\,d\,v\).

The second pair describes one gate in a right-to-left sweep.
The suffix \(A(b'v)\) is restored to \(b'v\) before the gate,
and the remaining prefix is swept afterwards. The first pair
describes the boundary between two gates. In both tests impose

\[
                       B(y)=z B(x)\quad (y\ne R).             \tag{1}
\]

All tests may omit non-Catalan words. The gates permute the
Catalan domain even individually. Every pivot prefix is legal,
and pasting any ending of the matching mass from a legal row
preserves legality. The trial is therefore zero outside the domain.

### Reading probes from both ends

For each of those base probes \(w\), include the extension entries
\(B(w[:i],V_i)\) and \(B(U_i,w[i:])\) at each cut. Require

\[
\begin{aligned}
 B(w[:i+1],V_{i+1}) &= B(w[:i],V_i)R_i(w_i),\\
 B(U_i,w[i:]) &= L_i(w_i) B(U_{i+1},w[i+1:]).
\end{aligned}                                                 \tag{2}
\]

Use a starting unit at the empty ends. At the opposite ends
the result is the scalar \(B(w)\). Each scalar equation is just
one interpolation residual at a cut. A test on an existing pivot
row or column is automatic. No recursive closure of the extra
entries is necessary.

Suppose (1) and (2) hold modulo \(O(T)\), allowing \(T=\infty\)
for exact equality. By induction from the two ends,

\[
 B(w[:i],V_i)=L(w[:i])P_i+O(T),\qquad
 B(U_i,w[i:])=P_i R(w[i:])+O(T).
\]

The error does not grow since the multipliers \(R_i,L_i\) in
(2) are integral. Taking base probes from \(P_i\) gives
\(L(U_i)P_i=P_i=P_i R(V_i)\) to the same precision. Consequently
\(H\) agrees with **all** stored entries modulo \(O(T)\), including
the extra entries for (2).

## Why these few gate tests suffice

Write \(C_j(c)=B(U_j\,A(c V_{j+1}))\), with the sweep made
separately for each suffix. For the gate pair above we claim

\[
 z L_{i-1}(a) C_i(b') = z C_{i-1}(c) R_i(d) + O(T).          \tag{3}
\]

Indeed the left side is \(z B(x)\) by the backward equation in
(2). The forward equation at \(y\) gives
\(B(I(uc),V_i)R_i(d)=B(y)+O(T)\). Use (1) for the gate and
for the boundary just before it. This proves (3) unless a
comparison goes through the root. If \(uc\) has mass \(n\),
the only possible suffix is zero. Its right transition on
zero has value one and on any other letter vanishes. The two
input probes then coincide for the all-zero ending, which gives
(3) directly. This handles every root exception.

At the right end \(C_{n-1}(a)=L_{n-1}(a)\). Starting with
\(z H(x)\), move the boundary left by (3) once at each inverse
gate. Each move makes exactly the two-letter update in the
physical sweep. The surrounding factors are integral and there
is always **one** factor of \(z\). At the left end (1) yields
\(z C_0(c)=R_0(c)+O(T)\) for \(c\ne n\). It follows that

\[
                   H(y)=z H(Ay)+O(T)\quad(y\ne R).
\]

Together with \(H(R)=1\) this determines \(H=F+O(T)\) by
induction on the series degree, including zero on foreign cycles.
The extra terms of a trial need never be listed or even finite.

## Discovering the entries and pivots

Find the least order \(t\) of any discrepancy in (1) or (2).
For (1) compare two monomials. For (2) subtract the order of the
pivot determinant from that of the bordered determinant.
If \(t=\infty\), the trial is exact and we are done.

Otherwise the preceding proof gives \(H=F+O(t)\). The pivots
already have orders at most \(t\), and every true interpolation
residual has order at least \(t\). Here is a justification that
also covers ties. Inductively suppose the previous lower bound
on all true residuals is \(l\), every pivot order is at most
\(l\), and the data are exact through \(b\ge l\). This starts
at zero. By stability of interpolation and the gate identities
on true data, \(t\ge l\). For any cut and arbitrary \(p,q\),

\[
 F(p,V_i)=L(p)P_i+O(t),\qquad F(U_i,q)=P_i R(q)+O(t),
 \qquad F(U_i,V_i)=P_i+O(t).
\]

These follow from agreement on the pivot grids and \(H=F+O(t)\).
The exact residual at \((p,q)\) is therefore \(O(t)\).
For example replace \(P_i\) by the true pivot matrix in these
three expressions. The only product involving two error terms
uses an inverse of order at least \(-l\), giving order at least
\(2t-l\ge t\). Thus the new lower bound is \(t\).

Now fill every stored entry through \(t\). To read a previously
unseen word \(w\ne R\), evaluate \(H(Aw)\) **strictly below**
\(t\) and shift by one. This is possible with just the same
determinant queries. For an arbitrary prefix \(p\), evaluate
\(L(p)P_i\) modulo \(O(t)\) by the first recursion of (2).
The last display shows that each coordinate is zero or one
monomial at that precision. Its order alone determines it over
\(\mathbb F_2\). Thus after every letter retain only the orders
less than \(t\) and set the others to zero. This also works for
an exact final trial with \(t=\infty\).

If an old entry changes, record the new label and repeat. All
previously stored labels are permanent. If the first mistake
is in (1), the known source identifies the unique state at
time \(t\) immediately. Otherwise the new label, if any, can
be located by the reader. If no entry changes, an interpolation
test fails at \(t\) even though its entries are exact through
\(t\). Stability makes this a **true pivot of order \(t\)**.
Append it, enlarge the probe lists and fill the new entries
through \(t\) with the old trial's reader. One pivot at this same
order may be added simultaneously in each failing mass block.
The lower bound persists by the pivot update. This completes
the induction even when several corrections have the same time.

There are at most \(r\) pivots per mass block and polynomially
many blocks. All base probes and all extra entries use a
constant number of pivot indices, cut positions and letters.
Their lists can only grow, so the total number of ever requested
words is polynomial in \(n,r\). Every unsuccessful trial adds
a label or a pivot. This proves the claimed bound on trials
and all operations outside the determinant queries. Every
finite discrepancy order has \(O(n)\) bits, since it is bounded
by one plus the largest determinant degree and \(p_n<4^n\).

## Obtaining the count and terminal parity

Read \(F(A R)\) to obtain the period minus one as its exponent.
To count terminal visits modulo two we need the support tensor
at \(z=1\). Direct substitution into the trial factors can divide
by zero. Instead choose new prefix rows at every cut over the
ring of functions **regular at one**.

Start with the empty prefix. Given the previous selected rows,
extend each by every letter of matching mass. Restrict these
candidate rows to the old columns \(V_i\), using the exact
reader. Choose pivot rows by the same least-order rule, now
at one. They span all candidates with coefficients regular at
one, regardless of rank loss on substitution. Indeed restriction
to \(V_i\) is injective on the row space over \(K\), so any
exact representation of the restricted vectors holds on all
suffixes. By induction the previous chosen rows already span
every previous prefix over the local ring. Restricting that
identity to a fixed next letter shows the new candidates span
every new prefix as well.

Cramer's rule gives the coefficients at one directly. A row
replacement contributes one if its determinant has the same
order there as the basis determinant and zero otherwise. Extend
a vector of prefix multiplicities modulo two by summing these
coefficients over the letters at each step. Test the final
letter one explicitly. This obtains the terminal parity and
hence the [physical count](counting-results.md). The argument
uses neither an extra visit counter in the state nor a rank
assumption about that counter.

## The cost of the determinant oracle

All interpolation and evaluation queries are inside a single
mass block. A usual test uses a submatrix of the true tensor
truncated through \(b\). The reader can have one extra row from
a later time prefix. Expanding along that one row bounds the
number of terms of every minor in such a query by \((r+1)s\).
The basis changes at one use the untruncated true tensor.

The sparse implementation uses fraction-free elimination with
row interchanges. After eliminating \(k\) rows its trailing
entries are minors bordered onto the selected \(k\)-row block.
Indeed the update multiplies by the new pivot, adds the product
of the cross entries and divides by the preceding pivot, using
one for the empty pivot. Taking the two-by-two determinant of
the Schur complement gives exactly this bordered minor identity.
The divisions are exact. Polynomial long division uses one
iteration per surviving term of the quotient, so every operation
costs polynomial work in the stated parameters even for large
binary exponents.

For a nonzero polynomial \(f\) the least exponent gives its order
at zero. To compute its order at one, split at the largest power
of two \(d\) at most its degree, writing \(f=g+z^d h\). Then

\[
             f(1+u)=(g+h)(1+u)+u^d h(1+u).
\]

Both smaller polynomials have degree below \(d\). If \(g+h\ne0\)
recurse there. Otherwise add \(d\) and recurse on \(h\). Only
one branch is needed and the number of terms never increases.

## Checks and limitations

Run the [learner tests](test_phase_series.py) and
[determinant tests](test_phase_minors.py) with

    python3 -m unittest test_phase_series test_phase_minors

The learner has been compared with literal visits on every
Catalan state through width ten. At width thirteen it returns
period 129 and epsilon zero. The maximum rank in a mass block
is 14 there. The straightforward implementation needs 248 trials
and 42450 probe words, including zeros. In particular these
small tests give no empirical advantage over literal traversal.
The theorem controls discovery in terms of **true** matrix
statistics. It does not bound those statistics subexponentially.

### Rank bounds from a literal lap

The [measurement](phase_measure.cpp) counts distinct earliest
endings within a mass block. Choose one row per such ending and
divide each by its least power of z. The chosen columns now
give an identity matrix at zero, proving independence. Apply the
same test to the transpose. The upper bound is the smaller number
of nonzero rows and columns. Maximize the bounds separately over
all cuts and masses.

    g++ -O3 -march=native -std=c++17 phase_measure.cpp -o /tmp/snaperz-phase
    /tmp/snaperz-phase 69 2000000 --rank

| n | period | lower bound for r | upper bound | lower bound at (cut, mass) |
|---:|---:|---:|---:|:---|
| 12 | 34 | 8 | 9 | (5,6) |
| 13 | 129 | 14 | 16 | (7,8) |
| 16 | 466 | 20 | 24 | (9,10) |
| 31 | 115318 | 5146 | 6674 | (20,21) |
| 35 | 201661 | 13679 | 17692 | (21,23) |
| 50 | 439822 | 38785 | 50675 | (24,28) |
| 69 | 1125011 | 97192 | 126547 | (30,36) |

Even allowing unrestricted cancellation, these splits already
force many independent rows. The figures are finite tests.
