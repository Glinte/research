# Testing a sum of separately compressed words

Suppose integer words \(W_1,\ldots,W_r\) have the same length
\(L\), with a binary concatenation grammar of at most \(g_i\)
rules for word \(i\). There is a deterministic algorithm finding

\[
   \min \{0\le u<L:\ \sum_{i=1}^r W_i(u)\ne 0\}
\]

or returning \(L\) for an empty set. It also works modulo two.
The bit cost is bounded by

\[
  r^{O(r)}\left(\prod_i g_i\right)
  \operatorname{poly}(\sum_i g_i,\log(L+2),b),
\]

where \(b\) bounds the letter bit lengths and we assume at least one
rule per word. In particular a bounded number of separate small grammars
suffices. For \(\log(L+2),b=n^{O(1)}\), a growing number also works
in subexponential time if \(r\log(r+1)+\sum_i\log g_i=o(n)\).
To test a fixed linear equation one may absorb coefficients into
the letters. A constant right side is a constant word.

The [three-word sum theorem](additive-history.md) over the integers
also constructs a joint grammar. That stronger conclusion fails
already at four inputs. Take two independent pulse trains of coprime
periods \(m,m+1\) and their negatives, with one pulse per period.
Over two joint periods the vector word contains at least \(m(m+1)\)
different length-\((m+1)\) substrings, recording both phases.
The inputs have \(O(\log m)\) rules apiece. Here the price for
checking the equation stays polynomial in \(\log m\).

## A scan with margins

Scan dyadic intervals from left to right by recursive bisection,
starting at a power of two covering the input. Skip intervals lying
wholly past the end. At single positions test the sum directly,
halting on failure. For longer intervals \([u,u+k)\) first try
to certify the sum, descending to both halves only if needed.
A certificate is attempted only with a full margin of \(k\)
on either side, so \(u\ge k\) and \(u+2k\le L\).

In each word descend the grammar until \([u-k,u+2k)\) straddles
a rule seam, strictly containing letters of both children. Record
the rule and the bin of the enlarged window's starting offset in
the rule. Bins have width \(w=\lceil k/r\rceil\), starting at zero.
There are at most \(3r+1\) possible bins per rule since the start
must be within \(3k\) of the seam. Denote the residual offset in
each bin by \(a_i\), so \(0\le a_i<w\).

At scale \(k\) group attempts by all \(r\) rule-bin pairs and
the **parity of \(u/k\)**. Each group maintains a basis of row
vectors over \(\mathbb Q(X)\) or \(\mathbb F_2(X)\). For a new
attempt, test whether

\[
     v=(X^{a_1},\ldots,X^{a_r})
\]

belongs to the current span. If so, skip this interval in full.
Otherwise insert the row and descend to both halves.

## Why a dependent row certifies all k positions

On reaching \(u\), all earlier positions have passed. Every
previous row in this group came from an interval starting at most
at \(u-2k\), by parity. Its **entire enlarged window** therefore
passed, including the margin to its right. This remains true when
its row was inserted before either half was scanned.

Use the same templates \(T_i\) for the group, with local index
zero at the bin origin plus \(k\) in the rule. Write \(E\) for
forward translation by one position. Then
\(v(E)T(t)=\sum_i T_i(t+a_i)\) is the new sum at \(u+t\),
defined for \(-k\le t<2k\). Each basis row \(v_j\) gives zero
on that whole range.

Let the basis size be \(s\le r\). Choose \(s\) columns on
which the basis determinant \(D(X)\) is nonzero. If \(v\)
is in the span, Cramer's rule gives an identity on all columns

\[
        Dv=\sum_j D_j v_j
\]

where each \(D_j\) is the determinant replacing row \(j\)
by \(v\) on those columns. Every exponent in every determinant
lies in \([0,s(w-1)]\subset[0,k)\). Writing \(h=\deg D\),
apply the identity at \(t-h\) for \(0\le t<k\).
The right side vanishes because all its referenced indices
lie in \([-k,2k)\). On the left the desired sum at \(u+t\)
has nonzero coefficient, and all other terms refer to earlier
positions at or after \(u-k\). Induction on \(t\) proves
the certificate. It uses only an already verified prefix.
In particular the first bad letter can never be skipped.

## Work and implementation

There are at most \(2(3r+1)^r\prod_i g_i\) groups per scale,
and at most \(r\) descents per group. Only constantly many
intervals per scale intersect the word without full margins.
All visited intervals are children of descents, apart from the
root. Thus the number of visits is at most

\[
  O\left((1+r(3r+1)^r\prod_i g_i)\log(L+2)\right).
\]

A basis test keeps its nonsingular columns, trying each unused
column as the next one. At least one extension is nonsingular
exactly when the new row is independent, by subtracting its
unique interpolant on the old columns. Determinants of size
\(s\) expand into at most \(s!\) monomials, with exponents
of \(O(\log(L+2))\) bits and signed coefficients of
\(O(s\log(s+1))\) bits before reduction. Direct expansion
and sorting suffice. Balanced dictionaries or binary tries give
the stated deterministic bound for looking up groups.

The [implementation](carry_return_linear.py) uses the grammar
table from [local histories](local_history_words.py). Its
`first_nonzero(words, streams, binary=False)` accepts a list of
roots. [Tests](test_carry_return_linear.py) include the independent
pulse example with a late error, random literal comparisons and
a minor of different ranks over the two fields.

    python3 -m unittest test_carry_return_linear

## A rank bound independent of the number of inputs

There is a stronger bound on the number of dyadic windows if a
compressed rank query is available. The **exact query is NP-hard**
in general, as shown below. This separates the number of window
checks from their cost.

Keep the same dyadic scan and parity separation. At each scale
allocate one template for each pair of input word and grammar rule.
The number of templates is at most \(g=\sum_i g_i\). Use no bins
and no grouping by the choices of rules. In a template \(T_j\),
put index zero \(2k\) before the seam and use zero padding beyond
the rule. A window of the scan still picks one template per word.
If the enlarged window starts \(d\) before that seam,
\(1\le d<3k\), set \(a=3k-d\). Thus the sum at \(u+t\) is

\[
     L_t(v)=\sum_j T_j(t+a_j), \qquad -k\le t<2k ,
\]

summing over selected templates, with a row \(v\) of entries
\(X^{a_j}\) there and zero elsewhere.

Regard the \(4kg\) template slots of indices \(0,\ldots,4k-1\)
as independent variables. For each of the two parities keep a list
of previous rows \(v_i\). The query asks whether the new forms
\(L_t(v)\), \(0\le t<k\), add **all k dimensions** modulo the
span of the corresponding forms \(L_t(v_i)\). If so, append the
row and descend to both halves. This happens at most \(4g\) times
per parity. Otherwise there is an identity of linear forms

\[
       \sum_{t=0}^{k-1} c_t L_t(v)
         = \sum_{i,t} d_{i,t} L_t(v_i)
\]

with some nonzero \(c_t\). Take \(h\) maximal with \(c_h\ne0\)
and translate all indices by \(s-h\), for \(0\le s<k\).
The identity remains valid because the original variables were
independent. The translated prior forms vanish by the margins,
and the other new forms precede \(s\). The earlier proof again
allows skipping the window. Thus the number of queries is
\(O(g\log(L+2))\). The queries use only template names and
binary offsets. The actual letters enter only at literal checks.

Even a **one-sided relaxation** would suffice. A skip needs a
dependence as above. Descents could be allowed whenever the new
forms add at least \(k/\operatorname{poly}(g)\) dimensions.
The dimension budget would still give polynomially many queries.

## Obstruction for the exact query

Write \(A\) for the matrix of all prior rows followed by the new
row. The new forms add fewer than \(k\) dimensions if and only if

\[
       \lambda A=0,\qquad \deg\lambda_i<k,\qquad
       \lambda_{\rm last}\ne0 .                              \tag{1}
\]

Indeed coefficient \(t\) of a multiplier uses precisely translate
\(t\) of its row. Here \(k\) is binary encoded. The following
reduction uses either \(\mathbb Q\) or \(\mathbb F_2\). It gives
dense monomial rows with all exponents in \([k,2k]\), and every
previous row adds all \(k\) dimensions.

Take a Boolean 3-CNF formula. Use the root-of-unity encoding of
[Plaisted's polynomial divisibility problems](https://www.sciencedirect.com/science/article/pii/0304397584901300).
Assign distinct odd primes \(p_i\) to the variables, set
\(N=\prod_i p_i\), and take \(k\) to be the next power of two
at least \(N\). The first \(m\) odd primes for \(m\) variables
are polynomially bounded and can be found by sieving. In an
algebraic closure, \(X^N-1\) has \(N\) distinct roots. At such
a root \(z\), variable \(i\) is true if \(z^{N/p_i}=1\).
Every assignment occurs, for example at a root of order the
product of the primes of the false variables. The literal
polynomials are

\[
   X^{N/p_i}-1,\qquad
   \sum_{j=0}^{p_i-1}X^{jN/p_i}
\]

for the positive and negative literals respectively. They vanish
exactly when the literal is true, since \(p_i\ne0\) in the field.
For each clause \(C\), multiply its at most three polynomials and
reduce exponents modulo \(N\) to get \(P_C\). Keep repeated
signed monomials if convenient. Each list has polynomial length.

Use one principal polynomial unknown \(f\), one auxiliary \(h\)
and one \(q_C\) per clause, all of degree below \(k\). Impose

\[
      X^{k-N} f=h,\qquad f P_C=(X^N-1)q_C\quad\text{for all }C.
\]

The first equation forces \(\deg f<N\). A nonzero \(f\)
therefore has nonzero value at some \(N\)-th root, which
satisfies all clauses. Conversely, if the formula is satisfiable,
the common gcd of \(X^N-1\) and all \(P_C\) has positive
degree. Take \(f\) to be \(X^N-1\) divided by that gcd.
All quotients \(q_C\) exist and have degree below \(N\).
The other unknowns are uniquely determined by \(f\), including
when \(f=0\).

These linear equations have the form \(\lambda A=0\) with
polynomial entries. To obtain zero or monomial entries, assign a
fresh copy of an unknown to each occurrence of a term. An extra
equation \(y+x=0\) makes a negative copy. Two successive such
equations make a positive copy. This preserves uniqueness of all
unknowns given \(f\). Use a row for each unknown, with \(f\)
distinguished. Exponents are now between zero and \(N\).

Finally write \(B-C=(1-X)A\) using dense monomial matrices.
For a zero entry use 1 in both. For \(X^a\) use \(X^a\) and
\(X^{a+1}\). Let \(D\) be square of size the number of rows
with diagonal \(X\) and other entries 1, invertible by its
leading determinant term. Replace \(A\) by

\[
       X^k\begin{pmatrix} B&C&D\\ C&C&D\end{pmatrix}.
\]

The final block forces the lower multipliers to be the negatives
of the upper ones. The first block thus encodes the original
system. Since \(N\) is odd and larger than one, \(N+1\le k\)
as required. Put the upper row for \(f\) last. Without it
there is no nonzero relation even over the full field of
rational functions, by uniqueness at zero. With it, (1) holds
exactly for a satisfiable formula.

This is hardness for the unrestricted matrix query, with binary
exponents and a degree bound. It gives no hardness for the
sum of words or for packed counting. Nor does the proof force
a substantial dimension loss in satisfiable cases, as needed
to rule out the one-sided relaxation.
