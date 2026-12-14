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
