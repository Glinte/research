# Joining forward and inverse observations at a prime cut

Let \(\delta_h(z)\) be the [normalized count](erasure-polynomials.md)
of h ordinary terminal zeros, with \(\delta_0=1\). These
polynomials give the [activation growth threshold](erasure-law.md).
A table of forward deletion records through h can be reused to
find \(\delta_{h+k}\) with a short inverse calculation. Its
corrections have coefficients in \(\{-1,0,1\}\) **on individual
rows**. They also give a criterion comparing unrestricted erasure
growth with [atom growth](terminal-atom-growth.md).

## The signed correction

Consider the algebra of formal sums of Catalan rows, multiplying
by concatenation. Its unit is the empty row. Write C for all rows,
P for the nonempty primes (no proper nonempty balanced prefix)
and \(S_k\) for those with terminal zero at inverse times
\(0,\ldots,k-1\), including empty. Let \(F_k\) be the set covered
at every site over these same times. The
[rightmost miss](erasure-intervals.md#two-finite-factorizations)
and the first prime split give
\[
        C = S_k F_k,\qquad C=(1-P)^{-1}.
\]
In particular
\[
           R_k=F_k^{-1}=(1-P) S_k .
\]
The coefficient \(r_k(y)\) of the empty word is one. On a
nonempty row y, remove its first prime and write u for the rest.
Then
\[
             r_k(y)=[y\in S_k]-[u\in S_k].                    \tag{1}
\]
It vanishes if \(|y|>k\).

Here are two ways to check the degree bound. A prime of length m
has no zero interior prefix surplus initially. A zero at a cut
after one inverse tick requires zero surplus at that cut or its
left neighbor on the preceding tick, by the inverse gates. So its
terminal cannot first activate earlier than time \(m-1\).
Influence on the jth site after that prime, counting from one,
takes at least another j inverse ticks by the local rule. This
proves the bound also for a prime with no suffix.

Alternatively let J map a row to A of that row if the result
ends in zero or is empty, and to the zero vector otherwise.
Let H prepend a singleton. Then
\[
 R_0=1,\quad R_{k+1}=(J+JH-HJ)R_k,\qquad R_1-R_0=-(1).
\]
Here the final (1) denotes the one-cell row. Indeed
\(S_{k+1}=J S_k\) and for any y,
\[
           J(C y) = C(J-HJ+JH)y .
\]
Group prefixes x according to \(Ax\). If its terminal is
absent the resulting prefixes are exactly C less all rows
ending in one, giving \(C(J-HJ)y\). Otherwise the final one
acts on y and the remaining prefix is arbitrary, giving
\(C JH y\). This proves the recurrence. At most one cell is
added at a step. Each difference \(R_{j+1}-R_j\) has support
at most \(3^j\), with coefficients still only \(0,1,-1\) by
(1) and monotonicity of the two silence tests.

## The join

Let \(q_h(v)\) be the forward deletion polynomial of a length-h
bit string v. Write \(Q_y(v)\) for the outputs of the driven
queue with initial row y. Then
\[
    \delta_{h+k}(z) =
       \sum_y r_k(y) z^{|y|}
         \sum_{v\,:\,Q_y(v)=0^h} q_h(v).                      \tag{2}
\]
Indeed require k zeros at inverse times \(0,\ldots,k-1\) and
h more at ordinary outputs 1 through h. Before imposing the
second condition the rows are \(S_k=C R_k\). For a prefix x
and a signed final word y the second test requires no deletion
in the first h steps on \(x\Vert y\), which is precisely the
queue test on the deletion bits of x by
[composition](lazy-deletion-counting.md). Summing x and
dividing out the Catalan series gives (2). The contiguous
window can be translated because A is a permutation.

The [reference code](erasure_join.py) generates the differences
by the three linear transitions. Combined with the
[record bound](mass-kernel-carrier.md) this takes
\(O(1.73^h 3^k\operatorname{poly}(h+k))\) bit operations. The
[C++ scanner](erasure_join.cpp) trades time for space by
enumerating all y up to size k, testing (1) and retaining only
the two possible change times of a row. Its storage is dominated
by the length-h table. It scans the records in lexical order to
reuse [driven queue prefixes](erasure_driver.h). After a deletion it skips all
extensions of the failed prefix. The implementation uses
32-bit polynomial entries in the forward table and 64-bit sums,
checking both bounds.

## A bound from forty observations

The [coefficient table](results/erasure-join.csv) has one line
per length h from 0 to 40. Each line starts with h, followed by
the coefficients of \(\delta_h\) from degree zero through h.
All the nonconstant entries in this range are nonpositive.
At \(h=40\) the polynomial is negative at \(1000000/2622027\)
and positive at \(1000000/2622028\). Since \(1/\delta_{40}\)
counts rows covered through inverse time 39, this proves

\[
                         \beta > 2.622027.
\]

Reproduce the full calculation and check the overlap with a
different split using

    g++ -O3 -std=c++17 erasure_join.cpp -o /tmp/snaperz-join
    /tmp/snaperz-join 27 13 | cmp - results/erasure-join.csv
    /tmp/snaperz-join 28 9 > /tmp/snaperz-join-37
    head -38 results/erasure-join.csv | cmp - /tmp/snaperz-join-37

The first calculation took about 23 minutes and the second
about two minutes in the original run. The [small tests](test_erasure_join.py)
read the saved table, check through h=16 by the direct forward
calculation, and evaluate both signs using integers. They also
run the two algorithms at different splits through h=16.

## What changes of sign would imply

Let \(\gamma=\limsup E_n^{1/n}\) for the
[erodible counts](erasure-census.md), with arbitrary erasure
time. Always \(\gamma\ge\beta\) by containment. Let \(s_h\)
count changes of sign of the coefficient list of \(\delta_h\)
in increasing degree, ignoring zeros. Then
\[
      \limsup_{h\to\infty}\frac{\log s_h}{\log h}
             \ \ge\ 1-\frac{\log\beta}{\log\gamma}.             \tag{3}
\]
In particular \(s_h=h^{o(1)}\) would prove equality of the rates.
Even a bounded number of changes on **any unbounded subsequence**
would suffice.

For a proof take \(0<z<r<1/\beta\) and \(s=s_h\) at \(h>0\),
so \(s\ge1\). Put \(a=(r/z)^{1/s}\). For each sign change
choose the first index \(j_i\) of the new sign, in order.
The test polynomial
\[
           L(X)=\prod_{i=1}^s(1-X/a^{j_i-1/2})
\]
has \(L(a^j)\) with the sign of the jth coefficient whenever
this coefficient is nonzero. Thus
\[
 \prod_i(1-a^{1/2-j_i})=L(1)
 \ \le\ \sum_{m=0}^s [X^m]L(X)\,\delta_h(z a^m)
 \ \le\ \delta_h(z)\prod_i(1+a^{1/2-j_i}).
\]
The last step uses positivity and monotone decrease in the
argument, since \(1/\delta_h\) has nonnegative coefficients.
Consequently
\[
 \delta_h(z)\ge
 \prod_{i=1}^s \tanh\!\left(\frac{(i-1/2)\log(r/z)}{2s}\right)
                 \ge e^{-C_{z,r}s}.                            \tag{4}
\]
For the last bound use concavity of tanh on the positive axis
and \(s!\ge(s/e)^s\). If s stays bounded along a subsequence,
(4) and \(\delta_h(z)\downarrow 1/E(z)\) already imply
\(E(z)<\infty\).

For (3) suppose \(\beta<\gamma\) and take \(1/\gamma<z<r<1/\beta\).
The series \(\log E\) has nonnegative coefficients by the
[sorted product](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row)
and has the same radius as E, since exponentiating its sum
recovers E. Each block of width at most n activates in fewer
than \(E_n\) inverse steps. Indeed its cycle consists of
erodible rows of the same width, and appending a singleton
injects the erodible rows at each width into those at the next.
Therefore \(\log(1/\delta_{E_n})\) and \(\log E\) agree through
degree n and both have nonnegative coefficients.

For \(1/z<c<\gamma\) there are infinitely many n with
\([t^n]\log E(t)\ge c^n\). At \(h=E_n\), (4) gives
\(C_{z,r}s_h\ge(cz)^n\), whereas
\(\log h\le n(\log\gamma+o(1))\).
Let c tend up to \(\gamma\) and z up to \(1/\beta\).
This gives (3). It remains open whether such a separation can
occur.
