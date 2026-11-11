# All-width terminal-window counts from a finite inverse light cone

Fix a binary word w of length k. Let N_w(n) count all Catalan states
x of width n whose terminal observations at times 0,...,k-1 under A
are w. There are effectively constructible integer polynomials P_w,Q_w
such that

    sum_(n>=1) N_w(n) z^n = P_w(z) + Q_w(z) C(z),       (1)

where C(z)=sum C_n z^n=1+z C(z)^2 is the Catalan series. Construction
enumerates C_(k+1) possible suffixes and the smaller-width exceptions.
It does not enumerate a width-n orbit. Its cost is exponential in k,
so this is a fixed-window enumeration theorem, not a fast period counter.

Two consequences are particularly concrete:

* Successive terminal-one visits can never be separated by exactly
  3, 5, or 7 sweeps, at any width or on any Catalan cycle. The smallest
  possible odd gap greater than one is 9, attained at width five.
* For a uniform Catalan state of width n, every fixed terminal-window
  probability converges as n grows. Every limit is a dyadic rational.
  The resulting stationary binary process is neither a first-order nor
  a second-order Markov chain.

These are full-domain statements. They do not give the distribution
on the canonical cycle, justify a canonical probability model, or bound
the largest section gap. The earlier bulk-cylinder theorem already
describes cyclic bulk evolution; this is a separate enumerative detour.

## 1. The finite inverse cone

Write I=A^-1. Its gates run right to left, with pair rule

    (a,b) -> (0,b)       if a=0;
             (1,a-1)   if a>0 and b=0;
             (a+1,b-1) if a>0 and b>0.

In one inverse sweep, the new suffix of length r depends only on the
old suffix of length r+1. The crossing gate is applied after all gates
farther right; a change farther left cannot return to those gates in
the same sweep. Induction gives:

    (x_last,(Ix)_last,...,(I^(k-1)x)_last)
    depends only on the last k initial cells, for n>=k. (2)

One can evaluate (2) on a shrinking triangle: record the last cell,
apply the inverse internal gates, discard the first cell, and repeat.
There are k(k-1)/2 gates. No unspecified boundary value is needed.

A length-k vector s occurs as such a suffix precisely when

    sum of the last j entries of s <= j,  1<=j<=k.       (3)

Every such s has the Catalan completion

    (k+1-sum(s)) || s

at width k+1. Conversely every width-(k+1) Catalan state gives exactly
one such suffix. Thus there are exactly C_(k+1) possibilities; this is
a complete all-width list, not a sampled training domain.

Finally A is a permutation. Mapping x to A^(k-1)x is a bijection from
states with forward word w to states with inverse word reverse(w).
We therefore reverse the triangle's observations before recording w.
This use of inversion matters: a forward sweep has no analogous
one-cell rightward propagation bound.

## 2. Count completions by their mass deficit

For each suffix s put h=k-sum(s), and let a_(w,h) be the number of
suffixes satisfying (3) with deficit h and chronological word w.
Here 0<=h<=k. The prefix of a width-n completion has m=n-k cells,
mass m+h, and nonnegative prefix surplus. Its count is

    F_h(0) = [h=0],
    F_h(m) = (h+2)/(2m+h) * binom(2m+h,m-1),  m>=1.    (4)

For a direct ballot proof, encode the prefix as a binary path with
m+h up steps and m down steps, ending in a down step. Remove that last
step and use reflection at height -1. This counts
binom(2m+h-1,m-1)-binom(2m+h-1,m-2), which simplifies to (4).
Equivalently F_h(m)=[z^(m-1)]C(z)^(h+2). This is the standard
[Catalan/ballot application of Lagrange inversion](https://doi.org/10.1016/j.jcta.2016.06.018);
the inverse light cone is the Snaperz-specific part of the argument.

Hence, for n>=k,

    N_w(n) = sum_(h=0..k) a_(w,h) F_h(n-k).             (5)

Widths 1,...,k-1 are computed separately. At width k the deficit-zero
suffixes already give the entire count. If B_w(z) is the resulting
polynomial of counts at widths 1,...,k, then

    sum_(n>=1) N_w(n)z^n
      = B_w(z) + z^(k+1) sum_h a_(w,h) C(z)^(h+2).     (6)

All coefficients on the right of (6) are nonnegative. The identity

    C^r = (C^(r-1)-C^(r-2))/z, r>=2

reduces (6) to (1). The prefactor z^(k+1) removes every possible
negative exponent, because h<=k. The degrees of P_w,Q_w are at most
k+1. Consequently, beyond the finite polynomial correction, every
k-bit word count is a linear combination of at most k+2 shifted
Catalan numbers. No fitted recurrence is used.

## 3. Exact short-gap distribution and forbidden waits

A first-return gap g to the terminal-one section is exactly the word
1 0^(g-1) 1. Write Q_g for Q_w; all P_w vanish for these first nine
gap words. The complete finite cone calculation gives:

| Gap g | Q_g(z), with generating function Q_g(z) C(z) |
| --- | --- |
| 1 | z-z^2 |
| 2 | z^2-z^3 |
| 3 | 0 |
| 4 | z^3-z^4-z^5 |
| 5 | 0 |
| 6 | z^4-z^5-z^6-z^7 |
| 7 | 0 |
| 8 | z^5-z^6-z^7-2z^8 |
| 9 | z^5-z^6-z^7-z^8-2z^9-2z^10 |

For g=3,5,7, both the small-width table and **every** suffix coefficient
a_(w,h) are zero. Equations (2)--(6) prove absence at all widths. They
are stronger certificates than vanishing in finitely many widths.

For g=9, the coefficient at width five is one. The target
(2,0,1,1,1) has a preceding section visit exactly nine inverse sweeps
earlier. Thus 9 is the sharp minimum odd nonunit gap. The formulas for
g=1,2 agree with the existing trailing-one inverse-gap rule; that rule
already excludes g=3. The new cone certificate includes g=5,7 and the
complete short-gap counts. Larger gaps are not classified here.

These counts sum over all cycles that meet the section. They are not
counts of canonical gaps, and do not require a bound on any orbit's
period. A zero count, unlike a positive frequency, applies to every
individual canonical orbit as well.

## 4. A dyadic stationary limit, with temporal memory

From (4), or the factorial formula for powers of C,

    lim_(n->infinity) N_w(n)/C_n
      = sum_h a_(w,h) (h+2)/2^(2k+1-h)
      = Q_w(1/4).                                      (7)

Thus the denominator divides 2^(2k+1). This dyadic law comes from
ballot enumeration, separately from the dyadic spatial periods of the
unary layer compiler. It holds for every fixed observation length.

For each finite n, uniform measure on C_n is A-invariant. Taking limits
preserves both left and right marginal consistency and stationarity;
the cylinder probabilities (7) define a stationary process. For two
observations, in order 00,01,10,11, the probabilities are

    11/16, 1/16, 1/16, 3/16.

For three observations, in lexicographic order, they are

    (43,1,3,1,1,3,1,11)/64.

In particular P(1)=1/4, while

    P(next=1 | 11)=11/12,
    P(next=1 | 1)=3/4.

The process is not first-order Markov. It is not second-order either:
P(100)=P(001)=1/64 and P(00)=11/16 are positive, but P(1001)=0.
A second-order Markov law would instead give
P(1001)=P(100)P(001)/P(00)>0. No assertion about all finite Markov
orders, ergodicity, or typical canonical behavior follows.

## 5. Implementation and scope

[terminal_window_counts.py](terminal_window_counts.py) returns the
suffix coefficients, exact small-width counts, P_w,Q_w, arbitrary-width
integer counts, limiting rational probabilities, and all-width absence
certificates. State and gate caps are checked before enumeration. A cap
failure produces no mathematical conclusion. State construction,
coordinate generation, cone gates, and small-width inverse gates are
reported separately. Storing or computing the width-n count itself
also pays for its output-sized integers; binary width input does not
make that potentially n-bit output free.

The construction uses O(k^2 C_(k+1)) elementary work up to the
smaller-width terms, and tables indexed by words and deficits. The
implementation still enumerates suffixes explicitly. There is no
subexponential guarantee when k grows with n, and no canonical
membership information is supplied by a positive count.

Six tests compare the formulas with independent forward sweeps, verify
ballot completions, check normal-form identities and stationarity, and
cover invalid inputs and resource caps. The independent audit and
saved construction costs are added separately.

    python -m unittest test_terminal_window_counts -v
