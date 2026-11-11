# All-width terminal-window counts from a finite inverse light cone

The subsequent [Boltzmann-law theorem](terminal-boltzmann-law.md)
proves the observed cancellation at every horizon, removes the
small-width correction construction, and identifies the limiting
process as a critical mixture of finite Catalan orbits. It also
settles the previously open questions of finite Markov order and
ergodicity for that ensemble law. The original cone derivation follows.

Fix a binary word w of length k. Let N_w(n) count all Catalan states
x of width n whose terminal observations at times 0,...,k-1 under A
are w. There are effectively constructible integer polynomials P_w,Q_w
such that

    sum_(n>=1) N_w(n) z^n = P_w(z) + Q_w(z) C(z),       (1)

where C(z)=sum C_n z^n=1+z C(z)^2 is the Catalan series. Construction
enumerates C_(k+1) possible suffixes and the smaller-width exceptions.
It does not enumerate a width-n orbit. Its cost is exponential in k,
so this is a fixed-window enumeration theorem, not a fast period counter.

Several consequences are particularly concrete:

* The set of possible k-bit terminal words is exactly the same at every
  width n>=k+1, and already contains every word possible at any width.
* Successive terminal-one visits can never be separated by exactly
  3, 5, or 7 sweeps, at any width or on any Catalan cycle. The smallest
  possible odd gap greater than one is 9, attained at width five.
* For a uniform Catalan state of width n, every fixed terminal-window
  probability converges as n grows, to an integer multiple of 4^(-k).
  An explicit conditioned random walk samples this law exactly in
  polynomial expected work. The stationary terminal process is neither
  a first-order nor a second-order Markov chain.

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

There is also an exact **language stabilization theorem**. The silent
four-cell cycle

    (1,2,1,0) -> (3,0,1,0) -> (2,2,0,0) -> (1,2,1,0)

can be prepended any number of times without changing the suffix's
ordinary history: each intervening gate has left occupancy zero when
it is reached. Thus any word occurring below width k can first be
embedded at a width at least k. Equation (2) then realizes it at
width k+1. Conversely a suffix with deficit h can be completed at
**every** width n>=k+1 by the prefix

    (n-k+h, 0^(n-k-1)).

Hence the terminal language is independent of width once n>=k+1 and
equals the union over all widths. This is about possible finite words,
not equality of their frequencies, or equality of infinite histories.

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
k: every term reducing C^r for r>=2 has a strictly negative exponent
of z. Consequently, beyond the finite polynomial correction, every
k-bit word count is a linear combination of at most k+1 shifted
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

Thus the denominator divides 4^k: (h+2)2^h is always even. This law comes from
ballot enumeration, separately from the dyadic spatial periods of the
unary layer compiler. It holds for every fixed observation length.
Language stabilization also shows that a word has positive limiting
probability if and only if it occurs at any width. Each nonzero
probability is at least 4^(-k), from any one positive summand in (7).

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
P(1001)=P(100)P(001)/P(00)>0. These short-window calculations alone
do not settle higher orders or ergodicity. The subsequent Boltzmann
identification proves nonergodicity and excludes every finite Markov
order, while still making no claim about typical canonical behavior.

## 5. An exact conditioned-walk representation and sampler

For one fixed valid suffix s of length k and deficit h, (7) gives its
limiting probability as

    pi(s) = (h+2) / 2^(2k+1-h).                         (8)

Grow the suffix from right to left, starting with height h=0. The next
occupancy a lies in {0,...,h+1}, and the new height is h'=h+1-a.
Taking the ratio of (8) for a||s and s gives the exact transition law

    Pr(a | h) = (h+3-a) / ((h+2) 2^(a+1)).             (9)

This is a concrete connection to conditioned random walks. Start with
the centered geometric increment 1-a, where Pr(a)=2^(-a-1), and kill
the walk when its height becomes negative. The function H(h)=h+2 is
positive harmonic for that killed kernel:

    sum_(a=0..h+1) 2^(-a-1) H(h+1-a) = H(h).

For example the finite sum follows by induction: its value S_h obeys
S_0=2 and S_h=(h+3)/2+S_(h-1)/2=h+2. Multiplying the killed transition
probabilities by H(h')/H(h), the definition of a Doob transform,
gives exactly (9). This establishes the connection algebraically;
no assumption about random typical trajectories is required.

Multiply these transitions along the suffix: the H factors telescope
and the powers of two give (8). Apply the inverse triangle and reverse
its observations. This samples precisely the limiting chronological
k-bit terminal law, rather than approximating it with a large finite
width or a trained classifier.

The implementation uses integer weights

    weight(a)=(h+3-a) 2^(h+1-a),
    total=(h+2) 2^(h+2).

An unbiased integer below total chooses a, using binary rejection.
Each draw accepts with probability greater than one half (or exactly
one for a power-of-two total). There are k transitions, h<=k, and
exactly k(k-1)/2 inverse gates. The expected random-bit use and number
of elementary operations are O(k^2); allowing for O(k)-bit integer
arithmetic gives a conservative polynomial bit bound. Worst-case
rejection count is unbounded, with almost-sure termination. The
claimed exact law assumes unbiased supplied random bits.

This sampler concerns the full-domain limiting law. It does not sample
canonical phases or compute their probabilities. Its correctness uses
the exact kernel and telescoping identity, not a statistical fit.

## 6. Implementation and scope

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

Seven tests compare the formulas with independent forward sweeps, verify
ballot completions, check normal-form identities and stationarity, and
cover invalid inputs and resource caps. The
[independent audit](terminal_window_audit.py) reconstructs all suffixes
from right-to-left ballot inequalities, checks them using full inverse
states and separate forward gates, and compares every word against
complete physical domains through width eleven. The
[saved results](results/terminal-window-counts.json) report every
construction and reference cost separately. Exact rational kernel
products verify the sampler law on every suffix through length six;
seeded sampling controls are implementation checks, not estimates of
accuracy.

Across horizons 1--10, the polynomial correction simplified further:
P_w=-1 for the all-zero word and P_w=0 otherwise. This began as a finite
observation and is now proved at every horizon by the subsequent
Boltzmann-law theorem. Its incremental compiler avoids repeating full
cones, but still enumerates suffix frontiers in the worst case. A closed
evolution avoiding that enumeration and a transfer to canonical
counting remain separate unresolved problems.

    python -m unittest test_terminal_window_counts -v
    python terminal_window_audit.py
