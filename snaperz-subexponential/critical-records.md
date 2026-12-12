# Zero time entropy at the critical geometric law

Let X be independent with P(X_i=j)=2^(-1-j), on the whole integer
line. Its mean is one. Let I be the radius-one inverse sweep. The
[stationary product theorem](bulk-stationary-law.md) gives I X the
same law. Here is a quantitative time entropy bound in **bits**, for
the actual occupancies, including unbounded values. Write H(b,N)
for the Shannon entropy of the rectangle of sites 1 through b at all
times from 0 through N.

**Theorem.** For N/b tending to infinity,

    H(b,N) = O( b + N (log log(N/b) / log(N/b))^2 ).         (1)

Thus the Kolmogorov-Sinai entropy of I is zero. Indeed every finite
window has entropy rate zero and the windows generate the configuration
sigma algebra. The [almost sure inverse](bulk-stationary-law.md) has
the same time entropy. This resolves the critical geometric case of
the [bulk entropy question](bulk-entropy.md). Critical density itself
allows [mixing laws of positive entropy](height-three-shift.md).

The proof only needs *temporary* separators. It gives no common period,
finite-component decomposition or recurrence rate. In particular
the independent product assumption is unavailable on the canonical
finite cycle.

## 1. A finite record keeps a cell empty

Choose heights h_i with h_0=0 initially and h_i-h_(i-1)=x_i-1.
Evolve by h'_i=h_i-f(x_i,x_(i+1)) with

    f(a,b)=a [b=0]-[a>0].

Then the occupancies evolve by I and

    h'_i >= min(h_(i-1),h_i),      h'_i=h_i if x_i=0.         (2)

Consequently, if h_i is strictly below the preceding T heights at
time zero, cell i remains zero through time T-1. The height to its
left stays strictly above h_i(0) through T-1 by (2), so the unit
downward slope bound and induction keep h_i at its initial value
through T. For x_i=0 also at time T one more preceding
height can be needed.

For two such records, the intermediate sites are autonomous under
the finite inverse sweep as long as both zeros continue. The flux
from the left zero is zero. The flux into the right zero is also
zero on any step keeping that cell empty. We will use a right record
with at least T+1 preceding heights. Then the intermediate sites
through time T are given by the finite inverse sweep, since on the
left we need only times through T-1.

## 2. A search from a window

Read the cells to the left in reverse order. Define

    Y_j = -h_(-j) = sum_(i=1-j)^0 (X_i-1),       Y_0=0.

Start at j=0. At each trial j is a weak ascending ladder epoch
of Y with level L=Y_j. Given j, set

    D = -min_(0<=i<=b) h_i,
    r = first i>b with h_i < -max(D,L),
    a = j+r.

Take an integer K>=1. Let l be the number of steps to the next
weak ascending epoch of Y, the first return to level >= L. If

    l > K a,                                                 (3)

stop with a certificate of duration T=K a. Otherwise set j to
j+l and continue. The right search extends its old result whenever
the requested level changes, without reexamining an unused cell.
Stop unsuccessfully if the current width a exceeds a supplied cap M.

Indeed (3) makes -j a record over T preceding cells. Since j is a
ladder epoch, h_i>=-L between -j and zero. By the definition of r
the height h_r is strictly below every height from -j-T through
r-1. Thus the right record covers T+a predecessors. The interval
strictly between the two cells has width a-1 and mass at most a-1
by h_(r-1)=-max(D,L)<=h_(-j). Its contents determine the observed
window through time T, by the last paragraph of section 1.

## 3. How often the search works

There are absolute constants c,C>0, independent also of b,K,M,
such that for M>=b,

    P(no certificate with a<=M) <= C (b/M)^(c/sqrt(K)).      (4)

We give the random walk details. A first strict downward passage
one level below the start has length Z with

    P(Z=t) = Catalan(t-1) / (2 * 4^(t-1)),
    P(Z>t) = u_t = binom(2t,t) / 4^t.                       (5)

The first formula counts Catalan words followed by a zero. The
second follows by subtraction since u_(t-1)-u_t gives the first
formula and u_t tends to zero. The left gap l has this same law.
Indeed l>t requires all t partial sums strictly negative. Reversing
the t increments gives a strict descending record at t. Such times
form the renewal process with gaps Z, so the record probabilities
including time zero have generating function

    1/(1-E z^Z) = 1/sqrt(1-z),

with coefficients u_t. Hence at every trial, conditional on what
has been read before testing its fresh left gap, (3) has probability
at least c_0/sqrt(K a) by the central binomial bounds. The overshoot
to the next level has the original geometric law, by memorylessness
on the final jump. The unused right increments are independent.

Write a' for the next width if we keep searching even on a success.
Its increase is the left gap plus the right search extension. The
extension needs at most the overshoot number of independent copies
of Z. For d copies the probability their sum exceeds t is at most
C d/sqrt(t), by truncating at t, using (5) and Markov's inequality.
It follows, uniformly given the present search history, that

    P(a'-a > t) <= C/sqrt(t)       for t>0.

The initial width a_0 has P(a_0>t)<=C sqrt(b/t). Indeed the first
right search after b needs h_b+D+1 independent downward passages.
Its expected number of passages is O(sqrt(b)) by the maximal
inequality for a mean-zero walk of variance two. For instance,
stop at first displacement of magnitude s or at b, use the
second moment bound 2b to get probability at most 2b/s², and
integrate. This proves the claimed initial tail, increasing C
for t<=2b.

For 0<u<=1/4 the conditional estimate gives

    E[(a'/a)^u - 1]
       <= C u / sqrt(a) * integral_0^infty (1+s)^(u-1) s^(-1/2) ds
       <= C' u / sqrt(a).

Similarly E[a_0^u]<=C b^u. Choose u=c/sqrt(K) with c small enough
that C' u <= c_0/sqrt(K). Subtracting the probability of (3)
shows that the expected next value of a^u, **set to zero on a
success**, is at most its present value. Freeze at a>M. The
width increases by at least one, so after M+1 trials the only
nonzero contributions are failures worth at least M^u. Their
total expectation is at most C b^u, proving (4).

## 4. A code for the rectangle

Initially send the b cells in unary using x+1 bits each. Then cover
successive steps of the rectangle from the current row. When at
least KM steps remain, try the search above. On success send a
flag, a and j in unary and the a-1 interior cells in unary. The
receiver computes all T=K a steps. The message costs at most C a
bits. On failure, or near the end, send the other flag and the
two current outside neighbors in unary. This covers one step by
the local rule. The code is uniquely parseable with b,N,K,M given.

All successful segments together cost O(N/K) bits deterministically.
We can charge a failure at a chosen start by summing the same
failure cost over **all** N potential starts. At a fixed time the
configuration is again independent geometric. The single-step
message has bounded second moment, so Cauchy-Schwarz and (4)
bound the total expected charge by C N (b/M)^(c/(2 sqrt(K))).
The last KM steps cost at most O(KM) in expectation by the same
unconditional sum. Hence

    H(b,N) <= C ( b + N/K + N (b/M)^(c/(2 sqrt(K))) + K M ).

Take M=floor(sqrt(b N)). For R=N/b sufficiently large take K the
integer part of (c_1 log R / log log R)^2 with a sufficiently
small absolute c_1>0. The last two terms are O(N/K), proving (1).

The [certificate search](critical_records.py) reads only a bounded
input interval for a supplied cap. Run
`python -m unittest test_critical_records test_bulk_stationary`.
The tests check (5), compare the search with the direct record
criterion, and compare decoded histories through the **last** step
with independent radius-one cones. The entropy estimate uses the
probability argument above, without fitting a rate to the tests.
