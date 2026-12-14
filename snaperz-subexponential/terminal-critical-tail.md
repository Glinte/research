# A stretched exponential tail at the critical gap law

Start with independent geometric gaps of probabilities \(2^{-j-1}\),
at a closed left edge. Let \(N_h\) be the index of the first gap
remaining at least two at times zero through h. This is the
[finite contact stopping law](mass-kernel-launch.md#geometric-gaps-and-renewal).
There are absolute \(c,C>0\) such that with
\(B_h=\exp(C\sqrt{\log(h+2)})\),

\[
 \Pr(N_h\ge k+1)\ \le\ C\exp(-c k^{1/3}/B_h),                 \tag{1}
\]
\[
 \mathbb E\exp\!\left(\frac{c N_h}{(h+1)^{2/3}B_h}\right)
       \ \le\ C B_h.                                         \tag{2}
\]

Thus (1) saves \(\exp(-k^{1/3-o(1)})\) for any polynomial h.
The second bound gives a true exponential tail at each horizon,
even for \(k\gg h\). It implies the spectral bound

\[
       \rho(N_h(2)) \le
          4\exp(-c(h+1)^{-2/3}/B_h)                           \tag{3}
\]

where \(N_h(2)\) denotes the [rank transfer matrix](terminal-rank-transfer.md#counting-activated-neighborhoods-at-arbitrary-excess).
These finite-time estimates allow an infinite mean in the
permanent stopping law.

The strict growth questions at weights one and two are
equivalent. Write \(\gamma(z)=\sup_h\rho(N_h(z))\).
If \(\gamma(1)<4\), split the k-gap counts at slack
\(\delta=\eta k\) for small positive \(\eta\). At weight
two the smaller slacks cost at most \(2^{\eta k}\) times
their unweighted count. The larger slacks cost at most
\(4^k e^{-c_\eta k}\) by geometric deviations on the k
initial gaps. Taking growth rates at each fixed h gives
\(\gamma(2)\le\max(2^\eta\gamma(1),4e^{-c_\eta})<4\).
The converse is monotonicity.

## Activated prefixes with excess

Take every word x of mass r on m sites in which all sites become
positive in ordinary time zero through h with both ends closed.
Here \(m\le r\) by the first-deficit test. Use weight \(2^{-m-r}\).
Let \(u_{r,h}\) be the sum over all m and x, including empty.
Then

\[
             \Pr(N_h\ge k+1)=\sum_{r=0}^k 2^{r-k}u_{r,h}.
\]

Indeed by (4) of the [transfer proof](terminal-rank-transfer.md#counting-activated-neighborhoods-at-arbitrary-excess),
the left side is the weight of all covered rows with k gaps.
The activated prefix x occurs before the last occupied site,
which carries \(1+k-r\) particles. Its gap probability is
\(2^{-m-k}\). It suffices to prove (1) for \(u_{r,h}\)
in place of the probability and r in place of k, by splitting
the sum at \(k/2\).

Use zero-based sites. For \(0\le i\le m\) let
\(H_i=\sum_{j<i}(x_j-1)\) on each observed row, and let \(d_i\)
be its minimum over the whole interval. Then

\[
       0=d_0\le d_1\le\cdots\le d_m=r-m,\qquad
       H_i=d_i,\ i<m\quad\Longrightarrow\quad x_i>0.          \tag{4}
\]

For the implication consider a maximal run of times when
site i is zero. Its incoming cut has constant surplus inside
that run. If it has just become zero the preceding gate
absorbed a positive pile, so the prior surplus was smaller.
If it is about to become positive the preceding gate will
send one unit, again giving a smaller surplus. At least one
of these events occurs by coverage. The implication gives
monotonicity since \(H_{i+1}=H_i+x_i-1\).

## Counting a short crossing

Call equality in (4) a visit. Fix large r and
\(L=\lceil r^{2/3}\rceil\). For any small fixed
\(\delta>0\), words with \(r-m>\delta L\) together weigh
at most \(C\exp(-c r^{1/3})\). For a specified m the weight
is bounded by the probability that m independent geometric
variables sum to at least r. Apply the exponential bound
with parameter a small constant times \(L/r\), using the
quadratic bound for the centered log moment generating
function near zero. Sum over m.

At \(r-m\le\delta L\), words having at least L visits on
the **final** row have weight at most \(C\exp(-c L)\) for
sufficiently small \(\delta\). Indeed A is a permutation
at each mass and width. Read the final row from the right
as in the [weak record argument](rank-release-speed.md#many-disjoint-starts).
Every visit is a weak record minimum, since every later cut
has surplus at least this large. In reverse order each
unread site gives increment \(1-x_j\). After guessing a
first visit of height at most \(\delta L\), each weak record
has probability \(1/4\) of an immediate strict drop by
at least one on the next unread site. The trials use fresh
geometric variables. All surpluses are nonnegative by (4),
so at most \(\delta L\) drops are possible. Binomial
domination gives the claim, discarding the last cut if
needed and absorbing polynomial factors.

Otherwise there is a consecutive interval of at least
\(l+2\) sites with constant level and no final visits,
where \(l=\lfloor r^{1/3}/10\rfloor\). Indeed at most
\(L\) sites are excluded, with at most \(\delta L\)
level changes. Starting at a visit to the rightmost site j,
follow the [ordinary marker](rank-release-speed.md#heights-and-the-marker)
to the left until it has moved l times. This must occur by
time h. The marker always stays at a visit until leaving
the level. The rule only uses the two adjacent heights to
bound the effective pile, so it remains valid at excess mass.

Record the suffix from j at the start of this crossing, the
prefix strictly before \(j-l\) at its end, the times and
positions, and the marker's moves and stays. In reverse, each
move appends one and inverse sweeps the prefix. Each stay
inverse sweeps a prefix ending in zero. The first reversed
step is a move. Thus these data recover the input using
invertibility, and the [uniform growth bound (5)](rank-release-renewal.md#multiplying-the-savings)
gives at most

\[
                 C4^l\exp(-c l/B_h)
\]

records for the supplied prefix. This use requires l at
least \(\exp(C_0\sqrt{\log(h+2)})\), for a fixed \(C_0\).
In particular it holds if \(\log(h+2)\le c_0\log^2 r\)
for a sufficiently small \(c_0\).

The two recorded words together have \(m-l\) sites and
\(r-l\) particles, since both cuts realize the same excess.
There are at most \(2^{m+r-2l}\) choices at fixed lengths
by their geometric probabilities. Hence charging their
weight cancels \(4^l\) exactly. This is why the argument
uses the original width m of the activated prefix. With
the above restriction on h the polynomial factors in
\(r,h+1\) are absorbed by the saving after reducing \(c_0\).
Above that range increase C in \(B_h\) and use
\(u_{r,h}\le1\) from its gap probability. This proves (1).

## From a stretched tail to an exponential moment

Write \(F(s)=\sum_{k\ge0}\Pr(N_h\ge k+1)s^k\). Then
\(D=1/F\) is a polynomial of degree at most \(h+1\) by
(3) of the [rank transfer](terminal-rank-transfer.md#counting-activated-neighborhoods-at-arbitrary-excess),
with length variable \(s/4\). Moreover
\(|[s^k]D|\le[s^k]F\) since the nonnegative matrix gives
nonnegative coefficients of \(\log F\).

Temporarily use the value of \(B_h\) in (1). We have
\(F(1)\le C B_h^3\). Take
\(\epsilon=c_1(h+1)^{-2/3}/B_h\). For \(k\le h+1\),
\(\epsilon k\le c_1 k^{1/3}/B_h\).
Throughout \(1\le s\le e^\epsilon\) we get

\[
 |D(s)-D(1)|\le C\epsilon\sum_{k=1}^{h+1}
                       k e^{-c k^{1/3}/(2B_h)}
             \le C'\epsilon B_h^6 .
\]

Choose \(c_1\) small. The bound is below \(D(1)/2\) for
large h by subpolynomial growth, and one can shrink \(c_1\)
for the remaining horizons. The first positive zero gives
the radius of F, so \(F(e^\epsilon)\le2F(1)\).
Use \(\mathbb E s^{N_h}=1+(s-1)F(s)\) and enlarge C in
\(B_h\) to obtain (2) and (3).

The [tests](test_terminal_rank_transfer.py) check (4) and
reverse marker records on six-tick trajectories through mass
eight, and the excess coefficients at horizons zero through six.
