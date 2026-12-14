# Extending a reverse erasure from the worst starting row

Start at **any** finite Catalan row v, including empty. A growth
replaces v by \(I(v\Vert1)\). A wait replaces v by \(Iv\) and
is legal just when v is empty or ends in zero. These are the
[reversed deletion steps](rank-release-renewal.md#reversing-the-eroder).
Let \(N_m(v)\) count finite schedules with m growths, beginning
with growth. Count one empty schedule for \(m=0\). There is no
time limit. After a growth only finitely many waits are possible,
since the enlarged row returns to its starting terminal one.

Put \(a_m=\min_v N_m(v)\). Write \(E_m=N_m(\varnothing)\) for
the [unrestricted erodible count](erasure-census.md), and
\(\beta\) for the [atom growth constant](terminal-atom-growth.md).

**Theorem.** A growth rate uniform over all starting rows exists,
with
\[
   \alpha=\lim_m a_m^{1/m}=\sup_{m\ge1}a_m^{1/m},
   \qquad 2.53615<\alpha\le\beta\le
                    \gamma=\limsup_m E_m^{1/m}\le4.
\]
There are finite lower bounds converging to \(\alpha\), and a
measure criterion for upper bounds. The rate is unchanged if one
takes the supremum of the uniform rates with fixed bounds on the
number of waits per growth. No equality of the three rates is
assumed.

The first minima at \(m=0,\dots,5\) are
\(1,1,2,3,9,16\). Empty gives \(1,1,2,5,11,29\). In particular
the empty row is **not** a worst case. The minimum at three
growths is attained by \((3,0,0)\), and those at four and five
by \((1,3,0,0)\).

Splitting before the \((j+1)\)-st growth gives
\(a_{j+k}\ge a_j a_k\) and \(E_{j+k}\ge E_j a_k\). This proves
existence of the limit by supermultiplicativity. To get at
least A schedules of m growths from a given v, it suffices to
look through **A−1 total waits** whenever that many schedules
exist. Indeed if a longer schedule occurs, truncate it just
after each of its first A−1 waits and finish with growths alone.
These give distinct schedules, and there is also the all-growth
choice. Thus for each m one may achieve \(a_m\) uniformly with
a fixed bound on the number of waits, then repeat independent
choices of such m-growth blocks. This proves the assertion
about bounded waits. Applied to the empty initial row, the
[near-linear erasure theorem](erasure-traffic.md) gives
\(\alpha\le\beta\). The measure argument below also proves this
inequality directly.

## A finite determination of every minimum

Use as state w the infinite deletion record of the
[reflected row](reverse-erasure.md) \(E(v)\). Write S for shift
and P for the [insertion of a singleton](deletion-code-counting.md).
Growth sends w to \(P w\). A wait is legal at initial bit zero
and sends w to \(S w\). This follows by the reflection identities
and the fact that a sweep ending in zero agrees with the eroder.
Insertion is causal. In particular m growths with at most h
waits in total can be counted from just h incoming bits.

Let X be the closure of the finite-row records in infinite binary
words. Every prefix in X is realized by a finite row of width at
most the length of the prefix, by the
[record theorem](mass-kernel-carrier.md). Both legal operations
remain in X. With \(A=E_m\), the waiting bound proves
\[
  a_m=\min_{w\in X}N_m(w)
      =\min_{w\in X}\#\{\text{schedules from w with at most A−1 waits}\}.
\]
Here and below \(N_m(w)\) uses w directly as the starting record.
For the second minimum one can use just the finite set of
prefixes. In particular a finite row of width at most \(E_m-1\)
attains the original minimum when \(a_m<E_m\). If a candidate
for that smaller value had any further schedules outside the
cutoff, truncation would already give \(E_m\) choices. This
algorithm is expensive but requires no bound on the input rows.

## A rate from finite windows

Fix \(h\ge1\). Take all feasible h-bit words, and give them
positive weights f. Define
\[
  J(w)= f(w) + [w_0=0]\min_{b:\,(Sw)b\ {\rm feasible}}J((Sw)b),
  \qquad K_h f(w)=J(Pw).
\]
Here S removes the first letter. The recurrence terminates in
descending lexicographic order, omitting the self-loop at
\(0^h\). At that word the other extension exists, and the loop
cannot minimize since \(f>0\).

For every actual infinite continuation, J is at most the sum of f
over all positions up to and including the first one, evaluated
on the moving window. At an infinite zero string the actual
sum is infinite. Thus \(K_h\) underestimates the sum of f on
the possible states after one growth and its legal waits. It
allows the unseen bit to be chosen anew after each operation,
even differently on different branches. By induction
\[
  c_m(w,h)\le (K_h^m {\bf1})(w)\le N_m(\widetilde w)
\]
for every completion \(\widetilde w\). Here \(c_m(w,h)\) counts
the schedules with at most h waits in total. For the first
inequality, follow any minimizing choices. Through h cumulative
waits the bits used in every legality test are already fixed by
w, by causality. Every schedule in the truncated count is thus
included.

Consequently
\[
  \alpha=\sup_{h,m\ge1}\left(\min_w (K_h^m{\bf1})(w)\right)^{1/m}.
\]
Indeed h at least \(E_m\) recovers the exact minimum at m.
For a faster lower test, \(K_h f\ge b f\) entrywise implies
\(a_m\ge b^m\min f/\max f\) for all m, by monotonicity and
homogeneity. The [implementation](erasure_uniform.py) uses
\(f=K_h^{99}{\bf1}\) at \(h=20\). On 142,322 words the smallest
ratio is exactly

    223729168490225480905445554894236076525
    / 91437310499848897431604996658668992576

which exceeds 2.4468. Reproduce with
`python3 erasure_uniform.py 20 99`.

### A larger certificate

The [integer counter](erasure_uniform.cpp) constructs just the
feasible words using \(Q_h(w)=4^h q(w,1/4)\). These nonnegative
integers sum to \(4^h\), and a word occurs just when its weight
is positive, since the total Catalan series is finite and
positive at \(1/4\). The [deletion recurrence](erasure-polynomials.md)
gives \(Q_{h+1}(1w)=Q_h(w)\) and
\[
        Q_{h+1}(0w)=4Q_h(w)-\sum_{P v=w}Q_h(v).
\]
This needs at most 62 bits for \(h+1\le31\). A
[shared driver](erasure_driver.h) computes the P images in sorted input order.

Start f at all ones. At each iteration replace f by \(K_h f\).
If its maximum reaches \(2^{53}\), replace each entry x by
\(\max(1,\lfloor x/1024\rfloor)\). Each J sum has at most
\(h+1\) terms, so 58 bits suffice. This rounding is only for
choosing f. The final minimum ratio uses exact cross-products
in 128 bits.

At \(h=31\), after 200 iterations, the 32,013,723 entries
range from 67,514,585,540,434 to 2,289,883,072,780,474 and
\[
   \min_w (K_{31} f)(w)/f(w)
   =\frac{98127866458513}{38691638522394}>2.53615.
\]
Reproduce the word count, reduced fraction and extrema with

    g++ -O3 -std=c++17 erasure_uniform.cpp -o /tmp/erasure_uniform
    /tmp/erasure_uniform 31 200

## An exact measure criterion

For a finite measure \(\nu\) on X write \(U\nu=S_*(\nu|_{[0]})\)
for shifting just the part starting with zero, and \(V\nu=P_*\nu\).
Then
\[
  \frac1\alpha=\max\{z\ge0:\ \text{some probability measure }
                       \nu\ \text{on X satisfies }\nu\ge U\nu+zV\nu\}.
\]
The inequality means domination on all measurable sets. For
\(1/\beta\) the [deletion law](erasure-law.md) supplies equality
and the additional identity \(\nu(1B)=z\nu(B)\).

Indeed set \(K=\sum_{j\ge0} U^j V\) on positive measures. It
sums over all possible growth-and-wait blocks. Iterating the
inequality gives \(\nu\ge zK\nu\), so for \(z>0\)
\[
                     1\ge z^m\int N_m(w)\,d\nu\ge z^m a_m.
\]
This proves one direction.

Conversely fix \(0<z<1/\alpha\). For each m choose a finite-row
record attaining \(a_m\). If it starts with one, take it as w
and put \(k=m\). If it starts with zero then \(P(0v)=1v\),
so its only first block has no waits. In that case take its
P-image as w and put \(k=m-1\). Either way \(N_k(w)=a_m\)
and \(U\delta_w=0\) for the point mass at w. Form the finite sum
\[
              \xi_m=\sum_{j=0}^{k-1} z^j K^j\delta_w .
\]
For \(m\ge2\) it has mass at least one. Since
\((1-U)K=V\) on these finite sums,
\[
  (1-U-zV)\xi_m=\delta_w-(1-U)z^kK^k\delta_w .
\]
The final error has total variation at most
\(2z^k a_m\to0\). Normalize \(\xi_m\) and take a subsequential
limit on all finite cylinders. The limit is a probability on X
and satisfies the inequality since both operators depend on
only finitely many input bits per cylinder. Taking another limit
as z increases proves attainment. At zero use a point mass on
a record starting with one.

This isolates one possible gap between rates. A measure
satisfying domination at a z strictly above \(1/\beta\) would
prove \(\alpha<\beta\). Showing domination always implies
existence of a law with the additional identity would give
\(\alpha=\beta\). Comparing with unrestricted erasure growth
is a separate step.

Run `python3 -m unittest test_erasure_uniform` for the
schedule counts against physical rows, both finite-window
inequalities, the first minima and a smaller rational rate check.
