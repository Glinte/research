# First covers on the whole stopped basin

Let S_n be the number of width-n [stopped basin](peak-gap-stopped.md)
rows. A launch is a row of smaller width and the position of a new
particle that waits for the entire smaller row to interact. Write W_n
for their number at smaller width n. We give an exact decomposition
of S_n by launches and a sufficient condition for strictly smaller
exponential growth than all Catalan rows.

    P = sum_(r>=1) S_r / 4^r < 1.

    If limsup W_n / S_n < 1/P then limsup S_n^(1/n) < 4.

In particular W_n <= S_n eventually would suffice. This remains
open. The growth conclusion would apply to all ordinary
[first cover endpoints](mass-kernel-rank.md) and would imply the
[renewal result](peak-gap-renewal.md) near the critical geometric law.
It would still permit exponential work for packed counting.

## Rightmost last cut

Use ordinary particle positions x with ranks starting at one and
sites at zero. A contact across cut i means x_(i+1)-x_i <= 1.
Let F(x) be the smallest f>=0 such that every cut has a contact in

    x, A x, ..., A^f x.

We include the starting row. The stopped basin consists precisely
of rows with finite F. Indeed a cut that stays free forever has
a fixed right head q and a permanently empty site q-1. Conversely
any permanently empty interior site isolates positive masses on
both sides and gives a free cut forever.

For x in this basin let b(x) be its last site and B(x) the maximum
last site on its ordinary cycle. Set

    M(x) = max b(A^t x)    over 0 <= t <= max(F(x)-1,0).

A launch of width c is a pair (x,q) with x in this basin at width c
and M(x)+2 <= q <= B(x)+1. Its slack is d=c-q, always nonnegative.
Thus the launch counts are

    W_c(d) = # launches at slack d,
    W_c = sum_d W_c(d) = sum_x (B(x)-M(x)).

The wait h(x,q) is the first positive time b(A^h x)=q-1.
The launch bounds imply h>=F(x), since b changes by at most one.

Write S_r(<h) for the number of rows with F<h at width r. Then

    S_n = 2^(n-1) + sum_(c=1..n-1) sum_(launches (x,q) at c)
                           S_(n-c)(<h(x,q)).                   (1)

The first term counts rows with F=0 by their independent binary
gaps. On any other row take c to be the **rightmost** cut whose
first contact is at F. Write x for the first c particles, q for
the initial position of particle c+1, and v for the remaining
n-c particles including that one, translated to start at zero.

Until that contact the two parts evolve independently, with the
right head fixed. The left still evolves autonomously on the
contact tick. Its last position first reaches q-1 then, and the
right head moves left to meet it. Thus the left has covered by
that time and the right has covered strictly earlier. Both parts
are Catalan. For v this follows from coverage by the
[maximum inequalities](mass-kernel-rank.md#two-simultaneous-maxima).
So (x,q) is a launch, its wait is F, and v has F(v)<h(x,q).

Conversely concatenate x and q+v for any term. The row is Catalan
since q<=c. The same independent evolution proves that the
rightmost last cut is c and the cover ends at the specified wait.
All the individual first contact times inside x and v are retained.
This proves (1), including simultaneous final contacts.

## The strict growth criterion

For fixed h the coefficients S_r(<h) have growth strictly below 4.
Each initial gap is at most 2h-1 since it must reach one or zero
in at most h-1 ticks. The gaps have total at most r-1. Evaluating
their generating series at 1/2 gives

    S_r(<h) <= [4 (1-4^(-h))]^(r-1).

In (1) any bounded set of prefix widths therefore contributes
strictly smaller growth. Also P<1 by comparison with the Catalan
series at 1/4. The comparison is strict already at width five,
where the basin has 39 of 42 rows.

Choose a with W_c <= a S_c for all sufficiently large c and aP<1.
Use a sufficiently large cutoff N and write

    A(t) = sum_(n<=N) S_n t^n,     Y(t) = sum_(n>N) S_n t^n,

where all sums start at positive widths. Within Y write L(t)
for the part of (1) from trivial covers or c<=N. This series
converges at some t>1/4 by the bounded-width argument. The
remaining terms are bounded coefficientwise by aY(A+Y).

Choose b>0 with a(P+b)<1. Take N large enough that
L(1/4) <= Y(1/4) < b(1-a(P+b)). Now choose t>1/4 so close to
1/4 that

    L(t) + a b (A(t)+b) < b.

All partial sums of Y(t) are bounded by b, by induction since
both factors of each product have positive width. This proves
the criterion.

## Slack and degree

Write delta(x)=n-1-b(x) and D(x)=n-1-B(x) for current and permanent
trailing zeros. Define

    P_n(z) = sum_x z^delta(x),    Q_n(z) = sum_x z^D(x),
    P(z) = sum_(n>=1) P_n(z)/4^n, Q(z) = sum_(n>=1) Q_n(z)/4^n.

Here P=P(1). The [append theorem](peak-gap-tree.md) gives

    (z-1) P_(n+1)(z) = z² P_n(z) - Q_n(z),
    Q(z) = (2-z)² P(z) + z-1.                               (2)

Indeed the current slack of an extension ranges exactly from D(x)
through delta(x)+1. The second identity follows by summing the
first, using P_1=1. These identities hold coefficientwise in z.
The same calculation on all Catalan rows, allowing every legal
extension, replaces D by zero and Q(z) by 1. Hence the unrestricted
series is 1/(2-z), which proves convergence of P(z) for 0<=z<2.
There Q(z) lies between z-1 and 1, so by positivity

    Q(2)=1,      Q'(2) <= 1.                                 (3)

For the derivative take the limit of (Q(2)-Q(z))/(2-z).

In (1) put r=n-c and d=c-q. The new row y has
delta(y)=d+delta(v). When the wait covers a whole ordinary
suffix period, M(y)=q+B(v). The possible slacks k of further
launches from this row are then exactly

    D(y) <= k < d+D(v).                                     (4)

The formula uses every suffix of width r when h>=4^r. It does
not require the two independent orbits to have the same period.

## Checks

The [implementation](mass_kernel_launch.py) constructs the basin
by the append theorem and reads first contact times on each cycle.
The [tests](mass_kernel_launch_test.py) check membership independently
through width eight, (1) as a bijection through width ten, and
the slack formulas on the same launches.

| n | S_n | W_n |
|---:|---:|---:|
| 7 | 345 | 308 |
| 8 | 1052 | 934 |
| 9 | 3265 | 2855 |
| 10 | 10264 | 9162 |
| 11 | 32984 | 29320 |
| 12 | 107287 | 94744 |

    from mass_kernel_launch import census, tables
    for n, rows in enumerate(tables(12), 1):
        counts, _ = census(rows)
        print(n, len(rows), sum(counts.values()))
