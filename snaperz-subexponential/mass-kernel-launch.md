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

There is an [unconditional strict bound](#few-launches-with-large-slack-and-long-waits)
for the subfamily having at most a sufficiently small linear
number of launches with both large slack and long wait in the
recursive decomposition. Both thresholds can be arbitrary fixed
integers. The proof uses a random walk on launch slack.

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

## Few launches with large slack and long waits

Apply the decomposition (1) recursively to both parts of each
row until every part has F=0. Fix nonnegative integers K,H.
Mark every split whose launch has slack d>K and wait h>H.
Write e(y) for the total number of marks.

**Theorem.** For some epsilon>0 and beta<4 depending on K,H,
the number of width-n stopped basin rows y with
e(y)<=epsilon n is O(beta^n). The marks that do occur can have
arbitrarily large slack and wait. There is no bound required on
the initial depth profile. For example all 2^(n-1) binary-gap
rows have no splits.

The statistic can be read directly from one list of first
contact times t_i. Each cut i with t_i>0 gives one split.
Let j be the nearest cut to its left with t_j>t_i, taking
j=0 if absent. Its launch has

    h=t_i,    d=(i-j) - (y_(i+1)-y_(j+1)).

Indeed the first times are inherited unchanged by the two
recursive parts. Splitting at the rightmost largest time gives
left boundary j at the split for i, since equal times to its left
remain in its part. A decreasing stack computes all j in linear
time given these times.

### A random walk on slack

At any incoming slack d take the following upper bound on the
child choices in (4). Sum over every nonempty basin suffix v,
write r for its width and allow every k with 0<=k<d+D(v).
Give this transition weight

    4^(-r) 2^(k-d).

Equivalently draw v with probability 4^(-r) 2^D(v), draw an
independent positive integer L with probability 2^(-L), and
put X=d+D(v)-L. These are probability laws by (3). Keeping
only X>=0 gives exactly the displayed weights. Moreover

    E[X-d] = 2 Q'(2) - 2 <= 0.

Restrict the incoming and outgoing slacks to 0 through K and put

    f(x) = (K+3)² - max(K-x,0)²,    eta = 1/(8(K+3)²).

Then

    E[ f(X) 1_(0<=X<=K) ] <= (1-eta) f(d).                  (5)

In fact f is concave and nondecreasing. Its tangent at d bounds
it above, saving exactly one at d-1. The event r=1 and L=1 has
probability 1/8 and gives X=d-1. Thus E f(X)<=f(d)-1/8.
Discarding X>K decreases the expectation. Conditional on X<0
the overshoot -X has the law of L by the geometric tail, hence
E[f(X) | X<0]=2K+3 is also positive. This proves (5).

### Allowing arbitrarily large slacks

Fix z=3/2. For d<=K put a(d)=2^d f(d) and g(d)=1. For d>K
put a(d)=C z^d and g(d)=rho, where

    C = 2 sum_(0<=d<=K) a(d),    rho = eta/(4C).

Thus z^d <= a(d) <= C z^d for all d. The full transfer satisfies

    sum_v 4^(-r) sum_(0<=k<d+D(v)) g(k) a(k)
        <= (1-eta/2) a(d)                                   (6)

for every d. For k<=K and d<=K this is (5) with the stronger
factor 1-eta. For k<=K and d>K the sum is at most PC/2,
at most half of a(d). The part k>K costs at most

    rho C z^d Q(z)/(z-1) <= (eta/2) a(d).

No exponential moment of the degree beyond z=2 is needed.

### Applying the transfer at finite waits

For each row y give it weight w(y)=rho^e(y). Use two series
in the width variable t, both summed over all basin rows.

    R(t) = sum_y t^n w(y) z^delta(y),
    U(t) = sum_y t^n w(y) sum_(launches from y) g(k) a(k).

Here k is the slack of the prospective launch. Its g(k) is
included in U for all waits. We use U to account for a split
only at waits greater than H, when this factor correctly
charges a mark. At t_0=1/4 both series converge by (2),
since the inner sum is at most C z^delta(y)/(z-1).

For any fixed bound on F(y) both series restricted to such rows
converge at some t>t_0. Indeed the unweighted count has strict
growth by the finite gap bound. Apply Hölder's inequality to
that count and P_n(z') with z<z'<2, giving the latter exponent
log(z)/log(z'). Its growth is at most 4 by (2).

Write R_(>N), U_(>N) for tails beyond width N. Take a cutoff
J for suffix width and then N>J for prefix width. In both
tails separate out

* all rows with F<=max(H,4^J),
* all remaining rows whose launch prefix has width at most N.

These contributions B_N(t) in R and A_N(t) in U converge past
t_0, since in the second case the wait is at most 4^N. For fixed
J both values at t_0 tend to zero as N grows.

For every remaining row y made from a launch (x,q) of slack
d and a suffix v, we have w(y)=w(x)g(d)w(v). Its contribution
to R_(>N) is accounted for by U_(>N) R since delta(y)=d+delta(v)
and a(d)>=z^d. For U_(>N), consider the two suffix sizes.

* At r<=J the wait covers a suffix period, so (4) and (6)
  give a factor at most 1-eta/2 at t_0, even dropping w(v).
  For t>=t_0 the factor is at most
  gamma(t)=(4t)^J (1-eta/2).
* At r>J retain w(v). Whatever the wait, each outgoing
  k<delta(y)=d+delta(v). Thus the sum of g(k)a(k) is at most
  L a(d) z^delta(v), with L=C/(z-1).

Consequently, as upper bounds for partial sums,

    R_(>N) <= B_N + U_(>N) R,
    U_(>N) <= A_N + U_(>N) (gamma + L R_(>J)).               (7)

When the left side is taken through any width, the series
factors on the right may all stop one width earlier, because
both parts of each split are nonempty.

Choose J large and b>0 small enough that

    gamma(t_0) + L (R_(>J)(t_0)+b) < 1.

Choose u>0 with u(R(t_0)+b)<b. For sufficiently large N the
right sides of (7) are strictly below b and u respectively
at t_0 when each occurrence of U_(>N) is replaced by u and
the tail R_(>N) inside R and R_(>J) by b. These strict inequalities
continue at some t>t_0, since the remaining parts of R are finite
polynomials and A_N,B_N converge beyond t_0. Induction on the
truncation now proves convergence there.

Each row counted in the theorem contributes at least
t^n rho^(epsilon n) to R(t). Taking epsilon small enough
that beta=t^(-1) rho^(-epsilon)<4 proves the strict bound.
The proof gives no epsilon uniform in H and does not establish
the mark bound on the packed orbits.

## Checks

The [implementation](mass_kernel_launch.py) constructs the basin
by the append theorem and reads first contact times on each cycle.
The [tests](mass_kernel_launch_test.py) check membership independently
through width eight, (1) as a bijection through width ten, and
the slack formulas on the same launches. They also check the
transfer bound (6) on suffixes through width ten for K through eight.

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
