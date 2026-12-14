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

## A polynomial reciprocal at every horizon

The same decomposition gives a product over launch times and
an exact finite recurrence. Keep all rows with F<=h for an
integer h>=0. Define two-variable series

    A_h(t,z) = sum_(F(x)<=h) t^n z^delta(x),
    L_h(t,z) = sum_(launches of wait h) t^c z^d     for h>=1.

Then

    A_0(t,z) = t / (1-(1+z)t),
    A_h(t,z) = A_(h-1)(t,z) (1+L_h(t,z)).                   (8)

Indeed the terms with F=h in (1) use exactly those launches with
wait h and suffixes counted by A_(h-1). The slacks add. Recurse
only on the suffix to write a row as a strictly decreasing list
of independently chosen launch times with their launches, followed
by one binary-gap row. The infinite product gives the entire basin
series since each width has only finitely many waits.

**Theorem.** For every h, the reciprocal t/A_h(t,z) is a polynomial
in t of degree at most h+1 with polynomial coefficients in z.
Thus enumerating through width h+2 gives the series at all widths.
This result also covers z=1, with no trailing-zero weight.

### Geometric gaps and renewal

Use independent initial gaps g_i between successive particles with

    Pr(g_i=j) = (1-b) b^j,     j>=0,     0<b<1.

In this argument b is a probability parameter. Put a=b(1-b).
Use a fixed first particle and call cut i free through h if its
gap is at least two on times 0 through h. Put a free boundary at
cut zero. Let u_i be the probability that cut i is free through h,
so u_0=1. These events are determined by finite prefixes. Indeed
the first contact at a cut depends only on the particles through
its right head. Until contact the head stays fixed and the lower
particles evolve autonomously.

A free cut leaves the entire right suffix independent, evolving
from its own first particle with fresh initial gaps. Consequently
the free cuts form a renewal process. If N is the first positive
one, the successive distances have its law. It has finite mean
since a gap of at least h+2 forces a free cut through h.
No free cut among the first n-1 means precisely F<=h on the
first n particles. Such a row is necessarily Catalan by coverage.
Its probability is

    (1-b)^(n-1) b^b(x) = a^(n-1) (1/b)^delta(x).

Let U(s)=sum_(i>=0) u_i s^i. By renewal U(s)=1/(1-E[s^N]).
Taking the generating series of Pr(N>=n) gives

    A_h(a s,1/b) / (a s)
       = (1-E[s^N]) / (1-s) = 1 / ((1-s) U(s)).              (9)

### Locality in reverse

The probabilities u_i are constant for i>=h+1. To see this,
read the same absence of contact under inverse sweeps. The
probabilities agree by stationarity. On any finite list of
independent geometric gaps each [rank gate](facilitated-sweep.md)
preserves the product law since it permutes pairs of fixed total.
For cut i use i+1 gaps, making the last particle fixed. This
extra boundary has no influence on the first contact in question,
and stationarity on this finite list suffices for time reversal.

While cut i is free its right head stays fixed also in reverse,
and the left part evolves by the inverse rank sweep. On each
inverse tick particle i updates before the lower ranks. Its
position through h inverse ticks therefore needs only the initial
positions from i-h through i, provided i-h>=1. At equality the
first particle is needed only at time zero. By translation,
including the right head requires just gaps i-h through i.
Thus u_i is constant from h+1 onward.

It follows that (1-s) U(s) is polynomial through degree h+1.
By (9) every higher coefficient of t/A_h(t,z) vanishes for
z=1/b. Each coefficient is itself polynomial in z, so it
vanishes identically.

### Probabilities of individual launches

Write p_h for that constant u_i. Evaluating (9) at s=1 by a
limit and using (8) gives

    p_h = a / A_h(a,1/b),
    p_0 = b²,      p_(h-1) - p_h = p_h L_h(a,1/b).            (10)

More precisely, for a specified launch (x,q) of width c, slack
d and wait h, its probability at a cut i>=c+h+1 is

    p_h a^c b^(-d).

Here it sits immediately after the nearest earlier cut j free
through h, so i=j+c. Indeed this needs the free event at j and
one specific list of c fresh gaps summing to q. These conditions
are sufficient since every intervening cut has a contact by h.
Conversely every first contact at h gives such a launch by using
its nearest earlier free cut as left boundary. This is the same
slack test as for the marked nodes. The sum over all launches of
wait h exhausts the limiting probability in (10), so there is no
missing mass from unbounded c.

The probability of first contact at any finite h>H with slack
d>K is consequently

    sum_(h>H) p_h sum_(launches at h, d>K) a^c b^(-d)

on the stationary line of gaps. For the two-sided interpretation
each fixed horizon has a free cut to the left almost surely by
the large-gap test. At b=1/2 the factor a^c b^(-d) is 4^(-c) 2^d.
Taking h to infinity in (10) gives 1/(4P(2)), interpreted as zero
if the series diverges. This equals half the permanent empty-site
probability of the [critical geometric law](peak-gap-renewal.md)
by its one-sided series.

### Simultaneous meetings

There is a second factorization of L_h. Among suffixes v of
width r with F(v)<h put m=max b(A^t v) for 0<=t<h.
Use weight t^r z^(r-2-m), with t now the series variable,
for two possible events.

* In E_h count v if its terminal position reaches m+1 on
  the autonomous tick h.
* In V_h count v if the terminal reaches m+1 on tick h
  with a forced pull of its head one site left. This moves all
  particles still tied at the head one site left, and sweeps
  the remaining particles autonomously.

Each event first reaches m+1 by a right move, so r-2-m>=0.
For the forced case this follows by the same rank bound on the
last tick, since the change to the head is a decrease.

    L_h = E_h + L_h V_h.

Indeed a launch whose prefix has F<h is precisely the first
event, with q=m+2. Otherwise its prefix has F=h. Apply (1)
inside that prefix to obtain an earlier launch of the same
wait h and a suffix v with F(v)<h. The outer launch needs the
suffix to attain a new maximum under the forced meeting on
that very tick. Its slack adds the term r-2-m. Conversely these
two conditions ensure every necessary contact and the new
maximum. This proves the identity.

## Checks

The [implementation](mass_kernel_launch.py) constructs the basin
by the append theorem and reads first contact times on each cycle.
The [tests](mass_kernel_launch_test.py) check membership independently
through width eight, (1) as a bijection through width ten, and
the slack formulas on the same launches. They also check the
transfer bound (6) on suffixes through width ten for K through eight.
The reciprocal tests compare (9) with finite gap enumeration through
h=4 at three geometric parameters and check higher coefficients
through width ten. The simultaneous meeting factorization is checked
through width nine.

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
