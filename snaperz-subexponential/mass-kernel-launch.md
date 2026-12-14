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

There is also an exact [critical random walk](#a-critical-block-from-successive-launches)
for the width distribution. The width and the number of record
highs of first contact times have the same finite positive moments
of order at least one. An exponential tail for those records would
save a stretched exponential factor in the count of basin rows.

At every finite horizon h we prove an
[unconditional subpolynomial bound](#subpolynomial-moments-at-finite-horizons)
on all fixed moments of the critical width, of order
exp(O(sqrt(log(h+2)))). The same scale bounds the
[history entropy](#critical-geometric-occupancies)
of any fixed window in the critical geometric process.
Both estimates extend to a [stationary law on good pairs](#the-paired-sectors)
associated with the even packed dynamics.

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

## A critical block from successive launches

Take the geometric gaps above with b=1/2. For h>=0 let N_h be
the first cut still free through time h. Let N be their increasing
limit, the first permanently free cut. For a finite basin row y
of width n put

    D_h(y) = n-1-max_(0<=j<=h) b(A^j y),
    K(y)   = n-1-M(y).

Here b(y) again denotes the terminal position. The row up to
cut N_h has law

    pi_h(y) = 4^(-n) 2^D_h(y)    if F(y)<=h,
              0                  otherwise.

Indeed the first n-1 gaps must specify y and the next gap
must keep that cut free by exceeding the terminal advance by
at least two. The same calculation gives the limiting law
pi(y)=4^(-n) 2^D(y). This is a probability law by (3), so N
is finite almost surely. By (9) and (10)

    E N_h = 1/p_h,       E N = 4 P(2),

including the possibility of infinite mean.

At every finite h the mean of D_h under pi_h is two. The
sum of the first N_h gaps has mean E N_h, by independence
of the next gap from the decision to continue. Conditional on y,
that sum is n+1-D_h(y) plus a fresh geometric excess of mean
one, proving the claim.

### The exact walk

The following process samples pi. Take an initial row y of law
pi_0. At each step draw an independent positive integer L with
Pr(L=l)=2^(-l), and set d=K(y)-L.

* If d<D(y), stop and output y.
* Otherwise (y,n-d) is a launch. Let h be its wait. Draw v
  independently from pi_(h-1), append it translated by n-d,
  and continue from this larger row.

Indeed the probability of reaching y is exactly 4^(-n) 2^K(y).
For F=0 this is the initial law. Every other y has one parent
by (1). From a parent x and launch of slack d the geometric draw
costs a probability factor 2^(d-K(x)). The appended block has
weight 4^(-r) 2^D_(h-1)(v), and K(y)=d+D_(h-1)(v) even at
short waits. Multiplication proves the assertion. Stopping at
y then costs a factor 2^(D(y)-K(y)), giving exactly pi.
These probabilities sum to one, proving termination.

In particular the next candidate slack, before testing whether
to stop, is d+D_(h-1)(v)-L with conditional mean d. This gives
an exact finite-wait version of the walk used in (5), with an
additional stopping test at the actual degree of the new row.

### Record counts and width moments

Write T for the number of successful launches. In the output
row count cut i when its first contact time is positive and
at least all earlier cuts' first times. T counts **exactly**
these weak record highs. Indeed they are the successive splits
when proceeding only into the left part in (1), read backwards.
For each fixed launch its probability of being used is
4^(-c) 2^d by the reach and draw factors above. Consequently

    E T = sum_(h>=1) L_h(1/4,2),
    E N / 4 = product_(h>=1) (1+L_h(1/4,2)).                 (11)

The second identity follows from (8). Each L_h here is at most
one, since E_h and V_h in the simultaneous meeting formula
each sum half the pi_(h-1) weight on some event. Thus

    log(E N / 4) <= E T <= log(E N / 4) / log 2.

**Theorem.** For every real p>=1, E T^p is finite exactly when
E N^p is finite. More quantitatively, if for some s>=1

    (E T^p)^(1/p) = O(p^s)

as p tends to infinity, then

    (E N^p)^(1/p) = O(p^(s+1)),
    S_n <= 4^n exp(-Omega(n^(1/(s+1)))).

The case s=1 includes an exponential tail for T. No such tail
bound for T is established here.

**Proof.** Always T<N. For the other direction the first moment
is handled by (11), so suppose p>1 and E T^p is finite.
Write X_0 for the initial width and X_j for the width added on
successful launch j. Then N is the sum of these T+1 terms.
Immediately before each draw it is known that the draw will
occur, and its conditional law is one of the N_h laws.
These are stochastically dominated by N, by using the same
initial gaps for all horizons.

Let eta_H be the expected number of launches with wait greater
than H. It tends to zero since E T is finite. The other draws,
including X_0, are dominated by N_H, which has an exponential
tail for every fixed H.

Put Z=min(N,R) with a finite cap R. Telescope the pth powers of
the capped partial sums. If a is the previous capped sum and
u=min(X_j,R), the increase is bounded by

    (a+u)^p - a^p <= C_p (u^p + u a^(p-1)).

Take expectations conditionally before each draw, using a<=Z
after doing so. This gives

    E Z^p <= C_p ( E(T+1) E N_H^p + eta_H E Z^p
                     + E N E[(T+1) Z^(p-1)] ).

Choose H with C_p eta_H < 1/2. Hölder's inequality bounds the
last mixed expectation by ||T+1||_p (E Z^p)^((p-1)/p).
This bounds E Z^p independently of R, proving the claim.

For the quantitative assertion use integer p>=2, fix H with
eta_H<=1/4, and use the exact binomial expansion before
estimating each term. Write m_j=E N^j. Taking the cap to
infinity gives

    (3/4) m_p <= C^p p!
       + sum_(j=1..p-1) binom(p,j) m_j E[(T+1) N^(p-j)].

The first term uses the exponential tail of N_H. We prove
m_p<=A^p (p!)^g for a sufficiently large A, with g=s+1.
Suppose p is the first failing order. After division by m_p,
the j=1 term is at most

    p m_1 ||T+1||_p / m_p^(1/p) = O(1/A).

For j>=2 put k=p-j. The mixed expectation is at most

    ||T+1||_(k+1) m_(k+1)^(k/(k+1))
      <= O((k+1)^s) A^k (k!)^g,

by Hölder and the earlier orders, using (k+1)^k/k!<=exp(k+1).
Thus the sum of these terms divided by m_p is at most

    O(1) sum_(j=2..p-1) ((p-j+1) / binom(p,j))^s = O(1/p).

For this estimate separate j=2,p-2,p-1 and use binom(p,3)
as a lower bound at the other indices. Taking A large handles
all small p and makes the right side strictly below 3/4 for
any remaining first failure. This proves the moment bound.
Apply Markov's inequality at p a small constant times n^(1/g)
and use S_n/4^n <= Pr(N>=n) for the asserted counting bound.

## Subpolynomial moments at finite horizons

**Theorem.** There are absolute constants c,C>0 such that for
all h>=0 and n>=1,

    Pr(N_h >= n) <= C (h+1) exp(-c log² n).                  (12)

In particular for every fixed r>0,

    E N_h^r <= exp(O_r(sqrt(log(h+2)))).

Thus p_h >= exp(-O(sqrt(log(h+2)))) and
sum_(j=1..h) L_j(1/4,2) = O(sqrt(log(h+2))) by (8), (10) and
the bound L_j(1/4,2)<=1. These estimates allow the limiting
mean width to be infinite.

### Proof

It suffices to bound the probability at **exactly** n, since
we may split the exponent in half and sum one half absolutely.
Under pi_h a row y of width n has probability
4^(-n) 2^D_h(y). Put d=D_h(y).

First consider d>=sqrt(n) log n. The first n-1 independent
geometric gaps then have sum b(y)<=n-1-sqrt(n) log n. This
has probability exp(-Omega(log² n)). Indeed for one such gap
g the log of E exp(s(1-g)) is O(s²) near zero. Apply the
exponential bound at s a small positive constant times
log(n)/sqrt(n).

Otherwise use the n particles at times 0 through h. Every cut
has had a contact, and the rank maxima M_i increase by zero
or one. Exactly d increments are missing. Hence some run of
ones has length at least (n-1-d)/(d+1), at least n^(1/3)
for all sufficiently large n. Apply the
[reversible pebble argument](mass-kernel-rank.md#a-line-of-reversible-pebbles)
on this run. Only coverage, no minimality of h, is needed
to obtain k+1 simultaneous maxima at one time s in [0,h],
with k=Theta(log n). All selected ranks are in the same run,
allowing also its preceding rank if the first selection was
shifted back one.

Split that time-s row at the selected ranks into k+2 overlapping
Catalan pieces, translating each to start at zero. The terminal
slacks of these pieces add to the terminal slack at time s,
which is at least d. Each of the k interior pieces has terminal
slack **zero**, since both endpoints attain maxima on one run
of unit increases. Thus the weight 2^d is bounded by the
product of the two outer slack weights. At either outer
width m the sum of those weights over all Catalan pieces is
at most 4^(m-1), by the probabilities of the first m-1
geometric gaps.

At each interior width m we retain the full Catalan estimate
O(4^m / m^(3/2)). The widths sum to n+k+1.
As in the [simultaneous maxima count](mass-kernel-rank.md#counting-at-many-simultaneous-maxima),
one interior length at each scale j<k is at least 8^(k-j-1)
and the position choices cost at most

    poly(n) exp(O(k)) product_(j<k) 8^(k-j).

In the initially occupied case all k distances are at least
8^k and positions cost at most poly(n) (8^k)^(k+1).
Either way the product of the interior denominators beats the
position cost by exp(Omega(log² n)). Recording s costs a factor
h+1, since the rank permutation can be inverted to recover y.
This proves (12).

Finally split the rth moment at n=exp(A sqrt(log(h+2))).
For A sufficiently large the factor h+1 on the remaining
tail is absorbed by half the exponent in (12), proving the
moment estimate.

## Critical geometric occupancies

Take i.i.d. occupancies with Pr(X=j)=2^(-1-j) on the integer
line. Evolve by the [inverse sweep](bulk-stationary-law.md).
Call a site a separator if it stays zero at times 0 through h.
Write H(b,h) for the Shannon entropy in bits of the occupancies
of sites 1 through b at all those times.

**Theorem.** For an absolute C,

    H(b,h) <= C (b + exp(C sqrt(log(h+2)))).                 (13)

In addition, simply running the inverse sweep on sites 1-m
through b+m with closed boundaries gives the correct entire
rectangle except with probability at most

    C (h+1) exp(-c log² m),         m>=1,                    (14)

for absolute c,C>0, uniformly in b. These results concern the
product law. They improve the [critical entropy estimate](critical-records.md)
without requiring a positive probability of a permanent zero.

### The finite stopping words

Start at a fixed left boundary and stop at the first separator,
including it in the word. Whether a site stays zero is decided
by the prefix through that site. Indeed while zero its outgoing
flux vanishes in the inverse rule. On the full line the same
decision uses just the initial cells through that site, and runs
of h+1 initial zeros guarantee separators. Beyond a separator the
initial occupancies are fresh, and its right side evolves with a
closed left boundary through time h.

Write W,M for the width and mass of this stopping word. With
probability 1/2 we have W=1, M=0. Otherwise the exact conditional
law is

    M=N_h,     W=N_h+1-D_h

under pi_h. To see this, take a stopping word of positive mass n.
All sites before its final zero are occupied at least once within
the h+1 rows. Its particles have the usual isolated inverse
motion, since the rightmost occupied site always has another
cell available. Every cut has a contact in this interval.
Otherwise the right head would stay fixed with the site just to
its left always empty. Thus the row y of particle positions at
time h is Catalan, F(y)<=h in ordinary time, and

    W = 2 + max_(0<=j<=h) b(A^j y) = n+1-D_h(y).

Conversely take any such y and write the positions in A^h y as
occupancies on these W sites. The inverse evolution has a zero
final site throughout. Every earlier site must be occupied at
least once, since a site missed throughout separates the particles
on its two sides into parts with no contact. Both sides are
nonempty for an interior missed site, by the definition of W and
the unit speed bound on particles. This gives a bijection.
The initial word has probability 2^(-W-n)=pi_h(y)/2, proving
the law.

In particular E W=E N_h/2 by the finite degree mean. On the
stationary line the probability of a separator is 1/E W=2p_h.
Indeed, partition into words ending at successive separators.
For a fixed cell, each possible covering word and offset has
probability equal to the separator probability times the
one-sided word probability. Sum over offsets to get the formula,
and hence the word at that cell has the W-biased law.

### Encoding the rectangle

Use the consecutive stopping words meeting the b cells. The
occupancies in these words at time zero suffice. The fluxes
across the two outer boundaries vanish throughout the h steps.
Transmit the left offset and total length in unary, followed
by each occupancy in unary. This prefix code costs a constant
times the total length plus mass. Their combined expectation
is at most

    2b + 2 E[W(W+M)] / E W,

by charging any overhang to the words covering the two endpoints.
Equation (12) proves (13).

### Coupling to the finite sweep

Every proper prefix of a stopping word has mass at least its
length. Indeed the particle row at the start is Catalan, so for
a prefix of length j<=W-1<=n it contains at least j particles.
This statement includes the single zero with no nonempty proper
prefix. Thus any strict new low of the initial partial sums
of X-1, measured starting immediately after a separator, is
itself a separator. Otherwise the current stopping word would
have a proper prefix of negative surplus.

Compare the full process with the one begun at 1-m using the
same initial occupancies and closed left boundary, still on
the half-line. It suffices to find a common separator in the m
cells to the left of the window, and a full-process separator
in the m cells to the right. From the first one the processes
agree to the right through h. Truncating beyond the second one
cannot affect the rectangle since that site remains zero by a
test on its prefix.

Set L=floor(sqrt(m)). Except with probability
O((h+1) exp(-Omega(log² m))), both processes have a separator
in every length-L interval in the left margin, and the full
process has one in the right margin. For the stationary process
use a union bound and the W-biased tail from (12), with a factor
W absorbed into a smaller exponent. For the half-line process
bound the first m+1 stopping words by (12) directly. Polynomial
factors in m are absorbed as well.

In the left margin take disjoint trials of 2L cells each. Write
S_j for the partial sums of X-1 in a trial. With probability
bounded below by an absolute positive constant for large L,

    S_(2L) < min_(0<=j<=L) S_j.

For example the first half stays within 4 sqrt(L) of zero with
probability bounded below by the maximal inequality for a mean
zero walk of variance two. Independently, the second half drops
by more than 8 sqrt(L) with probability bounded below by the
central limit theorem. Trials use independent cells. Failure of
all trials has probability exp(-Omega(sqrt(m))).

On the good events each process has a separator in the first
half of a successful trial. The first subsequent strict low
below all first-half sums is a common separator by the proper
prefix property. This proves (14).

## The paired sectors

We can repeat the bounds with the smaller base of the
[two even sectors](paired-layers.md). For each pair of sites
draw independent geometric letters c,d of law

    Pr(c=j)=(1-q) q^j,    j>=0,    0<q<1.

Use independent draws for different pairs. Decode the two
occupancies as

    (0, 2d)            if c=0,
    (2c-1, 2d+1)       if c>0.

These are precisely the good pairs. Randomize the alignment
by an independent fair choice between the two parities. The
resulting law is stationary in space and time, with mean
occupancy 2q/(1-q). At q=1/3 the history entropy satisfies
(13). The finite sweep error satisfies (14) if we allow one
extra cell on the left to start at a pair boundary.

In this ensemble the stopping words also give a bound for
ordinary Catalan rows in the even sectors, with a weight on
their unused sites. Write alpha=sqrt(27/4). For every even
n>=2 and h>=0,

    sum_(sector y, F(y)<=h) (3/2)^D_h(y)
        <= C (h+1) alpha^n exp(-c log² n).                  (15)

The sum ranges over both sectors of mass n. In particular
the bound applies to covers of the whole even packed row by
any fixed horizon h. It still allows exponential growth in n.

### Stationarity

Use the inverse sweep. The pairing shifts by one site. If
the next pair begins with compressed letter e, the new pair
on the old d,e sites has the following compressed letters.

| Condition | New letters |
|---|---|
| c=d=0 | 0, e |
| c+d>0 and e>0 | d+1, e-1 |
| c>0 and e=0 | 0, d |
| c=0, d>0 and e=0 | 1, d-1 |

This follows by substituting the decoded letters in the
[inverse flux formula](bulk-stationary-law.md). The letter
paired with e does not affect the result. For each fixed c
this table permutes all d,e of a given total. Indeed at c>0
the first letter cycles through 0 to d+e, and at c=0 it
fixes zero and cycles through 1 to d+e. Thus the new pair
has the product law even conditional on all original letters
through c. The earlier output pairs are functions of those
letters. This proves stationarity.

### Finite words

Work at q=1/3. To the right of a separator the raw compressed
letters are still independent and fresh. If the separator ends
a pair the next cell starts a pair. If it begins one, its c
was zero and the next cell is simply 2d. Accordingly use either
starting alignment on the half-line, permitting a single initial
even cell. The occupancy at each position depends only on the
compressed letters through it. The continued zeros needed for
the stopping rule are a test on the occupancy prefix alone.

For either starting alignment every possible stopping word has
probability

    (2/3)^W 3^(-M/2).

Indeed the decoded prefix uniquely specifies the initial W
compressed letters. Their doubled sum is M even for an initial
unpaired cell or a final zero starting a pair.
For the word consisting of a single zero the probability is
2/3. Otherwise M=n is positive and even. Its width is
n+1-D_h(y) for the corresponding y under the earlier bijection.
Thus its probability is

    (2/3) alpha^(-n) (3/2)^D_h(y).

Taking both starting alignments gives exactly the rows in (15),
each once. Indeed padding or dropping zeros to length n keeps the
pair condition, including the convention of a virtual trailing
zero. The positive initial occupancy specifies the alignment by
parity. The n-site inverse dynamics exchanges the two sectors,
so membership holds equivalently at either end of the window.

### Bounding the mass

For d=D_h>=sqrt(n) log n use W=n+1-d. A prefix of at most
n+1-sqrt(n) log n compressed letters must have doubled sum
at least n. This costs exp(-Omega(log² n)) by the same
exponential estimate as before, now for twice a geometric
letter of mean 1/2.

For smaller d use the same geometric scales of simultaneous
maxima as in (12). The interior pieces have zero slack and
the [sector factor count](mass-kernel-rank.md#counting-the-three-pieces)
gives O(alpha^m / m^(3/2)) choices at width m. For an outer
piece of width m use weight (3/2)^delta. The total weighted
count is O(m alpha^m). To see this, trim to the occupied span
s=m-delta and align the pairs as in that count, adding at most
a bounded number of particles and cells. At fixed s each
extended word has probability at least a constant times

    (2/3)^s 3^(-m/2) = alpha^(-m) (3/2)^delta

under the aligned product of pairs. There are boundedly many
choices of extensions of the length and boundedly many ways to
crop back. Sum over s<=m. Only the two outer pieces need this
estimate, so the extra polynomial factors leave the saving in
(12) unchanged. This proves (15).

Consequently either starting alignment gives the same tail
bound as (12) for M. Also W<=M+1. On the full line the
probability of a specified covering word and offset is at most
the sum of its two one-sided probabilities, by conditioning on
the preceding separator and the alignment. This suffices for
the same boundary word estimates in (13) and (14). In (14)
take the finite left boundary at a pair start, adding at most
one extra site. Take the trials at pair starts with L even.
Their occupancy partial sums differ by at most one from
the partial sums of twice the compressed letters minus one,
and coincide at pair ends. The same independent trials argument
therefore applies.

The alignment need not be supplied. A zero followed by an odd
letter at adjacent sites forces the second site to start a pair.
This pattern has positive probability across a pair boundary
and disjoint two-pair trials are independent. If the original
window and margins fail to specify an alignment this way we
may allow an error, at additional probability exp(-Omega(m)).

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
through width nine. The tests reconstruct the successive blocks,
record times and exact path probabilities through width ten.
They compare the finite-horizon atoms with the survival
probabilities and check the slack assignment through h=6
and width ten. They also compare the inverse stopping words
with all occupancy compositions through mass seven and h=5.
The paired checks verify the compressed pair permutations
through total twelve and both alignments of the stopping words
through mass eight and h=5.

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
