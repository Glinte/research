# What full Catalan growth would force at the right boundary

Write S_n for the [stopped basin](peak-gap-stopped.md) size, C_n for
the nth Catalan number, and

    P = sum_(r>=1) S_r / 4^r.

Here 1/2 < P < 1. The rows with all gaps zero or one contribute
1/2 and omit some basin rows. All nonempty Catalan rows contribute
one and include some nonbasin rows.

The [finite motion formula](#every-finite-motion-has-a-width-polynomial)
expresses the last particle's motion over h sweeps by polynomials of
degree at most h. A [pair of coefficients](#an-exact-coefficient-for-the-packed-period-and-the-pulse-bit)
gives the exact packed period and midpoint bit, with a large-time
evaluation cost still to be bounded.

A [separate stopping law](#the-critical-block-tail-and-the-mean-number-of-permanent-zeros)
gives an exact square-root tail limit and characterizes finite
moments of the width by moments of the permanent trailing zeros.
In that law the [expected number of record contact times](#logarithmic-bounds-for-the-record-counts)
among the first m cuts is O(log(m+1)).

Consider the following probability law on **finite** rows. Draw
a basin row y of mass r with probability 4^(-r)/P for each y.
Use the ordinary lap of y to read the last particle's position
relative to its initial position, for all positive and negative times.

* For uniform Catalan rows as n tends to infinity, this is the limit
  law of the terminal motion on every fixed time interval.
* If limsup S_n^(1/n) = 4, the **same law** holds along an explicit
  sequence of probability mixtures of uniform basin rows with mass
  tending to infinity. In those mixtures the actual [last cut to make
  contact](mass-kernel-launch.md) leaves exactly this distribution of
  finite suffixes in the limit. The mean number of admissible launches
  per row tends to **1/P > 1**.
* Conversely, if the launch counts W_n satisfy
  limsup W_n/S_n < 1/P, the basin has growth strictly below four.
  No assumption on consecutive ratios or on polynomial corrections
  to exponential growth is needed.

This concerns a moving particle. The earlier [critical Catalan
mixture](terminal-boltzmann-law.md) concerns occupancy of the last
physical site, which can stay empty even when the last particle moves.
[Direct checks](peak_gap_moments_test.py) cover all Catalan rows through
mass eight at six horizons.

This isolates a problem with using only short observations to bound
launches. In the hypothetical full-growth mixtures, even after taking
an arbitrarily large **fixed** observation time, a mean of at least
1/P further sites would still be reachable. We give the exact formula
below. No assertion here requires or establishes full basin growth.

## A suffix over a fixed observation interval

Positions are numbered from zero. A cut makes contact on a row if
the gap across it is at most one. For T>=1 let A_(T,r) be the number
of mass-r rows with every cut making contact somewhere in the first
T rows, including time zero. These are basin rows. They have every
initial gap at most T, since the right particle is fixed until first
contact and the left one moves at most one site per step. Hence

    A_(T,r) <= 2^(r-1) (1+1/2+...+2^(-T))^(r-1).

Indeed the initial gaps sum to at most r-1. Thus the growth is
strictly below four at every fixed T. Put P_T=sum_r A_(T,r)/4^r.
Then P_1=1/2 and P_T increases to P.

In a row with an uncontacted cut, take the rightmost such cut c.
Write x for the first c particles, q for the next position and y
for the remaining r particles translated by -q. Through time T-1
the two sides evolve independently. Every cut of y has made contact.
In particular y is Catalan. To see the last statement, the maximal
positions over this interval, starting from zero, increase by at
most one per rank. At an active gap this is immediate. Until the
first contact the right particle is fixed, and if it moves left at
contact it ends tied with the preceding particle.

Let b(x) be the last position, B(x) its maximum on the full lap
and M_T(x) the maximum up to time T-1. The choices of q are exactly

    M_T(x)+2 <= q <= c                  on all Catalan rows,
    M_T(x)+2 <= q <= B(x)+1             on basin rows.

The lower bound keeps the cut free. The first upper bound is the
Catalan constraint at rank c+1, which suffices since y is Catalan.
For the second use the [one-particle extension](peak-gap-tree.md).
Projection supplies necessity. For sufficiency, the prefix through
q belongs to the basin. Its internal initial holes eventually fill
even with a suffix attached, since first activation of a zero under
inverse sweeps depends only on the prefix through that zero.
Within the suffix, every internal cut makes contact before time T,
so no initially empty interior site is permanently empty there either.

Write R_n for C_n or S_n, and H_(T,c) for the corresponding sum of
the numbers of choices of q over x, with H_(T,0)=1. This gives

    R_n = sum_(r=1..n) H_(T,n-r) A_(T,r).                    (1)

For each fixed y counted by A_(T,r) the number of occurrences as
this suffix is exactly H_(T,n-r). The last particle follows the
isolated motion of y up to translation. More generally, for any
statistic of that motion the generating series over the two classes,
divided by their respective nonempty counting series, are identical
as formal series. They both equal the statistic series over the
covered rows divided by the covered counting series.

## Moment averages that preserve shifts and suppress middle splits

Here are details of the limiting argument. Suppose s_n=S_n/4^n has
radius one. It is summable by comparison with C_n/4^n. We construct
positive averages

    L(f) = sum_(n>=1) n^k u^n f_n / Z,      Z=sum n^k u^n s_n,

along a sequence of pairs (k,u), with k>=1, 0<u<=1. Thus L(s)=1.
For any nonnegative f_n bounded by a constant times s_n+s_(n+1)
we have the following properties.

1. L(f) stays bounded. Exponentially decreasing sequences have
   average tending to zero. A fixed integer shift of f changes its
   average by o(1), with out-of-range terms set to zero.
2. In L applied to a convolution sum over c+r=n with summands
   bounded by a constant times (s_c+s_(c+1)) s_r, the terms with
   both c and r larger than K have vanishing contribution as first
   the averaging sequence and then K tend to infinity.

For the proof put B_j(u)=sum n^j u^n s_n / j!. If some B_j(1) is
infinite, take the first such j as k, and let u tend to one from
below. Then Z diverges. All positive splits of k have

    sum_(i=1..k-1) B_i(u) B_(k-i)(u) / B_k(u) -> 0.          (2)

If instead all moments are finite, use u=1 and take k at successive
strict records of D_k=(k² B_k(1))^(1/k). These records go to
infinity, since any positive radius for the B_j series would imply
a finite exponential moment for s. In (2) each summand is bounded by

    k² / (i² (k-i)²).

This is summable uniformly away from the ends, and each fixed i or
fixed k-i gives a term tending to zero by the record condition.
This proves (2) in either case.

For boundedness, the moment of s_(n+1) is at most 1/u times that
of s_n. In the fixed-k case normalized mass on any fixed finite
set vanishes, and shifts preserve the weights asymptotically on
the tail. In the growing-k case, for any fixed a the portion
n<=a k, even with either weight shifted by a fixed number of
indices, is negligible. Indeed Z=k! D_k^k/k² and the numerator
there is at most a constant times (a k+O(1))^k. On n>a k the
ratios of shifted weights differ from one by O(1/a) for large a.
An exponentially decreasing sequence has jth moment divided by j!
at most exponential in j, proving the remaining claim in part 1.

Finally expand (c+r)^k by the binomial theorem. The mixed terms
are negligible by (2), also for s_(c+1) by the same 1/u bound.
In the pure terms one factor carries no power. Its summable tail
above K tends to zero and the other factor has bounded normalized
moment. This proves part 2.

## The last joining cut

Consider the [launch decomposition](mass-kernel-launch.md). Write
F for the least t with all cuts covered at times 0 through t. A
nontrivial row splits at the rightmost last cut. Its prefix x and
head q form a launch with first meeting time tau>=max(1,F(x)),
and its translated suffix y is a basin row with F(y)<tau.
Conversely all these choices are valid. Write w_c=W_c/4^c.
By one-particle extension, w_c<=4s_(c+1). The contribution with
c+r=n is at most w_c s_r after dividing by 4^n.

For fixed c, tau is bounded by 4^c. Hence these terms have
exponentially small averages, by the bound on A_(T,r) at fixed T.
For fixed r and a specified basin row y, all launches are allowed
except possibly those with tau<=F(y), which force F(x)<=F(y).
There are at most c choices of q per such x. Again the error is
exponentially small. Thus the probability of y under the averages
is 4^(-r) L(w)+o(1), by shift invariance. The trivial rows with
F=0 have vanishing probability too.

Part 2 of the moment argument excludes loss to splits with both
parts large. Summing and taking limits gives

    L(w) -> 1/P,            Pr(suffix = y) -> 4^(-r)/P.        (3)

The mixtures in the theorem put probability n^k u^n s_n/Z on mass
n, then choose a uniform basin row. They escape every bounded mass
range. Thus (3) also proves the stated sufficient condition for
strictly smaller growth. With probability tending to one the first
meeting has not occurred in any fixed observation interval. This
proves the motion claim forward in time. Stationarity of the
uniform laws on each lap gives the claim for two-sided intervals.

## Fixed windows and the Catalan comparison

For basin rows apply part 1 to (1), with h_c=H_(T,c)/4^c for
c>=1. We have h_c<=4s_(c+1). Part 2 excludes middle splits, and
bounded c contributes negligibly. Thus L(h) tends to 1/P_T.
Equivalently the limiting probability of each fixed suffix y
covered in the first T rows is 4^(-r)/P_T.

For the Catalan case, the [motion polynomial](#every-finite-motion-has-a-width-polynomial)
below gives convergence without any mass averaging. The limit for
each motion test is its normalized series at 1/4. Equation (1) gives
exactly the same suffix probabilities 4^(-r)/P_T in that series.
Allow T to increase beyond the test interval. The sets of allowed y
increase to all basin rows, proving the Catalan assertion.

In particular both limits have the same quantitative formula

    E[M_T-b] -> 2 - 1/P_T                 (T fixed).          (4)

For the basin mixtures use the extension identity
sum_(x in S_n)(B-b)=S_(n+1)-2S_n and part 1, so that E[B-b]
tends to two. For the unconditional Catalan case one can use (1)
directly at t=1/4. The series of nonempty Catalan rows there is one.
Subtract the series of H_(T,c) from that of H_(1,c). Their
difference counts M_T-b and equals 1/P_1 - 1/P_T. The motion
polynomial therefore gives the same answer.

The right side in (4) increases to 2-1/P. The difference is
O(1/sqrt(log T)), since every row of mass below
log_4 T has period below T and the omitted Catalan tail has this
bound. This identifies the order of the limits that a stronger
estimate on launches must control. A fixed window leaves the
strictly positive remainder 1/P_T even as the mass grows.

## Every finite motion has a width polynomial

This also gives an unconditional identity at **every** mass. Let v be
a word of h increments of the last particle's position, each in
{-1,0,1}. Use ordinary forward time. For R_n equal to S_n or C_n
write N_(v,n) for the number of rows giving v in that domain. Then

    sum_(n>=1) N_(v,n) t^n = Q_v(t) sum_(n>=1) R_n t^n,       (5)

where Q_v is the **same integer polynomial of degree at most h**
in both cases. In particular every realizable length-h word occurs
on a basin row of mass at most h+1. The bound is sharp. For v
consisting of h right moves, Q_v=t^h. The uniform Catalan limiting
probability of v is Q_v(1/4).

The [implementation](peak_gap_moments.py) computes all these
polynomials by formal division through mass h+1. For example

    from peak_gap_moments import motion_polynomials
    print(motion_polynomials(3)[0, 0, 0])     # (1, -2, -1, -1)

The cost here is exponential in h. No large-time acceleration is
assumed in the proof.

### Proof using independent initial particle gaps

For h=0 use Q=1. For h>0 test the reversed, negated increments
under h inverse sweeps. This gives the same counts by stationarity.
Use the decomposition of (1) on the first h **input rows** of those
steps. A cut free on an inverse input leaves its right head fixed
and the two parts autonomous on that step. The rightmost such
persistent cut therefore isolates the motion through all h steps.
Every internal gap of the translated suffix has been active on an
input. The suffix is Catalan as before. In inverse time the right
particle can increase only from a tie, so even just after a contact
it is at most one above the preceding particle's earlier maximum.
The q bounds in (1) apply with M_h computed in inverse time.

For a formal weight z let A(t,z) count the inverse-covered suffixes,
using t^r z^(r-1-b(y)), and let V(t,z) restrict to those with the
required motion. By the suffix decomposition the ratio in (5) is
V(t,1)/A(t,1). We prove that V(t,z)/A(t,z) is polynomial in t.
This extends the [reciprocal proof](mass-kernel-launch.md#a-polynomial-reciprocal-at-every-horizon)
to motion tests.

On i particles fix the first at zero and use independent gaps with
Pr(g=j)=(1-b)b^j for 0<b<1. Here b denotes a parameter. These
rows need not be Catalan. Put a=b(1-b). Let u_j be the probability
cut j stays free on the h inverse inputs, with u_0=1. The test only
uses gaps through j, since its right head is fixed until contact.
The suffix after it thus has fresh independent gaps. In particular
the probability of a given covered suffix of size r is weighted by

    (1-b)^(r-1) b^b(y) = a^(r-1) (1/b)^(r-1-b(y)).

Let E_i be the probability of the specified motion of particle i
on the unrestricted i-particle sample. Splitting at the rightmost
free cut as above gives the formal identities, with U(s)=sum u_j s^j,

    1/(1-s)          = U(s) A(a s,1/b)/(a s),
    sum E_i s^(i-1)  = U(s) V(a s,1/b)/(a s).

On an inverse sweep particles update in decreasing order. Thus
through h steps the final position, relative to its starting point,
uses at most the last h initial gaps. It follows that E_i is
constant for i>=h+1. Dividing the identities gives a polynomial
of degree at most h in s. Each coefficient of V/A in t is a
polynomial in z since both series start at positive degree and
the denominator starts with t. The coefficients above h vanish
at all z=1/b and hence identically. This proves (5).

To have h right moves, the final row must have h consecutive final
gaps of one. In reverse a last particle moves left exactly at gap
one. To repeat that move its predecessor must also just have moved
left, and iteration proves the claim in both directions. Each
specified final gap of one appends freely in either domain. This
proves Q=t^h. The probability limit uses C_(n-j)/C_n -> 4^(-j).

### An exact coefficient for the packed period and the pulse bit

Let n>=2, m=n-1, L>=1. In a motion word of length m+L-1 look for
m consecutive right moves starting at one of the first L positions.
Sum Q_v over all words passing this test to get Q. For a second
sum Q' also demand that the displacement from time zero to the end
of the first such run be zero. Then

    [t^m] Q = min(L,p_n).
    [t^m] Q' = number of last-site visits per lap     if L>=p_n.

Indeed smaller masses cannot make the run. At mass n it must
start at the packed root, and the known ramp realizes it. The
first test counts exactly the phases of its orbit at forward
distance less than L from the root. The displacement condition
places the initial last particle at the top site. Since the domain
series starts with t, these counts are exactly the indicated
coefficients in (5). For example L=4^n suffices, and reducing the
second result modulo two gives the physical multiplier bit.
The [temporal transfer bound](temporal-transfer-obstruction.md)
still applies to a linear model stepping through L. Taking second
differences of the first coefficient exposes the first-return spike.

### Excursion counts and failure of coefficient monotonicity

Write Z_h=Q_(0 repeated h+1 times). For at least two particles
the terminal stays put on an inverse step exactly at a free last
gap. The singleton also stays put. Thus

    Z_h = t / sum_(r>=1) A_(h+1,r) t^r,     Z_0 = 1-2t.

Indeed the rightmost isolated suffix is then the singleton. The
covered counts in either time direction agree by reversing a
window of h+1 rows. Equivalently, on the full domain use (1)
with one possible suffix and divide by the domain series.

For a basin row x starting a strict fall of b, let ell(x) be
the first positive time b returns to that initial level. For h>=1,

    Z_(h-1) - Z_h =
        t sum_(x starting a fall, ell(x)>h) t^mass(x)
          / sum_(n>=1) S_n t^n.                              (6)

To prove this take the last gap in forward time. The difference
requires it first to make contact at time h. Removing the last
particle leaves a basin row y whose site b at h is a strict new
maximum over times 0 through h. The added particle must have
started at b(A^h y)+1, and this choice always works. Such a strict
record is the end of a matched fall and rise with duration greater
than h, by taking the last earlier visit to its level. This gives
the stated bijection, with cyclic phases distinguished.

Consequently the weighted sum of min(h,ell-1) over all falls gives
Z_0-Z_h after the same normalization. The histogram can be computed
on each cycle in linear work by scanning it twice and keeping a
stack of starts still waiting for the first weakly higher position.
The [tests](peak_gap_moments_test.py) check (5) on both domains,
the packed readout through width seven, and (6) against independent
first-cover counts.

Despite nonnegative excursion counts, the differences in (6) need
not have nonnegative coefficients. For h=17,18,19,20 respectively
the coefficients [t^8] Z_h are -98, -97, -96, -97. In particular
the difference at h=18 has coefficient -1.

## The critical block tail and the mean number of permanent zeros

Use the [critical stopping law](mass-kernel-launch.md#a-critical-block-from-successive-launches)
on nonempty basin rows. A row y of width n has probability

    pi(y) = 4^(-n) 2^D(y),       D(y) = n-1-max_t b(A^t y).

Write N for its width, D for the number of permanently empty trailing
sites, mu = E D and a = 1-mu/2. Then 0<=a<=1. We get the exact limit

    lim sqrt(n) Pr(N>=n) = 2a/sqrt(pi),                         (7)
    limsup S_n / C_n <= a.

In particular a>0 would force full exponential growth of the basin
and infinite mean N. At a=0 both the displayed tail limit and the
Catalan fraction vanish. The exponential growth rate can still be
four in that case.

The mean width satisfies an identity, allowing both sides to be
infinite when mu=2.

    If mu=2,   E N = (E D² - 2)/2.                              (8)

Thus positive density of [permanent separators](peak-gap-renewal.md)
at criticality is equivalent to mu=2 and E D² finite. More generally
for every real p>1/2 we have

    E N^p < infinity    iff    mu=2 and E D^(2p) < infinity.     (9)

The value of a and finiteness of these moments remain open. The
probabilities are over all stopped rows. They do not refer to a
uniform phase of the packed orbit.

### Two probabilities from the same finite table

Draw independent gaps g_j with probability 2^(-1-g_j) and put

    Z_j = j - g_1 - ... - g_j,          Z_0 = 0.

The first permanently free cut is N. The event N>=n means that
the first n particles give a basin row. Indeed a cut that begins
free depends only on the particles through its right head until
its first meeting. The head remains fixed up to that tick. Thus
the event is determined by the first n-1 gaps. Such a prefix
has Z_j>=0 for j<n. Conditional on the
stopped row y, the gap g_N must be at least B(y)+2-b(y), where
B(y)=max_t b(A^t y). The geometric excess is fresh, so

    Z_N = D-L,          Pr(L=l)=2^(-l),     l=1,2,...,

with L independent of y. This proves the formula for pi as well.
N is finite almost surely since the walk hits negative values.

From a nonnegative position z kill the walk on a negative step.
The weight z+2 is harmonic for this killed walk. The overshoot
below zero conditional on killing has law L, of mean two.
Consequently we get another probability law, denoted by Pr^+,
by multiplying probabilities of surviving paths through step j
by (Z_j+2)/2. Under this law the first permanently free cut can
be infinite. At a finite stopping row the total multiplier is

    sum_(l=1..D) 2^(-l) (D-l+2)/2 = D/2.

This proves mu<=2 and Pr^+(N=infinity)=a. It also proves two
finite identities. For a row y of width n let d=n-1-b(y). Then

    Pr(N>=n)   = sum_(basin y) 4^(1-n) 2^d,
    Pr^+(N>=n) = sum_(basin y) 4^(1-n) 2^d (d+2)/2
               = 1 - E[D 1_(N<n)]/2.                           (10)

The [implementation](peak_gap_moments.py) evaluates both sums
from the current last sites without sampling. At n=11 they are
294013/1048576 and 941591/1048576, respectively. The second is
a decreasing upper bound on a. The calculation enumerates the
basin, so its work is exponential in the cutoff.

### The limit at square-root scale

Starting from z>=0, the probability of staying nonnegative for m>=1
gaps and ending at d>=0 is zero for d>m+z. Otherwise, with
k=2m+z-d, it equals

    2^(-k) (binom(k-1,m-1) - binom(k-1,m+z+1)).              (11)

Encode a gap g by one up step and g down steps. The first step
is forced up. From height z+1 reflect at the first visit to -1
to count the forbidden paths, giving the second binomial.

For each fixed z and bounded d/sqrt(m), (11) is

    (1+o(1)) (z+2)(d+1) exp(-d²/(4m)) / (2 sqrt(pi) m^(3/2)).

Indeed divide the second binomial by the first. Its ratio is the
product of (m+z-d-j)/(m+j) for j=0,...,z+1, so subtracting the
ratio from one gives (z+2)(d+1)/m + O_z((d+1)²/m²). Apply
Stirling's formula to the first binomial. The total probability
from d>R sqrt(m) is at most (z+2)/(R sqrt(m)) by harmonicity.
Summing therefore gives survival probability asymptotic to
(z+2)/sqrt(pi m).

For any fixed j the probability of N>=j and a nonnegative walk
through n-1, times sqrt(n), tends to 2 Pr^+(N>=j)/sqrt(pi).
Just condition on the finitely many allowed prefixes of j particles
and apply the preceding formula. To replace j by n, write this
scaled probability as

    E^+[1_(N>=j) 2 sqrt(n)/(Z_(n-1)+2)].

The factor is uniformly integrable. Indeed for d<=epsilon sqrt(n)
the unconditioned mass (11) at z=0 is O((d+1)/n^(3/2)).
Thus these d contribute O(epsilon²+1/n) to that expectation,
and elsewhere the factor is bounded by 2/epsilon. The error
from j<=N<n tends to zero as j grows since Pr^+(j<=N<infinity)
tends to zero. This proves (7).

For the Catalan fraction, under a uniform Catalan row of width n
the first j particles tend in law to Pr^+ at every fixed j.
For a specified prefix of j particles with d=Z_(j-1), the
gaps already specified give a binary path up to just before the
jth up step. Start at height d+1 just after this forced step.
There are n-j up steps left and n-j+d+1 down steps. Reflection gives the count

    binom(2(n-j)+d+1,n-j) - binom(2(n-j)+d+1,n-j-1).

Dividing by C_n and taking the limit gives 4^(1-j) 2^d (d+2)/2.
Every basin row requires N>=j on this prefix. Take j to infinity
in (10) to obtain the stated upper bound.

### Second moment and a finite check

For 0<s<1 use geometric gaps of law (1-b)b^g with b=(1+s)/2.
The new walk has negative drift, hence stops almost surely.
The probability of stopping at y becomes
(1-b)^(n-1) b^(n+1-D). Summing gives

    E[(1-s²)^N (1+s)^(-D)] = (1-s)/(1+s).

For mu=2 rearrange this equality as

    E[(1-(1-s²)^N)(1+s)^(-D)/s²]
         = E[((1+s)^(-D)-1+s D)/s²] - 2/(1+s).

Both integrands increase as s decreases to zero. This follows
by the geometric sum on the left and the integral form of the
second-order Taylor remainder on the right. Their limits are
N and D(D+1)/2. This proves (8) even with infinite second moment.

At finite cutoff n one can check the corresponding square identity
without a tilt. The independent increments have mean zero and
variance two. Stop the square martingale at min(N,n-1) to obtain

    2 E[min(N,n-1)] = E[(D²-4D+6) 1_(N<n)]
                     + E[Z_(n-1)² 1_(N>=n)].

The two terms on the right use only the maxima at smaller widths
and the current last sites at width n, respectively. The
[tests](peak_gap_moments_test.py) check this identity through
width eleven, both survival probabilities against direct orbit
maxima, and the ballot kernel against direct iteration.

### Comparing all higher moments

Let H=max_(j<N) Z_j. In particular D<=H, since D is bounded by
the current terminal deficit Z_(N-1).

First compare upward excursions with duration. For r>=1 an
integer, the first hit of height r is exact since every increment
is at most one. From there the probability of rising by a further
r within m steps is at most 2m/r² by the square martingale for
the fresh increments stopped at the hit or at m. Therefore

    Pr(H>=2r) <= Pr(N>m) + (2m/r²) Pr(H>=r).

Choose m=floor(c r²) with c so small that 2c 4^p<1. Multiply by
(2r)^(2p) and sum over powers of two r up to any cutoff. The
last term is absorbed into the left sum apart from its initial
term. Thus E N^p finite implies E H^(2p) finite. By (7), finite
E N^p also requires mu=2 for p>1/2.

Conversely, suppose mu=2 and E D^q is finite with q=2p>1.
The stopped martingale Z_min(j,N) converges in mean to Z_N.
Indeed its negative part is bounded by L and the limiting
expectation is zero, so the positive parts converge almost surely
and their means converge to the mean of the limit. Taking minima
with the limit gives convergence in mean. Thus at every finite
time the stopped value is the conditional expectation of Z_N.
Stopping first at a level at least r gives

    r Pr(H>=r) <= E[D 1_(H>=r)].

For example, sum the conditional expectation over the disjoint
events specifying the first hit time. Integrating this bound up
to a cutoff R, with weight q r^(q-2), gives

    E[min(H,R)^q] <= q/(q-1) E[D min(H,R)^(q-1)].

Hölder's inequality and passage to the limit give E H^q finite.

Finally, given the past through m steps with N>m, to have N>2m
and H<=r the next m increments must end in an interval of r+1
integers. Their unrestricted sum has largest atom O(1/sqrt(m)).
Indeed the probability that the m geometric gaps sum to l is
binom(m+l-1,l) 2^(-m-l), maximized at l=m-1. Thus

    Pr(N>2m) <= Pr(H>r) + C (r+1)/sqrt(m) Pr(N>m).

Choose r=floor(c sqrt(m)) with c small enough that the last
factor times 2^p is below 1/2 for all sufficiently large m.
Summing at dyadic m as before proves E N^p finite and gives (9).

In particular, when mu=2 a tail bound Pr(D>=r)<=C exp(-c r^b)
for any fixed b>0 gives

    S_n <= C' 4^n exp(-c' n^(b/(b+2))).

Indeed the first-hit inequality bounds Pr(H>=r) by
(2/r) E[D 1_(D>=r/2)] on moving the smaller values of D to
the left. If N>=n and H<=r, the walk must
finish each successive block of length K r² within
[0,r]. At each block, even with no other requirements, the
conditional probability given the past is at most 1/2 for K
large by the same atom bound. So Pr(N>=n,H<=r) is at most
O(exp(-c n/r²)). Balance the two bounds at r of order
n^(1/(b+2)), and use S_n/4^n<=Pr(N=n).

## Logarithmic bounds for the record counts

Under pi let T count the weak records among **positive** first
meeting times, from left to right. Equivalently these are the
successes in the [launch walk](mass-kernel-launch.md#the-exact-walk).
Record j has cut c_j and slack d_j=Z_(c_j). Define

    U_m = E min(N,m),       V_m = sum_(k=0..m-1) (2-E min(D,k+1)).

There are two estimates with bounded additive errors, for m>=1.

    E #{j : c_j <= m} = log U_m + O(1),
    E #{j : d_j <  m} = log V_m + O(1).                       (12)

Here and below logarithms are natural. In fact for either histogram,
if l_k is the expected number of records at k, then

    sum_(k>=1) max(0,l_k-1/k) < infinity.                    (13)

Consequently at most a constant number of records is expected in
any one dyadic interval of widths, or of slacks. Also

    log U_m - O(1) <= E min(T,m) <= log U_(m²) + O(1)
                                  <= log m + O(1).           (14)

Thus **every positive moment of T below one is finite**. This
complements the [moment equivalence at and above one](mass-kernel-launch.md#record-counts-and-width-moments).
In the case a>0, (7) gives U_m of order sqrt(m) and V_m of
order m. In that case the truncated mean record count has order
log m, even though N has infinite moments starting at order 1/2.

### Proof

Use s for the width variable and v for slack. Set

    F(s,v) = E sum_(0<=j<N) s^j v^Z_j,
    G(s,v) = E sum_(1<=j<=T) s^c_j v^d_j.

The two series are determined by the same launch series L_h.
Writing l_h(s,v)=L_h(s/4,2v), we have

    F(s,v) = (1-(1+2v)s/4)^(-1) product_(h>=1) (1+l_h(s,v)),
    G(s,v) = sum_(h>=1) l_h(s,v).

Indeed F is the series of all nonempty basin rows weighted as in
(10) with the extra variables, so this is the [product over first
meeting times](mass-kernel-launch.md#a-polynomial-reciprocal-at-every-horizon).
A specified launch at c,d,h is used with probability 4^(-c) 2^d,
which gives G. The two specializations needed are

    F(s,1) = (1-E s^N)/(1-s),
    F(1,v) = (1-2v+E v^D)/(1-v)².

The latter follows by putting z=2v in (2) of the
[slack and degree calculation](mass-kernel-launch.md#slack-and-degree).
Their coefficients are respectively Pr(N>k) and 2-E min(D,k+1).
Both sequences are nonnegative and nonincreasing.

The difference G-log F has **absolutely summable coefficients**.
To check this, write b_h=l_h(1,1) and let p_h be the stationary
probability of a cut staying free from time zero through h. Then

    b_h = (p_(h-1)-p_h) / p_h.

The numerator is nonincreasing in h. It is the probability of h
free samples followed by one contact, by stationarity. Hence it
is at most 1/h. The [finite horizon estimate](mass-kernel-launch.md#subpolynomial-moments-at-finite-horizons)
gives 1/p_h <= exp(O(sqrt(log(h+2)))), so sum b_h² is finite.
Moreover b_h<1 for every h. In the [simultaneous meeting
factorization](mass-kernel-launch.md#simultaneous-meetings), each
of E_h and V_h at these parameters is at most half the mass of
nonsingletons under pi_(h-1). The singleton has weight 1/4 and
cannot reach a new maximum under either update. Thus b_h<=3/5.

The logarithm of the initial factor has summable coefficients.
Each l_h-log(1+l_h) has absolute coefficient sum bounded by
sum_(j>=2) b_h^j/j = O(b_h²). Addition proves the assertion,
including after either specialization. Taking limits from below
justifies the logarithm when the other variable is set to one.

For a series W(x) with nonincreasing nonnegative coefficients and
W(0)>0, write (1-x)W(x)=W(0)(1-R(x)) with R nonnegative and
R(0)=0. Thus the kth coefficient of log W for k>=1 is at most
1/k, by expanding log(1-R). Applying this to each specialization
of F gives (13). At width k the exact coefficient is

    1/k - sum_(j=1..k) Pr(N_1+...+N_j=k)/j

for independent copies of N. The [test](peak_gap_moments_test.py)
compares both logarithmic expansions to direct tables.

Finally substitute x=exp(-1/m) in each specialization. By (13)
the resulting G differs from the sum of its first m coefficients
by O(1). For k<m use 1-x^k<=k/m and for k>=m sum x^k/k.
The corresponding F is within constant factors of the sum of
its first m coefficients, by monotonicity and grouping into
blocks of length m. Taking logs gives (12). The possible shift
by one in the width cutoff costs only O(1).

There is at most one record per cut, so all records at c<=m
count toward min(T,m). On N<=m² all records have c<=m².
The remaining probability contributes at most m Pr(N>m²)=O(1)
to the capped expectation by (7). This proves (14). In particular
Pr(T>=m)=O(log(m+1)/m), which gives the fractional moments.

## Reading launches on a ring

There is a positive bivariate interpretation for the logarithm above.
Put n particles on a ring of m labelled sites, with occupancies w_i.
Use the [inverse ring rule](ring-predecessors.md)

    f_i = w_i [w_(i+1)=0] - [w_i>0],
    w'_i = w_i + f_(i-1) - f_i.

Write H for the first time by which **every** site has been positive
at least once, counting time zero. Set H=infinity if there is a
permanent zero. Call the sites first positive at H the last sites
when H is finite. For h>=1 put

    C_h(n,m) = # ring words with H=h,
    B_h(n,m) = # such words in which m-1 is a last site.

Then the number of launches (x,q) of mass n, wait h and q=m
is **exactly B_h(n,m)**. In particular with L_h from (8) of
[the launch decomposition](mass-kernel-launch.md#a-polynomial-reciprocal-at-every-horizon),

    [t^n z^(n-m)] log(1+L_h(t,z)) = C_h(n,m)/m,                (15)
    [t^n z^(n-m)] L_h(t,z)        = B_h(n,m).

Both vanish for m>n. The ratio between the second and first
counts, when defined, is the mean number of last sites. The
second count already includes ties. These identities count
labelled words, so they also apply when some words repeat a
shorter one.

### Proof

Mark mass by x and site count by y. Write

    F_h = A_h(xy,1/y)/(xy),
    Q_h = sum_(F(w)<=h) x^n y^(n-D_h(w)),

using ordinary **finite** basin rows w of mass n for the latter.
Here F(w) is the cover time, and D_h(w) counts trailing sites
missed throughout the interval. Use the same one-particle append
identity as in (2) of the launch calculation, with maximum over
0 through h. The appended position must be between the current
last site and one plus that maximum, inclusively. Before the
first contact a separated new head stays fixed and the lower
row evolves independently. Once the new head meets the lower
row it can influence later lower positions, but it cannot alter
the first contact at any earlier cut, which depends only on the
particles through that cut's right head. Thus

    F_h = (1-y-y Q_h)/(1-x-y).                                  (16)

Now y+y Q_h counts exactly the [inverse stopping words](mass-kernel-launch.md#the-finite-stopping-words)
through h, including a final separator, a site never positive
during 0 through h. The singleton zero gives y. Each positive-mass
word has n+1-D_h sites, giving y Q_h.

For m>0 the coefficient of x^n y^m in -log(1-x-y) is
binom(n+m-1,n)/m, counting all labelled ring words divided by m.
Similarly -log(1-y-y Q_h) counts the ones having a separator,
divided by m. Indeed cut just after each separator. These sites
have zero outgoing flux at every tick before h, so the pieces are
exact stopping words, and conversely any circular concatenation
works. For k separators the coefficient in the kth power counts
words with a separator at m-1. By rotation this is k/m of the
labelled count. Division by k supplies the logarithm. Taking
the difference and then subtracting the horizon h-1 result proves
(15) by F_h/F_(h-1)=1+L_h(xy,1/y).

For the marked identity, keep just the stopping words through h-1
whose final zero turns positive at h. Call their series R_h(x,y).
The final zero turns positive exactly when its left neighbor has
at least two particles at h-1. A singleton zero cannot turn positive
when preceded by another separator. Thus the same cutting argument
at the k last sites gives

    log(1+L_h(xy,1/y)) = -log(1-R_h(x,y)),
    L_h(xy,1/y) = R_h(x,y) + R_h(x,y)^2 + ... .                 (17)

There is no m=0 term on either side. An ordered nonempty list of
these words is exactly a ring word with m-1 marked last. This
proves the second identity. Each piece has size at most its mass
because the final activation requires advancing one site beyond
the previous maximum in an isolated Catalan row. Equivalently
m<=n follows from the launch identity and nonnegativity.

The [direct check](peak_gap_moments_test.py) enumerates rings of
mass n through eight on 1 through n+1 sites and follows the
[ring dynamics](peak_gap_moments.py) to activation or repetition.
It compares marked words against launches by wait, mass and
site count, and verifies (17) from the uniquely last words.

### Ties and a pointwise upper bound

At the critical weights, ties among the last sites of a large
ring cost more than any fixed power of its mass. More precisely,

    sum_(n>=r,m,h>=1) 2^(-n-m) (B_h(n,m)-C_h(n,m)/m)
        <= C exp(-c log² r)                                    (18)

for absolute positive c,C. One may replace the parenthesis by
the number of labelled ring words with H=h and at least two
last sites, at the price of changing the constants. Indeed a
word with k last sites contributes (k-1)/m after averaging over
rotations. Multiply the bound at each n by n and sum.

To prove (18) put r_h=R_h(1/2,1/2)=b_h/(1+b_h), where b_h is
as in the proof of (13). Thus r_h<=3/8, and for large h it is
at most h^(-3/4). At the series level (17) shows that the
difference counts lists of k>=2 pieces with factor 1-1/k.
So all terms with h>J together cost O(J^(-1/2)), by summing
r_h²/(1-r_h). Over all h the part with k>K costs O((3/8)^K)
by summability of r_h².

In a list of total mass at least r with k<=K at least one piece
has mass at least r/K. Such a piece is an inverse stopping word
through h-1. Its total weight is bounded by

    Pr(N_(h-1)>=r/K)/2 <= C h exp(-c log²(r/K))

by [the finite-horizon tail](mass-kernel-launch.md#subpolynomial-moments-at-finite-horizons).
The other k-1 pieces cost at most r_h^(k-1), with k possible
positions for the large piece. Sum over k and h<=J to get
O(J² exp(-c log²(r/K))). Choose K=ceil(log² r) and
J=ceil(exp(c' log² r)) with c' sufficiently small, enlarging
the final constant for small r. This proves (18).

In particular, at mass n and slack d, put m=n-d>=1 and write
g_(n,d) for the probability of a record at that cut with that
slack. From (15) and (18),

    g_(n,d) = 2^(-n-m) # {ring words of mass n on m sites
                              with 0<H<infinity} / m + e_(n,d),

    0 <= e_(n,d),    sum_(n>=r,d>=0) e_(n,d) <= C exp(-c log² r).

Bounding the count by binom(n+m-1,n) gives the joint bound

    g_(n,d) <= Pr(Z_n=d)/n + e_(n,d).                          (19)

Here Z is the **unrestricted** geometric walk, since its n gaps
must sum to m. Thus in either marginal of (13) we have the
pointwise bound l_k<=1/k+C exp(-c log² k). For width just sum
(19) over d. For slack d>=1, sum the main term over n=d+m,
m>=1. Even including m=0 this sum is 1/d. Indeed it is the
coefficient of v^d in

    -log(1-v/2-1/(2v)) = log 2 - log(1-v) - log(1-1/v)

on the unit circle, interpreted by a radial limit in the
original nonnegative series. More directly, sum first with
weight s^(n+m) for 0<s<1. Set u=s/(1+sqrt(1-s²)) and factor
1-s(v+1/v)/2=(1-uv)(1-u/v)/(1+u²). The coefficient is
u^d/d and increases to 1/d. The errors in this marginal have
n>d, so (18) controls their sum as well.

## A sorted factorization of every erodible row

At equal mass and site count the ring identity gives a factorization
of the **actual finite words**. Use closed inverse sweeps I. Write
a_i for the first time site i is positive, starting at time zero,
H=max_i a_i and T=a_(n-1). For a nonempty Catalan row, H is finite
exactly on the [erodible class](periodic-contact-transfer.md).
Indeed a permanently empty site precludes zero minimum surplus just
before it, and every nonempty shielded prefix ends in a permanent
zero. Taking I or A traverses the same finite cycle.

Call a block of height h a Catalan row whose terminal site is the
unique last site to turn positive, at finite time h. The only block
of height zero is (1). Then

* Every erodible row is a unique concatenation of blocks with
  weakly **decreasing** heights. All such concatenations work.
* The block ends are precisely the weak records of a_i scanned
  from right to left. The first and last heights are H and T.
* Every block evolves independently up to **and including** its
  terminal activation time. At that time it has terminal one.

For example, (2,1,1,0,5,0,0,0,0) splits into (2,1,1,0) of
height five followed by (5,0,0,0,0) of height four.

### Proof

Split just after the **leftmost** index attaining H. Up to H
the two parts evolve as closed rows since the separating site
is zero at all ticks used as inputs. This includes the case H=0
with no ticks. In each part all sites have now been occupied
at least once. Every such isolated word has at least as much
mass as length and meets every Catalan prefix inequality. Indeed
the first prefix deficit would be a zero after a balanced Catalan
word or a leading zero. That zero is permanent since the balanced
word can never send mass to its right. The total mass equals
the total length, so both parts are balanced individually.

The prefix is a block by the leftmost choice. Recurse on the
suffix, whose activation times are unchanged by isolation, to
obtain the stated ordering and record positions. Conversely,
given a sorted list, each block has zero flux from its preceding
block and zero outgoing flux at its right boundary during all
ticks before its own deadline. Thus each records exactly its
isolated first times. This proves existence and uniqueness,
including ties. The terminal activation gives one by the
Catalan condition.

### Counting two cutoffs

Write D_h(t)=t/A_h(t,0), a polynomial of degree at most h+1,
and D_(-1)=1. For 0<=u<=v,

    1 + sum_(erodible x with u<=T<=H<=v) t^|x| = D_(u-1)/D_v.  (20)

In fact the blocks of positive height h have the series
R_h from (17) restricted to equal mass and length. When the
terminal site is last, closing the ring adds no current before
the activation tick. Conversely a ring with unique last site
at its end gives a Catalan block by the same prefix test.
The contribution of height h including an empty list is
1+L_h(t,0)=D_(h-1)/D_h. For height zero use 1/(1-t).
Multiply in descending order to get (20).

In particular, for E_n erodible rows of length n and E_0=1,

    sum_(n>=0) E_n t^n = 1 / D_infinity(t)
        = exp(sum_(n>=1) t^n C(n)/n),

where C(n) counts labelled rings of mass and length n with no
permanent zero, including the all-one word. The last equality
is (15) with the height-zero factor included. All series limits
are coefficientwise. The [checks](peak_gap_moments_test.py)
factor and reassemble all erodible words through length nine
and compare (20) to the independent forward contact calculation.

This decomposition requires the first activation times. It gives
no bound on their evaluation cost. A packed root R_n itself is
one block of height n-1, and its later phases can have very large
block heights.
