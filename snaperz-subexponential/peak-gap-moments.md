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
