# A compact positive clock can round every repeated return

**Result.** Given a positive integer p, one can construct a homogeneous
finite Markov reward model with O(log(p+1)) states and rational parameters
of O(log(p+1)) bits whose expected cumulative reward g_t satisfies

    g_0=0,   g_(t+1)>=g_t>=0,
    round(g_t)=floor(t/p) for every integer t>=0.             (1)

Its distance from every rounding threshold is at least 1/(4p).
There are no external resets, time-dependent transition probabilities,
signed rewards, or oscillatory rotation coefficients. A certified
fixed-point evaluator computes the rounded result at a supplied time t
in polynomial bit work in log(p+1)+log(t+1). It does not expand rational
denominators of size proportional to t.

This closes a representation question left by the
[monotone-clock obstruction](monotone-rounded-clock-obstruction.md): its
shrinking-margin escape can support repeated returns, positive raw
outputs, and exact initialization, not just a one-time threshold.
The fixed-margin obstruction remains correct.

**The period p is an input.** This is a positive control delimiting that
obstruction, not an algorithm for obtaining p_n from n. Integer division
already evaluates floor(t/p) more simply once p is known. The construction
shows that positivity, monotonicity, recurrence, and rational finite
precision do not themselves force a large clock representation when
the margin may shrink as 1/p. No terminal-section count is constructed.

## 1. A delayed positive reward process

Put mu=(p-1)/2. Let T be a nonnegative integer activation time with

    E T = mu,   E[(T-(p-1))_+] <= 1/4.                    (2)

Once activated, the process remains in an active state. At each step
from that state it emits a unit reward with probability 1/p; otherwise
it emits zero. Before activation it emits zero. All transition and
reward rules are fixed in time. Define g_t as the expected number of
rewards in the first t steps. With activation at time T, there are
(t-T)_+ active steps, so

    g_t = E[(t-T)_+]/p
        = (t-mu+e_t)/p,   e_t=E[(T-t)_+].                  (3)

The sequence is nonnegative, starts at zero, and is nondecreasing.
Also e_t>=0 and e_t decreases with t. At the beginning of a return
block, for k>=0,

    g_(kp) >= k-mu/p = k-1/2+1/(2p).

At its end, (2) gives

    g_(kp+p-1) <= k+mu/p+1/(4p)
                 = k+1/2-1/(4p).

Monotonicity bounds every intermediate g_t between these endpoints.
This proves (1), with the stated threshold margin. The assertion is
about the **expected** cumulative reward. A single simulated sample
path need not count root returns correctly.

## 2. Constructing the activation time

For p<=128, let T be supported on floor(mu) and ceil(mu), with the
unique weights giving mean mu. These are either a deterministic time
or two adjacent times of equal probability. The support is at most
p-1, so the second quantity in (2) is zero. A deterministic countdown
with a randomized initial phase realizes this distribution using at
most 64 transient states. For p=1 activation is immediate.

For p>128, set

    k=ceil(log2 p),   d=5k,   r=2d/(p-1),   q=1-r.

Then 0<r<=1: for k>=8, p-1>=2^(k-1)>=10k. Use d successive phases.
At each step, advance one phase with probability r and stay with
probability q; leaving the last phase activates the process. Thus T
is a sum of d independent geometric variables on {1,2,...}, and

    E T = d/r = mu.

Here is an explicit tail certificate requiring no long simulation.
For z=1/(1-r/2)>1, a geometric phase G has

    E z^G = r z/(1-q z) = 2.

Independence gives E z^T=2^d. Markov's inequality and a geometric sum
give, for the integer H=p-1=2mu,

    E[(T-H)_+] = sum_(s=H+1)^infinity Pr[T>=s]
        <= 2^d z^(-H)/(z-1)
        <= (p-1)/d * (2/e)^d
        <  (p-1)/d * (3/4)^d =: eta_p.                    (4)

The middle inequality uses 1-r/2<=exp(-r/2) and
1/(z-1)=(2-r)/r<=2/r. The final strict inequality follows from e>8/3.
Since (3/4)^5<1/4 and 2^k>=p,

    eta_p <= (p-1)/(d p^2) < 1/4.

This proves (2) uniformly. The rational certificate eta_p has only
O(log p) bits: its exponent is d=O(log p), not p. The process has d
transient phases and one active state. Appending the cumulative reward
coordinate yields a linear expectation model of dimension d+2. The
small-p branch likewise has O(log(p+1)) states with a uniform constant.

For all t the uniform error is bounded by

    |g_t-floor(t/p)| <= 1/2-(1/2-eta_p)/p,

with eta_p=0 for the small-p branch. The error approaches 1/2 with p;
this is exactly the assumption avoided in the fixed-margin lower bound.

## 3. Efficient certified evaluation at a large binary time

Let S be the d-by-d matrix that advances one transient phase. The
transient transition matrix is Q=qI+rS, with S^d=0. Consequently

    Q^t = a_0 I + ... + a_(d-1) S^(d-1),
    (a_0,...,a_(d-1)) = (q+rX)^t mod X^d.                 (5)

The coefficients are nonnegative and sum to at most one. The remaining
mean activation time from phase i is h_i=(d-i)/r. If alpha is the
initial transient distribution, then

    e_t = alpha Q^t h = sum_j a_j w_j,
    w_j = alpha S^j h,   0<=w_j<=mu.                     (6)

For the small-p countdown branch use r=1 and its one- or two-point
initial distribution. Equations (5)-(6) still hold, including the
initial probability already in the active state.

Compute (5) by binary powering of truncated polynomials, with every
coefficient rounded **down** to a dyadic grid of denominator B=2^b.
All stored coefficient vectors remain nonnegative, have sum at most
one, and are entrywise lower bounds on the exact vectors they represent.
A rounded multiplication adds at most d/B to the l1 error. Multiplying
two substochastic coefficient vectors adds their previous l1 errors:
their l1 norms are at most one and truncated multiplication cannot
increase that norm. Starting from a rounded base and an exact identity,
the final error is at most

    (2t-1)d/B,   t>=1.                                    (7)

This follows by assigning at most d/B to each of the t base copies and
t-1 internal multiplications in the expanded product tree; binary
sharing avoids executing that tree. The implementation also propagates
the error bound during its O(log t) actual multiplications.

It follows from (6) that the computed e_low obeys

    e_low <= e_t <= e_low + (2t-1)d mu/B.

Choose B>32(2t+1)d(p+1). Since mu<p/2, the width of this interval is
less than 1/64. Equation (3) then encloses g_t in a rational interval
of width less than 1/(64p), well inside the 1/(4p) rounding margin.
Round both endpoints; their integers agree. Time zero and p=1 are
handled exactly.

The required precision is

    b=O(log(p+1)+log(t+1)+log(d+1)).

Each polynomial product uses at most d(d+1)/2 integer scalar products;
there are O(log(t+1)) products. All operands have polynomial bit length
in log p+log t. Thus this is a polynomial bit-cost evaluation, with an
explicit precision bound and no linear-in-t rational denominator.
The initial parameters, tail certificate, residual weights, construction
cost, evaluation cap, and actual arithmetic counts are all charged.

## 4. The shrinking margin is nearly optimal for this mechanism

Every activation model above has e_t->0, so

    g_t = t/p - (p-1)/(2p) + o(1).

More generally, suppose a sequence has g_t=t/p+beta+o(1), and uniformly
approximates floor(t/p) with error at most epsilon. Along t=kp and
t=kp+p-1 respectively, the limiting errors are beta and beta+(p-1)/p.
Their difference gives

    epsilon >= (p-1)/(2p).

Thus no asymptotically affine raw predictor can have a rounding margin
larger than 1/(2p). Our positive construction has margin at least
1/(4p), within a factor two, and the certificate (4) is much closer
for large p. Persistent periodic corrections or nonlinear readouts
fall outside this asymptotically affine restriction.

There is an even simpler unrestricted positive control: the affine
formula (t-(p-1)/2)/p rounds to floor(t/p) exactly. It starts below zero
when p>1. The stochastic construction establishes that requiring a
nonnegative monotone raw count starting exactly at zero also permits
compact recurrence and certified evaluation with a shrinking margin.

## 5. Research consequence

Do not try to rule out every small rounded positive clock using only
state count, monotonicity, initialization, or rational bit precision.
The construction satisfies all four conditions with a supplied p.
The real unresolved obligation is deriving the parameters from n
without already supplying p_n or enumerating its orbit. In particular,
the reward rate 1/p directly contains the answer in this control.

Fitting this family after obtaining training periods is therefore not
itself a discovery mechanism. Every positive p admits the same compact
construction, and reading the reciprocal reward rate recovers that p.
Constructing these particular parameters from n is already equivalent
to computing p_n, up to polynomial arithmetic overhead. A useful next
step needs a Snaperz-specific identity or independently derived model
whose parameters can be constructed without that input.

In particular, **every** sequence of integers 1<=p_n<4^n admits such
polynomial-size clocks nonuniformly, since log p_n=O(n). This says
nothing about the complexity of computing that sequence: the model
parameters supply its n-th answer. Compact fitted clocks alone cannot
distinguish an easy period sequence from a difficult one.

This mechanism neither learns canonical membership nor computes the
terminal-section visit parity. It narrows the possible representation
obstructions; it does not establish the requested Snaperz counting
algorithm or a general impossibility theorem.

## 6. Verification and explicit costs

The [implementation](positive_rounded_counter.py) uses integers and exact
fractions throughout, including the dyadic enclosures. The
[seven focused tests](test_positive_rounded_counter.py) compare those
enclosures with an independently evolved Markov reward distribution;
verify initialization, monotonicity, and rounding for complete small
traces; independently check downward-rounded convolution; and check
large binary times, invalid inputs, and construction/evaluation caps.
The exact reference evolution is only a verification control and is
not used by the fast evaluator.

The [audit](positive_rounded_counter_audit.py) and
[saved results](results/positive-rounded-counter.json) contain fifteen
construction controls through p=2^256 and 107 certified evaluations.
The two largest construction periods are not evaluated under the
default arithmetic cap. Every query's interval endpoints round to the
same integer and agree with independent integer division by the supplied
period. The largest time has 4097 bits; maximum dyadic precision is
4116 bits. The evaluator uses 6481 truncated polynomial products,
1871288 nonzero integer scalar products, and 500771 coefficient roundings
across the recorded queries, with zero literal model time steps.

At p=257 and t=2^128+17, the unexpanded constant coefficient is
(83/128)^t. Its exact reduced denominator would have 7t+1 bits. The
audit records that analytical size without allocating the denominator;
the certified dyadic evaluation instead uses precision logarithmic in t.
This is the arithmetic distinction needed for the claimed evaluation cost.

Four canonical controls explicitly reuse periods from the previous paid
orbit audit. For example, periods 466, 201661 and 439822 at widths
16, 35 and 50 give expectation-model dimensions 47, 92 and 97. These
examples do not discover their periods and do not compute terminal
parity. The source artifact is hashed and each input is labeled as
supplied. Direct small-width tests also obtain their supplied periods
from the independent physical reference simulator.

```sh
python -m pytest -q test_positive_rounded_counter.py
python positive_rounded_counter_audit.py
```
