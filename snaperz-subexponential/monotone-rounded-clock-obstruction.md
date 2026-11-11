# Monotonicity obstructs compact rounded linear clocks

**Result.** Let p be the canonical period. A linear model that approximates
cumulative positive root returns with uniform absolute error epsilon<1/2
on times 0 through 2p-1 obeys

    D (1+2 epsilon+2 V_minus) >= p (1-2 epsilon),             (1)

where D is its linear feature dimension and V_minus is its total downward
variation on that interval. No positivity of the matrix, periodicity of
the latent state, or correctness outside the canonical orbit is assumed.

If the unrounded prediction is monotone, V_minus=0. At error at most 1/4,
the bound becomes D>=p/3. More generally, for a fixed margin below 1/2,
subexponential D and subexponential V_minus imply that literal canonical
simulation is already subexponential. Fixed-degree polynomial readouts
inherit the same conclusion after lifting their monomials.

This extends the [previous error-budget bound](approximate-linear-counting.md)
to an important modeling constraint. The earlier rounded Fourier escape
has small pointwise cumulative error but substantial downward variation.
Forcing the raw predictor to be monotone would remove that escape. This
does **not** exclude nonmonotone raw outputs that become monotone after
rounding, nonlinear running-maximum readouts, or arbitrary counters.

There is also an essential precision qualification: exact rounding alone,
with no fixed margin, does not imply D=Omega(p). A one-state geometric
absorption clock can have a cumulative distribution that rounds to the
correct first-hit step for any supplied p. Its margin shrinks as 1/p.
That construction supplies p through its transition probability; it is
not a Snaperz period-discovery algorithm or a recurrent root counter.

The subsequent [positive recurrent construction](positive-rounded-counter.md)
closes that control's first-hit limitation. With p supplied, O(log p)
positive Markov reward states give a monotone raw expectation starting
exactly at zero that rounds to floor(t/p) for every integer time.
Certified rational evaluation takes polynomial bit work in log p+log t.
Its margin is at least 1/(4p), so it does not contradict the fixed-margin
bound below. A period constructor from n remains absent.

## 1. The finite-horizon variation theorem

Use the cumulative positive-return count

    N_t = #{1<=s<=t : A^s R=R} = floor(t/p).

This differs by a fixed shift and additive constant from the initial-root
convention in the preceding note. On 0<=t<=2p-1 it is zero before p and
one from p onward.

This interval fits the preceding model target's Catalan horizon for all
n>=4. The established [joint root-color domain](root-terminal-observation.md#4-exact-finite-audits-and-classification)
contains the canonical orbit and has C_(n-2)+4 C_(n-3) states. The Catalan
ratios C_(m+1)/C_m=(4m+2)/(m+2) increase with m. Thus, for n>=4,
C_(n-2)>=2 C_(n-3) and C_n>=7 C_(n-2), giving

    p_n <= C_(n-2)+4 C_(n-3) <= (3/7) C_n < C_n/2.

Consequently 2p_n-1<C_n. Widths one through three are finite exceptions,
not an asymptotic restriction. This constant-factor upper bound is used
only to match horizons, not as a subexponential period bound.

Suppose z_t=M^t z_0 in R^D and g_t=w z_t satisfies

    |g_t-N_t| <= epsilon < 1/2,    0<=t<=2p-1.                (2)

Count a constant coordinate in D if the output or update is affine.
Set

    f_t = g_t-g_(t-1),  1<=t<=2p-1,
    c = f_p >= 1-2 epsilon > 0,
    V_minus = sum_t max(0,-f_t),
    W = sum_t |f_t| = g_(2p-1)-g_0+2 V_minus.

The last equality is a telescoping identity, and (2) implies

    W <= 1+2 epsilon+2 V_minus.                            (3)

Form the p-by-p matrix K_(i,j)=f_(p+i-j), for 0<=i,j<p. Since

    f_t = w(M-I) M^(t-1) z_0,

K factors through R^D using only nonnegative matrix powers. Consequently
rank K<=D. Its diagonal is constantly c. Each column is a subinterval
of the f sequence, so its absolute column sum is at most W. Every
eigenvalue has absolute value at most W; the number of nonzero
eigenvalues, with algebraic multiplicity, is at most rank K. Therefore

    p c = trace K <= rank(K) W <= D W.                     (4)

Combining (3), (4), and c>=1-2 epsilon proves (1). This is the trace
argument from the preceding note, with the error budget now supplied by
the cumulative approximation and its downward variation. It does not
invoke a new general matrix-rank theorem.

### Consequences and tighter normalizations

For a monotone prediction, (1) gives

    D >= p (1-2 epsilon)/(1+2 epsilon).                    (5)

If g_0=0 exactly, replace the denominator by 1+epsilon. If the monotone
curve also lies in [0,1] throughout this interval, its variation is at
most one and D>=p(1-2 epsilon). In particular, a normalized first-hit
cumulative distribution with error at most 1/4 requires at least p/2
linear dimensions in its increment model.

There is a stronger small-error threshold. Each off-diagonal column sum
of K is at most W-c. If W<2c, then K is strictly diagonally dominant
and invertible, so D>=p. For a monotone curve, epsilon<1/6 suffices;
with g_0=0, epsilon<1/5 suffices. For a normalized absorption CDF,
epsilon<1/4 gives the full d>=p bound in its increment model. The
inequalities are strict; the boundary values are not asserted here.

For an affine d-variable model with a degree-r polynomial cumulative
readout, the monomials through degree r evolve linearly. Substitute
binom(d+r,r) for D in (1). For fixed r, epsilon<=1/2-gamma with fixed
gamma>0, and d,V_minus=exp(o(n)), equation (1) gives p_n=exp(o(n)).
The ordinary O(n p_n)-gate counter is then already subexponential.
The argument is unconditional and does not assert exponential growth
of the actual canonical periods.

More generally the same consequence holds if the inverse margin
1/(1-2 epsilon) is subexponential. A margin of order 1/p falls outside
that conclusion when p is not subexponential.

## 2. How much nonmonotonicity must a compact model retain?

Rearranging (1) gives

    V_minus >= max(0, (p(1-2 epsilon)/D - 1-2 epsilon)/2).   (6)

At epsilon=1/4 this is max(0,p/(4D)-3/4). A model with D=poly(n)
and a long period must make many small downward excursions. Each one
can fit inside the pointwise error band, while their total variation
is large. A loss function that suppresses their *total* variation is
therefore incompatible with that particular compression mechanism.

Requiring only that the rounded integer predictions be monotone is
different. The Fourier control already has that property on its
verified residues. Taking a running maximum or clipping derivatives
could also repair monotonicity, but those operations need not preserve
linear latent evolution with a linear or fixed-degree polynomial
readout. They are outside (1).

The theorem concerns the raw cumulative root counter. It is not a
lower bound on a filter's classification error, the number of sampled
training states, or the size of arbitrary nonlinear neural networks.

## 3. Probabilistic clocks and a known hitting-time bound

For a homogeneous finite Markov clock with d nonabsorbing states, let Q
be its substochastic transition matrix, alpha its initial subdistribution,
and b=1-Q1 its exit probabilities. Its absorption probabilities are

    f_t = alpha Q^(t-1) b,   t>=1,
    sum_t f_t <= 1.

Nontermination is allowed. Applying (4) with W<=1 directly proves

    Pr[T=t] <= d/t.                                        (7)

Random initial states do not change the argument. Arbitrary real
transition probabilities, feedback, and self-loops are allowed. To
place probability at least s on the exact desired time p requires
d>=s p. A fixed number of independent attempts does not remove this
state-count cost: the probability that any of R attempts hits exactly
p is at most R d/p. A succinct encoding of exponentially many Markov
states is outside an explicit d-state construction bound.

This concentration phenomenon is established literature, not a new
general hitting-time theorem. Norris, Peres and Zhai,
["Surprise probabilities in Markov chains", Proposition 1.1](https://arxiv.org/pdf/1408.0822#page=2),
give an n/t bound in terms of the total number of states. The trace
argument here counts the nonabsorbing linear dimension and provides
a short proof for the absorption interface needed in this research.
Their stronger reversible-chain and simple-graph results are not needed.

If F(t)=Pr[T<=t] approximates [t>=p] with error epsilon, then
f_p=F(p)-F(p-1)>=1-2 epsilon. Equation (7) gives

    d >= (1-2 epsilon) p.                                  (8)

This rules out a small, constant-accuracy probabilistic first-hit clock
as the source of the rounded cumulative representation. Expected
absorption time is a different interface: a one-state geometric clock
can have mean p by setting its exit probability to 1/p. That encodes
the supplied answer and does not concentrate absorption at time p.

## 4. A sharp distinction: rounding with a shrinking margin

Fix a supplied integer p>=1 and put

    q = 2^(-1/(p-1/2)),   F(t)=1-q^t,   t>=0.

This is the cumulative distribution of a one-state geometric clock.
Because q^(p-1)>1/2>q^p, rounding F(t) gives [t>=p] at **every** integer
time. The uniform error is nevertheless

    epsilon_p = max(1-q^(p-1), q^p) < 1/2,
    1-2 epsilon_p = Theta(1/p).

The last estimate follows by writing
q^(p-1)=(1/2) exp(log(2)/(2p-1)) and
q^p=(1/2) exp(-log(2)/(2p-1)). It is consistent with (8).
Thus strict error below 1/2 without a margin bound is insufficient for
an Omega(p) dimension conclusion.

Finite rational transition probabilities also supply controls. Choose
any rational q strictly between
2^(-1/(p-1)) and 2^(-1/p) when p>=2. The interval has width Theta(1/p^2),
so O(log p) fractional bits suffice to specify such a q. For p=1 any
0<q<1/2 works. The finite audit chooses a dyadic q near the midpoint
parameter above and verifies q^(p-1)>1/2>q^p with exact integer powers.
The floating-point proposal is not used as the certificate. The large
integers in that finite verification are charged; the audit is not a
fast synthesis algorithm for an unknown period.

The clock only represents the **first-hit step**. It does not represent
floor(t/p) through indefinitely many returns. Nonlinear readouts,
external periodic resets, and time-dependent transition probabilities
would change the model and must be charged separately.

## 5. Research decision

Keep rounded cumulative models as an open route, but do not impose raw
monotonicity or a subexponential total downward-variation budget while
expecting a smaller asymptotic class than literal simulation. Natural
positive Markov/CDF constructions face the stronger bound (8).

A surviving learned linear counter needs either substantial signed
variation, a shrinking rounding margin with its precision costs proved,
or a richer nonlinear readout. It still needs a uniform constructor
from n, fast random-time evaluation, and terminal-section parity. None
of those obligations is supplied by the known-period controls here.
No general Snaperz subexponential counting algorithm is established.

## 6. Verification and paid controls

The [implementation](monotone_rounded_clock.py) and
[eight focused tests](test_monotone_rounded_clock.py) use exact fractions
for the variation and stochastic calculations. All error choices from
{-1/4,0,1/4} on horizons through 2p with p<=3 are compared against
independent exact matrix ranks. Tests also cover the strict full-rank
thresholds, the required-variation formula, absorbing paths, feedback,
and nontermination. Independent path enumeration checks the Markov
probability calculation on small chains.

The [audit](monotone_rounded_clock_audit.py) and
[saved results](results/monotone-rounded-clock.json) check 9728 absorption
probabilities across 304 chains and initial distributions with at most
two nonabsorbing states and transition probabilities on the thirds grid.
Sixteen deterministic delays attain d/t=1 at t=d. The aggregate exact
stochastic calculation, including those delays, uses 97840 scalar
products. Sixty-nine geometric controls, through supplied period 2048,
have their precise rounding cutoff verified by integer powers. The
largest numerator and denominator sizes are recorded for each control.

For the prior supplied-period Fourier control, reinterpret the finite
floating-point outputs as exact binary rationals and apply a running
maximum to those samples. The original numerical model has dimension
465 at period 2048. Its sampled cumulative curve has downward variation
99.830005 across the two-period diagnostic interval. The running maximum
preserves the observed maximum error 0.215654 and makes the curve
monotone. Equation (5) then requires at least 814 linear features for
any model satisfying that repaired trace's error bound and monotonicity.
The repair is a nonlinear operation; the result does not contradict
the original Fourier model. The finite binary-rational diagnostic is
exact, but the underlying real Fourier trajectory is not certified by
interval arithmetic in this experiment.

Canonical examples reuse the earlier paid and verified period audit:
at widths 16, 35 and 50 the quarter-error monotone bounds are respectively
156, 67221 and 146608 features. Eighth-error monotone models require
the full respective periods 466, 201661 and 439822. These are arithmetic
consequences of supplied reference periods, not newly computed periods.
The source artifact is hashed and all reused inputs are labeled.

```sh
python -m pytest -q test_monotone_rounded_clock.py test_approximate_linear_counting.py
python monotone_rounded_clock_audit.py
```
