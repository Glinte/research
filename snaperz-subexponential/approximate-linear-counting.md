# Approximate linear clocks: total error matters more than pointwise error

**Result.** Allowing prediction error does not rescue a linear root detector
whose total absolute false-positive weight is small. For a canonical period
p, a d-dimensional linear model with root output c != 0 and false weight B
on each length-p window around that return satisfies

    d >= p |c| / (|c| + B).                                  (1)

If B < |c|, the stronger bound d >= p holds. Thus subexponential explicit
dimension and subexponential B/|c| already imply a subexponential literal
orbit count. This is an unconditional extension of the
[exact linear-model obstruction](linear-orbit-obstruction.md). It does not
assume exponential growth of p_n or ETH.

There is an essential limitation: a signed approximate **cumulative**
counter can evade this bound. Given p in advance, a randomized real linear
model of dimension O(log^3(p)/epsilon^2), for fixed failure probability,
approximates every cumulative root count within epsilon < 1/2. Rounding
then gives every count exactly. The construction below charges its inputs
and exposes why it is not a Snaperz algorithm: its coefficients already
contain the unknown period. It also has no terminal-section readout.

These statements concern root detection and counting along the canonical
trajectory. They do not exclude nonlinear orbit-membership filters,
probabilistic certificate checking, or arbitrary learned state encoders.

The [monotonicity follow-up](monotone-rounded-clock-obstruction.md) now
limits the rounded-cumulative escape. If its unrounded prediction is
monotone and has error at most 1/4, its linear dimension is at least p/3;
error below 1/6 forces the full p. More generally the model must pay
in dimension or accumulated downward variation. The sparse Fourier
construction escapes through signed fluctuations. Exact rounding with
a margin that shrinks as 1/p remains a separate possibility, illustrated
by a one-state geometric first-hit clock with the desired period supplied.

## 1. A finite-horizon bound without exact periodicity

Let z_t=M^t z_0 in C^d and let f_t=w z_t. Only times 1 through 2p-1
are used. An affine model may be homogenized with one extra coordinate.
No periodicity of z or f, and no model behavior off the canonical orbit,
is assumed. The target root marker in this interval is one at t=p and
zero elsewhere.

Write c=f_p and define

    B = max_(0<=j<p) sum_(0<=i<p, i!=j) |f_(p+i-j)|.             (2)

The larger quantity sum_(1<=t<2p, t!=p) |f_t| is also a valid upper bound
for B. A small average error on unrelated sampled states is not such a
bound. Set K_(i,j)=f_(p+i-j). Then

    K_(i,j) = (w M^i) (M^(p-j) z_0),

so rank K <= d. The diagonal entries all equal c, and every column has
absolute sum at most |c|+B. Every eigenvalue therefore has absolute value
at most |c|+B. There are at most rank K nonzero eigenvalues, counting
algebraic multiplicity. Taking the trace gives

    p |c| = |trace K| <= rank(K) (|c|+B),

which proves (1). If B<|c|, write K=cI+E with ||E||_1<|c|.
The convergent geometric inverse of I+E/c proves that K is invertible.
Hence d>=p in this stronger regime.

This proof permits arbitrary signs and complex coefficients; absolute
weight controls cancellation. If the outputs away from the root are
nonnegative, B is simply their accumulated false-positive output.

If the total absolute prediction error on times 1 through 2p-1 is less
than one, put a=|f_p-1|. Then B<1-a<=|c|, giving d>=p. In particular,
a certificate that justifies rounding a sum by bounding its total
absolute error below 1/2 cannot provide a smaller linear root detector
on this whole interval. This is a sufficient error-budget interface,
not a claim that exact counting requires such a certificate.

For a polynomial readout of degree D on an affine d-variable latent
model, substitute binom(d+D,D) for d in (1). Monomials through degree D
form an invariant linear space, exactly as in the earlier theorem.
For fixed D, subexponential d and subexponential B/|c| imply
p=exp(o(n)). Thus this approximate model class cannot change the
subexponential classification of direct simulation.

### A sharp positive control

For any q dividing p, take a q-state cyclic shift with

    f_t = [q divides t].

This linear model has dimension q, c=1 and B=p/q-1. Equality holds in
(1). Its false returns are precisely what buys the smaller dimension.
The case q=1 is the constant predictor: perfect recall, p-1 false
returns in every length-p window, and one latent dimension.

Uniform pointwise accuracy has a different consequence. If
|f_t|<=epsilon away from p, the trace/Frobenius inequality also gives

    d >= p |c|^2 / (|c|^2 + (p-1) epsilon^2).                   (3)

Indeed |trace K|<=sqrt(rank K) ||K||_F. Constant epsilon does not imply
dimension proportional to p through either bound. Small pointwise
errors can accumulate over the unknown long orbit.

## 2. Why rounded cumulative outputs are outside the obstruction

The cumulative root count is

    C_t = #{0<=s<t : p divides s} = ceil(t/p),  t>=0.

Write C_t=t/p+q_(t mod p), where q_0=0 and q_r=(p-r)/p for 1<=r<p.
For p>=2 the exact discrete Fourier coefficients of q are

    a_0 = (p-1)/(2p),
    a_k = z_k / (p(1-z_k)),   z_k=exp(-2 pi i k/p),  1<=k<p.

This follows by summing the geometric progression and its derivative.
In particular

    |a_k| = 1/(2p sin(pi k/p)) <= 1/(4 min(k,p-k)).              (4)

There is a sampling distribution that requires no length-p coefficient
table. Put J=1+floor(log2(floor(p/2))). Divide the nonzero frequencies
into J bands according to

    2^j <= min(k,p-k) < 2^(j+1).

Choose a band uniformly, then a frequency uniformly inside that band.
If the band has N_j frequencies, the sampling probability is
pi_k=1/(J N_j). Since N_j<=2^(j+1), (4) gives

    |a_k/pi_k| <= J/2.

For m independent samples k_l, define

    qhat_t = a_0 + (1/m) sum_l Re[(a_(k_l)/pi_(k_l))
                                      exp(2 pi i k_l t/p)].     (5)

Each summand is unbiased for q_t-a_0 and lies in [-J/2,J/2]. The
bounded-variable exponential-moment estimate gives

    Pr[|qhat_t-q_t| >= epsilon] <=
        2 exp(-2m epsilon^2/J^2).

For completeness, a centered variable supported in an interval of length
J has moment generating function at most exp(lambda^2 J^2/8).
Multiply this bound for the independent samples, apply Markov's
inequality to their sum, and minimize in lambda; apply the same argument
to the negative sum. A union bound over p residues therefore proves

    Pr[max_t |qhat_t-q_t| >= epsilon] <=
        2p exp(-2m epsilon^2/J^2).                              (6)

It suffices that m >= J^2 log(2p/eta)/(2 epsilon^2). The conclusion
then holds simultaneously for every integer time, since both residuals
are p-periodic. Each sampled frequency uses two real rotation
coordinates; a constant and a drift coordinate supply t/p+a_0.
The real linear dimension is at most 2m+2. Repeated frequencies can be
combined but are not needed for the bound.

For epsilon<1/2, rounding t/p+qhat_t gives C_t at every t. This is a
nonpolynomial final readout. The differentiated signal

    fhat_t = (t+1)/p+qhat_(t+1) - (t/p+qhat_t)

approximates individual root visits, but its errors have correlated
signs. Their signed sum telescopes. Neither (6) nor rounding gives a
small sum of their absolute values, as required by Section 1. The
counter is thus a concrete escape from extending the exact rank bound
to every rounded approximate linear model.

### Construction and arithmetic costs

This construction is explicitly **given p**, rather than discovering it
from n or from a supplied physical state. Sampling each frequency uses
O(log p) random bits in expectation with exact rejection sampling for
uniform integers. Coefficients have compact trigonometric descriptions.
There are O(log^2(p) log(p/eta)/epsilon^2) samples; no canonical states,
period-length Fourier transform, or training lap are required *after p
has been supplied*. Of course C_t can then be computed more simply by
integer division. The model is a control for a claimed representation
lower bound, not an alternative counting algorithm.

The infinite-time statement uses exact real rotations. For a specified
finite horizon H, take epsilon<=1/4 in (6) and allocate a further error
less than 1/4 to arithmetic. Rational approximations to each rotation
matrix and its starting coefficient can achieve this with
O(log(H+1)+log(p+1)+log(m+1)) bits for fixed margins. To see this,
a per-step matrix error u accumulates at most O(Hu exp(Hu)); the sum
of the normalized coefficient magnitudes is at most J/2. Choose u
smaller than a constant times 1/(HJ), and approximate the other
coefficients to the corresponding summable tolerance. The drift t/p
can be kept as an exact rational. Standard power-series evaluation
after angle reduction obtains these trigonometric approximations in
polynomial bit work. Binary powering evaluates a requested time with
polynomial overhead in log H. This is a finite-horizon approximation,
not an exactly periodic rational latent trajectory.

The implementation below uses floating point **only for numerical
controls**. It does not implement certified trigonometric intervals or
advertise its numerical outputs as an exact counter. Its sample-budget
formula and the bounds in Section 1 use exact integer/rational arithmetic.

## 3. Research consequence

For learned root detectors, report the accumulated absolute error or
nonnegative false mass on a held-out temporal interval, together with
the root amplitude. Pointwise accuracy alone does not support exact
counting. A low-dimensional linear detector with genuinely small total
error would already certify a small period through (1).

Do not use this theorem to dismiss approximate embeddings with rounded
cumulative outputs: Section 2 disproves that extension. For those,
the unresolved problem is constructing the coefficients from n without
already supplying p_n, and obtaining the terminal-section count parity
needed for the physical pulse count. A compact parameterization after
paying for the answer is not evidence of a fast constructor.

There is a precise sufficient learning target. Let H=C_n and suppose a
constructor, given n alone, produces a model with fast random-time
evaluation and a proved absolute error below 1/2 for both cumulative
root visits and cumulative terminal-one visits, through time H+1.
Binary-search for the first t>=1 at which the approximate cumulative
root count exceeds 3/2. The true count is ceil(t/p_n), so this first
time is p_n+1. The search takes O(log H)=O(n) evaluations. Evaluate and
round the cumulative terminal count at p_n to obtain v_n, and use
T_n=(1+(v_n mod 2))p_n-n+1 for n>=2. Handle n=1 separately.
Thus a uniformly certified model with subexponential total construction
and evaluation cost would suffice. This is a conditional reduction,
not a construction or an empirically validated uniform-error guarantee.
It also explains why an average error metric, or relative accuracy on
large cumulative counts, is inadequate: the rounding margin is absolute.

The Snaperz subexponential counting problem remains open.

## 4. Verification and numerical controls

The [implementation](approximate_linear_counting.py) evaluates (1) and
the Frobenius bound with exact fractions. Nine focused tests include
exhaustive rational matrix checks for periods through three without
assuming periodicity, comb controls attaining (1), and small-total-error
controls with signed errors. The Fourier coefficients are checked against
an independent discrete Fourier transform, and direct evaluation is
checked against evolving the rotation coordinates.

The [audit](approximate_linear_audit.py) and
[saved results](results/approximate-linear-counting.json) record 645 sharp
comb controls through period 128. Five numerical canonical controls at
widths 1, 3, 8, 10 and 16 explicitly pay for reference period discovery.
They do not discover a period through learning or Fourier sampling.

A separate numerical control uses supplied period 2048, seed 203 and
512 samples, combining conjugate frequencies into 232 rotation blocks.
Including the constant and drift, its real dimension is 465. Scanning
all 2048 residues gives maximum residual error 0.215654, so all cumulative
counts round correctly in this numerical audit. Its root amplitude is
1.089719 and absolute false weight per lap is 99.740286. This explicitly
shows the cancellation excluded by a small-total-error certificate.
The sample count in this particular control is below the conservative
probability budget; correctness is an observed finite numerical result,
not a certified interval proof or a claimed sampling guarantee.

At supplied period 2^24 the conservative sampler uses 156672 samples
and 135895 real dimensions after combining frequencies. Sixteen spot
checks have maximum residual error 0.010555; they are **not** an
exhaustive validation. The all-residue probability guarantee comes from
(6) for exact arithmetic, not from those samples of times. Larger inputs
through p=2^256 are sample-budget calculations only. No simulation of
those periods is claimed. All numeric controls disclose the lack of
certified interval arithmetic and record their sampling and evaluation
costs separately from period discovery.

```sh
python -m pytest -q test_approximate_linear_counting.py test_linear_orbit_obstruction.py
python approximate_linear_audit.py
```
