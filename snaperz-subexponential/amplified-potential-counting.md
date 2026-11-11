# Polynomial amplification turns a compact membership score into counts

The previous loss-based counter required E=O(C_n^-3) to round raw
readouts. That accuracy is unnecessary if a polynomial is applied before
aggregation. A supplied static potential with E<=c/C_n, for any fixed
c<1, already suffices for exact counting by the construction below.

The new cost parameter is the size of a **symmetric power**, rather than
the size of an ordered tensor power. If the potential has d weighted
automaton states and rational coefficients of total bit size B, the
construction costs

    poly(n,K,d,B) * binom(5d+2+K,K)^O(1),                (1)

where K=O_c(n). Therefore a supplied d=o(n) model with subexponential
encoding size can be counted in exp(o(n)) time. Constructing such a
model from n remains open. This is a stronger conditional counting
route, not an unconditional Snaperz algorithm.

The subsequent [robust two-model certificate](robust-root-isolation.md)
uses an independently represented score and approximate clock. Fixed
global error budgets then suffice, and a cubic readout replaces the
degree-O(n) amplifier. Verification is polynomial in the supplied model
encodings. Its stronger global score-error condition differs from the
pointwise gap proved here; neither route supplies a uniformly cheap
model constructor.

## 1. A score with a certified uniform gap

Use the normalized potential difference

    P=1+h(R)-h(AR),     g=hA-h+P*1_[root],
    E=sum_x (g(Ax)-g(x))^2,     N=C_n.

The [pointwise error theorem](approximate-potential-counting.md) gives

    |g(x)-f(x)|^2 <= N E/4,                             (2)

where f is the true canonical indicator. For E<=c/N with fixed c<1,
choose a fixed rational rho with sqrt(c)/2<=rho<1/2. Then g lies in
[-rho,rho] on foreign states and [1-rho,1+rho] on canonical states.
This gap is proved globally by the exact second-moment compiler; it
is not estimated from training samples.

A d-state automaton for h gives a (5d+2)-state automaton for g. Compose
h with the four-state sweep transducer to represent hA using 4d states,
including its terminal emissions. Take a direct sum with -h and the
two-state recognizer of the root word 1^n 0^n, weighted by P. Computing
P uses only the root and its first image. No orbit is traversed.

## 2. An explicit polynomial with exponentially small classification error

For odd K=2m+1 let

    M_K(z)=sum_(j=m+1)^K binom(K,j) z^j(1-z)^(K-j).

It has symmetry M_K(1-z)=1-M_K(z). Its power coefficients are zero
through degree m and, for m+1<=t<=K, are

    (-1)^(t-m-1) binom(K,t) binom(t-1,m).                (3)

This follows by expanding (1-z) and applying Pascal's identity to the
alternating partial binomial sum. Coefficient bit sizes are O(K).

For arbitrary rho<1/2, first put

    z=(g+rho)/(1+2rho),      a=2rho/(1+2rho)<1/2.

The two score intervals map into [0,a] and [1-a,1]. For z<=a, a
binomial exponential-moment bound gives

    0<=M_K(z)<=[4a(1-a)]^(K/2).                         (4)

For completeness, apply Markov's inequality to t^J, where J has the
binomial distribution with parameters K,z and t=(1-a)/a>1. The event
J>=m+1 is contained in J>=K/2, and

    E[t^J] t^(-K/2)
      <= ((1-a)+a*t)^K t^(-K/2)
      = [4a(1-a)]^(K/2).

Symmetry gives the corresponding error from one on the other interval.
Choose the smallest positive odd K for which

    N^2 [4a(1-a)]^K < 1/4.                             (5)

This is an exact rational comparison. It needs K=O_rho(log N)=O_c(n).
Expanding M_K((z+rho)/(1+2rho)) gives a rational polynomial Q_K(z).
Now both sums

    U=sum_x Q_K(g(x)),
    W=sum_x x_last Q_K(g(x))                            (6)

are within 1/2 of p_n and v_n respectively. Rounding them gives the
exact period, terminal parity, and physical pulse count. The threshold
membership rule itself is never enumerated.

When rho is small there is a cheaper variant. If b=4rho(1+rho)<1,
then (3), or the original binomial sum, gives

    |M_K(z)| <= 2rho*b^m  for |z|<=rho.

Use M_K(g) directly and choose m with 2N*rho*b^m<1/2. This argument
allows negative scores and scores above one. The implementation can
choose the smaller degree from the two certified constructions.

## 3. Symmetric powers aggregate these polynomials efficiently

Let a D-state rational weighted automaton have row-vector evolution
v -> v M_b on input bit b, with initial vector alpha and final beta.
For a fixed moment k, the ordered tensor model has D^k states. Its
coordinates with the same multiplicities of the D automaton states
have identical subsequent behavior and can be combined exactly.

Index the combined states by a=(a_1,...,a_D), a_i>=0, sum a_i=k.
Their initial weight is

    multinomial(k;a) prod_i alpha_i^a_i,

their final weight is prod_i beta_i^a_i, and the transition coefficient
from a to b on one input symbol is the coefficient of z^b in

    prod_i (sum_j M_(i,j) z_j)^a_i.                    (7)

Expanding one linear factor at a time constructs these coefficients
using polynomial work in k,D and the number of possible multisets.
This is an exact quotient of the tensor computation, including signed
weights and cancellations. It does not assume deterministic transitions
or nonnegative matrix entries.

For all moments through K there are only

    Q=binom(D+K,K)                                     (8)

multisets. Give the degree-k initial weights the coefficient of z^k
in the desired polynomial. One Dyck-path dynamic program, augmented by
the current height, then computes its sum over C_n. A second run
restricting the INPUT word to end in `10` computes the terminal sum.
Caching the transitions in (7) gives poly(n,K,D) Q^2 rational operations.
An implementation may construct only reachable multisets, but the
worst-case bound (8) charges all of them.

There is no hidden exponential precision cost. A common denominator
for the supplied rational weights has bit length at most their total
encoding size. A term through a length-2n word has degree O(nK) in
those weights. Its denominator, numerator, path multiplicity, and the
polynomial coefficients therefore have polynomial bit size in n,K,D,B.
Exact rational arithmetic preserves the bound (1).

For D=o(n) and K=O(n),

    log binom(D+K,K)
      = O(D log(1+K/D)+K log(1+D/K)) = o(n).            (9)

This is why grouping by multiplicity matters: the ordered-tensor cost
D^K would not give the same subexponential conclusion.

## 4. Consequences for synthesis

For rational linear feature families, the exact quadratic solver can
now target E<=c/N, rather than E<O(N^-3), provided the resulting
automaton has o(n) states and subexponential encoding size. A positive
minimum is acceptable. A subexponential-sized family alone is not
enough for this new aggregation bound: its output model dimension must
satisfy (1). The older direct-rounding criterion remains useful when
the model is larger but much more accurate.

For general d-state matrix parameterizations, q=2d^2+2d unknowns still
give an existential-real synthesis bound exp(O(d^2 log(n+d))) poly(n).
The loss condition is now E<=c/N. To extract counts without requiring
a separately constructed algebraic solution, compile the polynomials
U,W in (6) using symmetric powers, and query U<=k+1/2 or W<=k+1/2.
Every feasible model rounds to the same true integers, so O(n) such
queries suffice. Their degrees are O(nK)=O(n^2), and coefficient bit
sizes are polynomial; expanded-polynomial size and (8) are within the
same stated synthesis bound. As before, d=o(sqrt(n/log n)) suffices
for that route, but the required approximation is now much weaker.

General nonlinear real feasibility is not implemented. No small model
with the required canonical gap is currently known uniformly in n.

## 5. Limits that still apply

The augmented-pair loss floor 8/(8n+18950359) at widths 16q,16q+1,
16q+2 remains too large even for E<1/N, so the new amplification does
not remove that obstruction. Uniformly separated scores from richer
features remain a viable target.

The coefficient construction must be charged. A score obtained from a
fully enumerated canonical orbit is a validation control, even when
the final aggregation is compact. A generic fast membership oracle
also does not imply (1): the proof requires the supplied weighted
automaton structure and a certified global margin.

## 6. Implementation and exact controls

[symmetric_moments.py](symmetric_moments.py) constructs the quotient
transitions on demand, retaining multinomial initial weights and all
signed cancellations. It supports rational and symbolic-polynomial
weights. [amplified_potential.py](amplified_potential.py) builds the
normalized score, verifies its loss-based gap, chooses an explicit
amplifier, and rounds the two exact aggregated values. The old direct
rounding test is tried first. Insufficient gap returns no counts; degree,
operation, and multiset caps are inconclusive.

The [saved audit](results/amplified-potential-counting.json) checks:

* Forty-five moment cases, comparing the multiset transfer with both
  ordered tensor powers and literal Catalan enumeration. The independent
  comparisons cover 255 states, signed weights, moments zero through
  four, dimensions one through three, and terminal restrictions.
* A 101st moment at width thirty with a signed two-state model. The
  transfer constructs all 5253 possible multisets through that degree,
  versus 2^101 ordered states in the top tensor power. It uses 221032
  charged updates and agrees with an independently known scalar formula.
* A three-state score at width twenty for the singleton root language.
  Its raw sum is 3282060213/4; amplification rounds the cardinality to
  one and the terminal count to zero, without enumerating any states.
  This is an aggregation control, not canonical membership at that width.
* Four width-fifty constant-score controls, including negative scores
  and scores above one. Degree 95 suffices; each run constructs 96
  multisets and uses 248613 updates, without Catalan enumeration.
* Actual Snaperz potential controls at widths four and eight. Their
  positive losses fail the old raw-rounding certificate, while the new
  degree-9 and degree-25 amplifiers give (p,v)=(6,1) and (30,2).
  Aggregation uses 13215 and 690160 updates respectively. Their supplied
  potentials have 37 and 283 states, so these are finite correctness
  controls, not examples satisfying the asymptotic d=o(n) promise.

Both canonical controls explicitly pay for their complete source orbit.
The audit reports potential dimension, composed-score dimension,
constructed multisets, worst-case multiset bound, arithmetic update cap,
and source construction work separately. It does not mistake sparsity
on these small examples for a uniform model-size theorem.

```sh
python amplified_potential_audit.py results/amplified-potential-counting.json
python -m unittest test_amplified_potential test_approximate_potential test_potential_counter test_algebraic_membership test_binary_power_rank
```

Thirty-three focused tests pass, including coefficientwise symbolic
comparison, multiplicity factors, transducer terminal outputs, both
amplifier constructions, the successful positive-loss control, and cap
failures that produce no count certificate.
