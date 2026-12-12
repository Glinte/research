# Fixed global error budgets suffice for certified canonical counting

A separately learned score and potential remove the need for loss
thresholds that shrink with C_n. They also remove the growing polynomial
degree used in the preceding amplification route. Four exact checks
with fixed positive error budgets certify canonical membership, and
**a cubic polynomial already gives both exact integer counts**.

This supplies a stronger certificate interface, not a uniform small-model
construction. Finding sufficiently compact models remains open.

The complementary [invariant-score route](invariant-score-counting.md)
retains I=0 and s(R)=1, drops Booleanity, and uses squared-score floors
when J<1. Its entire synthesis problem in rational linear feature
families is quadratic and implemented. The fully approximate conditions
below remain useful when exact score invariance is unavailable.

The [local-score obstruction](local-score-obstruction.md) excludes scores
formed by arbitrary sums of functions of o(n) augmented cells from
both interfaces, regardless of the clock. It does not exclude arbitrary
global features or automata, and is distinct from the older pair-clock
obstruction discussed in section 8.

The [finite-group extension](uniform-invertible-score-obstruction.md#6-finite-reversible-features-cannot-hide-a-small-invariance-error)
also excludes a fixed collection of permutation-automaton features with
any fixed real decoder from meeting these conditions uniformly. A single
invariance defect can be repeated on exponentially many Catalan states,
so a bounded global loss forces exact invariance and a width-only score.
Arbitrary width-dependent models and singular automata are outside that
result; average or sampled losses are not the quantities in this theorem.

The [fixed-width strengthening](fixed-width-reversible-obstruction.md)
removes the shared-decoder restriction for finite groups. Even a decoder
fitted independently at every width must become nearly constant under
this total-error budget, and therefore fails the clock budget at large
widths. Its explicit bounds also cover some slowly growing reversible
models; they do not cover general singular weighted automata.

The [balanced-block theorem](balanced-block-filter-obstruction.md) gives
a direct score-feature collision instead. Foreign states and O_n share
the automaton's final state and root-marker value. No readout of those
features can recover exact canonical threshold membership, so it cannot
pass this certificate with any clock. This covers growing reversible
deterministic automata with q=o(sqrt(n)) states and singular models
passing the stated graph test. The existing sector-bit/root-marker
architecture is excluded at every even width n>=6.

The [root-composition extension](erodible-block-filter-obstruction.md)
retains the score collision inside c=chi=eta=0 at even widths for small
reversible automata. It permits those core/color flags as extra score
inputs and still leaves the clock unrestricted. Its witnesses are
outside the canonical sectors, so it does not establish the same
exclusion inside the full erodible-sector promise.

The [commutative-counter collision theorem](sector-counter-collisions.md)
extends the sector architecture exclusion to arbitrary readouts of its
entire transition-count vector, with unrestricted counter weights and
moduli. At each even n>=8 the canonical phase A^2 O_n and exponentially
many foreign states share that vector, final state, terminal coordinate,
and root flag. No score depending only on these data can have the exact
threshold membership implied by (2), regardless of the clock. The known
prefix color chi rejects this family; extra color features and the full
joint promise remain outside this collision argument.

The [joint-promise extension](joint-counter-collisions.md) constructs an
exponential family with matching counters and aligned-pair histograms
inside c=chi=eta=0 and S_0. The subsequent
[section-prefix theorem](section-prefix-recognizer.md) certifies that
every first-bit-one word misses I_16 and is foreign at every even n>=18.
These collisions exclude (2) for scores restricted to the original
feature packet, with any clock. Adding the I_16 flag removes that half.
Its retained first-bit-zero family remains exponential, but that survivor
bound alone does not exclude (2) on the strengthened promise. It includes
additional canonical states, such as word 01 at width 32.

## 1. The certificate

Let s be a real-valued score and h a real-valued potential on C_n. Put

    B=sum_x s(x)^2(s(x)-1)^2,
    I=sum_x (s(Ax)-s(x))^2,
    J=sum_(x!=R) (h(Ax)-h(x)-s(x))^2.                   (1)

For n>=2, the following fixed bounds are sufficient:

    B <= 9/256,    I < 1/2,    s(R)>1/2,    J < 9/8.    (2)

Then the exact canonical indicator is f(x)=[s(x)>1/2], and the two
rational readouts

    U=sum_x (3s(x)^2-2s(x)^3),
    W=sum_x x_last*(3s(x)^2-2s(x)^3)                    (3)

satisfy

    |U-p_n| <= 7/32,       |W-v_n| <= 7/32.             (4)

Rounding (3), followed by terminal parity, gives the exact pulse count.
At n=1, the same conditions are sufficient; J is identically zero and
the canonical cycle is the whole singleton domain.

All three losses in (1) are **global sums**, not averages over the
Catalan domain or estimates from a training set. Their budgets do not
shrink with n, but a fixed average error would not satisfy this theorem.
There is no requirement that any of these losses vanish.

For synthesis, a single sufficient objective is

    L=B+I+J+(s(R)-1)^2 <= 9/256.                        (5)

Every term is nonnegative. Condition (5) implies (2), including the
strict bounds: |s(R)-1|<=3/16, I<=9/256<1/2, and J<=9/256<9/8.
The separate checks (2) can accept more models than this combined budget.

## 2. Booleanity error supplies a global squared-distance bound

If |z(z-1)|<=3/16, then z belongs to

    [-1/4,1/4] union [3/4,5/4].                         (6)

Indeed between 1/4 and 3/4 the product magnitude exceeds 3/16,
and outside the two intervals its magnitude is still larger. Applying
this to each summand in B proves that f=[s>1/2] has |s-f|<=1/4
at every state.

The distance to the other Boolean value is at least 3/4, so

    D=sum_x (s(x)-f(x))^2 <= (16/9) B <= 1/16.          (7)

This global bound is the reason a fixed-degree sharpening polynomial
suffices. A pointwise error bound alone would accumulate over C_n.

## 3. Invariance and the clock exclude every foreign cycle

If f changes on a permutation cycle, it must change at least twice.
Each crossing changes s by at least 1/2, so I>=2*(1/2)^2=1/2.
The strict bound in (2) therefore makes f invariant. Root acceptance
puts the entire canonical cycle in f's accepted set.

On a nonroot accepted cycle C of length ell, s(x)>=3/4. The h
differences telescope, so the clock residual has sum -sum_C s. Hence

    J_C >= (sum_C s)^2/ell >= (9/16) ell.                (8)

There are no fixed points of A_n on C_n when n>=2. To see this, the
first occupancy is positive. If it is at least two, the first gate
decreases it. If it is one, the Catalan prefix inequality forces the
second occupancy to be positive, and the first gate increases the first
occupancy. No later gate changes that coordinate. Thus ell>=2, and
any accepted foreign cycle would contribute at least 9/8, contradicting
(2). This proves f is exactly canonical.

For an arbitrary finite permutation that may have foreign fixed points,
the same proof uses the stricter J<9/16. The implementation distinguishes
this general control from the Snaperz-specific absence of fixed points.

More quantitatively, after the first three checks, the number F of
accepted foreign states satisfies F<=16J/9. This is an upper bound on
false-positive mass, not an independence assumption about filters.

## 4. Cubic sharpening avoids a Catalan-sized error factor

Let q(z)=3z^2-2z^3. It obeys q(1-z)=1-q(z). If |z-b|<=1/4 for
b in {0,1}, then

    |q(z)-b| <= (7/2)|z-b|^2.

For b=0 this is |z^2(3-2z)|<=(7/2)z^2; the other case follows by
symmetry. Summing and using (7) gives

    sum_x |q(s(x))-f(x)| <= (56/9)B <= 7/32.            (9)

The terminal-one restriction only reduces this absolute-error budget,
because x_last is zero or one on C_n. Equations (3)-(4) follow. There
is no factor C_n in (9), and no high-degree amplifier is needed.

## 5. The losses compile without discovering an orbit

For a d-state score automaton and an e-state potential automaton, compute
the first four score moments, the second potential moment, and the
ordinary one-sweep correlations. Write

    S_j=sum s(x)^j,      H2=sum h(x)^2,
    SS'=sum s(x)s(Ax),   HH'=sum h(x)h(Ax),
    SH=sum s(x)h(x),     SH'=sum s(x)h(Ax),
    b=h(AR)-h(R)-s(R).

Then

    B=S_4-2S_3+S_2,       I=2(S_2-SS'),
    J=2(H2-HH')+S_2-2SH'+2SH-b^2.                      (10)

The final subtraction removes precisely the root residual. Equivalently,
one could introduce a free root flux P and minimize
sum(Delta h-s+P*1_[root])^2 over P; its optimizer is P=-b. That flux
need not equal the period and is not used as a count readout.

The existing tensor-moment and sweep-transducer programs compile (10)
with polynomial arithmetic work in n,d,e. A dense bound is
O(n^2(d^8+e^4+d^2 e^2)). Moments two and three restricted to input
words ending `10` supply W. Rational coefficient bit sizes stay
polynomial in n and the supplied model encoding size.

Thus uniformly constructed score and potential models of total encoding
size exp(o(n)) satisfying (2) give a subexponential counter. Unlike the
preceding high-degree amplifier, this supplied-certificate route does
not require d=o(n). Its stronger global score-error assumption pays
for the fixed-degree readout.

## 6. Exact potential synthesis for a fixed score

Fix a supplied rational score s and a rational linear potential family
h_theta=h_0+sum theta_j h_j. Then J(theta) is positive semidefinite
quadratic, because it is a sum of squared affine residuals off the root.
The rational normal-equation solver finds its global minimum exactly,
without constructing the exponentially tall residual matrix.

If B,I and root acceptance pass, a minimum J<9/8 certifies the true
canonical set and counts. If the minimum is too large, no potential in
that supplied span meets this sufficient certificate. This does not
prove the score is noncanonical. The solver also minimizes (5) over h,
since all the other terms are fixed. No period or phase labels are
inputs to this conditional synthesis problem.

For general nonlinear score/potential matrix parameters, (5) is a
polynomial inequality of degree at most 8n+8 in
q=2d^2+2d+2e^2+2e parameters. The previous existential-real construction
retains bit cost exp(O((d^2+e^2) log(n+d+e+1))) poly(n), now with a
fixed positive tolerance. Readouts (3) have degree O(n), and every
feasible model rounds to the same integer pair. Half-integer feasibility
cuts recover those counts in O(n) queries. This general nonlinear solver
is not implemented; the necessary small-model bound remains unproved.

## 7. Eliminate clock parameters before searching for the score

Suppose the supplied rational feature families are

    s_theta=phi_0+sum_(i=1)^q theta_i phi_i,
    h_eta=psi_0+sum_(j=1)^m eta_j psi_j.                 (11)

Let S include all fixed feature automata and their coefficient encodings.
Direct sums give a representation of polynomial size in S; smaller shared
architectures are optional and require their own construction bound.
The clock loss has the form

    J(theta,eta)=eta^T Q eta+2 b(theta)^T eta+c(theta),

where Q is a fixed rational positive semidefinite matrix, b is affine
in theta, and c is quadratic. For every theta, b(theta) is in the range
of Q: the residual vector is L eta+a(theta), with Q=L^T L and
b=L^T a. Thus the rational normal equations can be solved **symbolically
in theta**, using a constant pivot pattern and setting free variables to
zero. The solution eta_*(theta) is affine, and

    J_min(theta)=c(theta)+b(theta)^T eta_*(theta)        (12)

is a rational quadratic polynomial. No m clock variables remain in the
nonlinear feasibility problem. This elimination is implemented, including
singular Gram matrices and independent rational re-verification after
instantiation.

For each theta, (2) is feasible for some eta exactly when it holds with
J replaced by (12). The remaining conditions have degrees at most four,
and there are only four of them. The count readouts are cubic in theta.
Expanding these polynomials and performing the elimination costs
poly(n,S) bit operations. The degree-four expansion has only O((q+1)^4)
monomials, and rational elimination has polynomial coefficient growth.

The standard one-block real-feasibility bound consequently gives an
algorithm with total bit cost

    2^O(q) poly(n,S)                                   (13)

that either excludes this certificate family or obtains the true counts
using O(n) half-integer feasibility queries. This is the constant-degree,
constant-constraint specialization of Theorem 2.16 in
[Basu's survey](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf),
including its coefficient-bit bound. The reduction to four degree-four
constraints and the clock elimination are the present construction.

Therefore a uniformly constructed family with q=o(n), total encoding
S=exp(o(n)), and at least one feasible robust certificate would suffice
for subexponential counting. The number m of clock coefficients does
not enter the exponent. This is a weaker representation demand than
requiring both models to have few arbitrary matrix parameters.

The implementation emits the reduced polynomials and reconstructs the
optimal clock at supplied rational score parameters. It does not run a
general multivariate real-feasibility solver. It can already reject some
whole families: minimize the quadratic J_min over all score coefficients;
if that lower bound is at least 9/8, no score can pass the clock test.
A smaller lower bound leaves the Booleanity, invariance, and root checks
unresolved.

## 8. The older pair-potential exclusion does not automatically transfer

The earlier loss floor concerned E=sum(Delta g)^2 for a score forced to
be a normalized derivative of h. Here s is independently represented
and J measures its off-root clock residual. They are different losses.

For example, the same fourteen-state pair trade gives only

    J >= 4/5601

when s is exactly canonical and h is an arbitrary augmented-pair
potential at widths 16q,16q+1,16q+2. Its tail coefficients c_s have
sum c_s=4 and sum c_s^2=22404, so Cauchy--Schwarz gives
J>=16/22404. This positive floor still forbids an exact clock, but lies
below the new tolerance. It neither proves existence of a passing pair
potential nor excludes one. A separate argument is needed for this
robust interface, and the score representation must also be charged.

The later [clock window](clock-window.md) supplies that argument
at all widths 16q, 16q+1 and 16q+2 with q positive, using six
signed relations. [The interval-cover method](clock-locality.md)
excludes all sublinear interaction orders on the full domain at
even widths, with the score unrestricted.

## 9. Implementation and verified separations

[robust_root_isolation.py](robust_root_isolation.py) compiles all losses
and cubic readouts, verifies rational certificates, and solves the exact
conditional clock problem. [robust_root_synthesis.py](robust_root_synthesis.py)
eliminates clock parameters symbolically and emits a reduced problem in
score parameters only. Supplied rational score coefficients reconstruct
the minimizing clock and trigger independent re-verification. There is
no hidden multivariate feasibility solver.

The [saved audit](results/robust-root-isolation.json) contains:

* Forty-five signed rational comparisons and three coefficientwise
  symbolic comparisons against literal dynamics, covering 585 Catalan
  comparison states. These verify the root subtraction in J, mixed
  dimensions, terminal restrictions, and the cubic readouts.
* Two hundred independent permutation-cycle cases covering 4085 states,
  including 123 cases with foreign fixed points. The general clock bound
  9/16 is used there; 100 constructed approximate cases certify both counts.
* Five perturbed canonical controls, at widths 2,4,5,8,12, satisfying the
  combined budget with positive errors. Their one-potential energy is
  1/32, failing the preceding membership-energy criterion at widths five
  and above. At width twelve, the raw score sum is 114155/1828 and rounds
  to 62; the cubic readout certifies the true period 34. The global
  compiler uses 32776 charged updates there.
* Exact unary-clock synthesis at widths one through five. At width four,
  the minimum is J=10/17>0, but the separate robust conditions certify
  (p,v)=(6,1). The optimal root flux is 92/17 and rounds to five: it is
  not a count readout. At width five the minimum is
  513427553/59412944>9/8, so that clock family is excluded for the supplied
  score. Both score models pay for their source orbits.
* Symbolic elimination of fourteen clock parameters with either one or
  two retained score parameters. Eight rational instantiations agree with
  separately solved conditional clock problems, including singular gauge
  directions and scores that fail the final certificate.
* A uniform, label-free exclusion: the known score family 1-theta*chi
  with the complete unary clock family at width four has joint minimum
  clock error 95/17. No theta can pass the robust certificate. This
  construction uses no orbit sweeps or training labels.
* Separate countercontrols for Booleanity, invariance, root acceptance,
  and clock isolation. The Booleanity countercontrol passes the other
  three tests but its cubic readout rounds to the wrong integer.

The perturbed controls have an all-width description *given* an exact
canonical indicator f and clock h_*. Let N=C_n, epsilon=1/(16 ceil(sqrt N)),
s=f+epsilon, and h=h_*+(1/8)*1_[root]. For n>=2,

    B<=289/65536,   I=0,
    J=(N-2)epsilon^2+(1/8-epsilon)^2<=5/256,
    (s(R)-1)^2<=1/256.

Thus L<=1825/65536<9/256 uniformly. Its one-potential energy stays
1/32, so it fails E<1/N at every n>=5. This separates the sufficient
certificate tests; it does not provide a small-model constructor or a
representation lower bound. The audit explicitly pays for f and h_*.

```sh
python robust_root_audit.py results/robust-root-isolation.json
python -m unittest test_robust_root_isolation test_amplified_potential test_approximate_potential test_potential_counter test_algebraic_membership test_binary_power_rank
```

Forty-three focused tests pass. They include symbolic clock elimination,
affine offsets, degenerate Gram matrices, rejection of score-dependent
clock Gram matrices, strict-budget boundaries, and resource caps that
produce no certificate.
