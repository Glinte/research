# Fixed global error budgets suffice for certified canonical counting

A separately learned score and potential remove the need for loss
thresholds that shrink with C_n. They also remove the growing polynomial
degree used in the preceding amplification route. Four exact checks
with fixed positive error budgets certify canonical membership, and
**a cubic polynomial already gives both exact integer counts**.

This supplies a stronger certificate interface, not a uniform small-model
construction. Finding sufficiently compact models remains open.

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

## 7. The older pair-potential exclusion does not automatically transfer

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
