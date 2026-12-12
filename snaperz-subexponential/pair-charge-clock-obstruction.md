# Nonlinear pair features still leave the clock carrying the period

The autonomous-clock obstruction extends well beyond affine occupancy
registers. Allow the data charge to be a sum of arbitrary functions of
one or two **augmented cells**, where cell i contains both its occupancy
x_i and its prefix mass s_i=sum_(j<i) x_j. The functions may depend on
width, position, and arbitrarily distant pairs, with values in any
abelian group. There is no coefficient, table-size, or unique-code bound.
Replacing prefix mass by the Dyck-path height s_i-i gives the same class.

At every n=16q+r, q>=1 and r in {0,1,2}, a faithfully reusable rotor
simulation with this data charge and autonomous clock modules of combined
period M necessarily satisfies

    p_n divides lcm(4,M).                                  (1)

Without those clocks the interface is impossible at all these widths,
regardless of its size. With clocks, they must carry every odd prime
power of p_n in full, and the full power of two if its exponent exceeds
two. This concerns a particular decomposition of changing memory, not
arbitrary joint encodings or a general lower bound for Snaperz counting.

For scalar potential discovery there is an independent consequence:
no real-valued sum of these prefix-aware pair features can satisfy

    alpha [x=R_n] + V(A_n x)-V(x) = 1                     (2)

on the canonical orbit, for any alpha. This excludes that feature class
even if canonical membership is granted. Higher-order features remain
open, but a paid width-sixteen control below shows why fitting them at
one width is weak evidence for a uniform construction.

The [approximate-potential follow-up](approximate-potential-counting.md#6-pair-features-cannot-meet-even-the-relaxed-loss-certificate)
extracts a quantitative consequence from the same fourteen-state trade.
Every such pair potential has invariance loss E=sum(gA-g)^2 at least
8/(8n+18950359) at the stated widths. This excludes both the new
membership and counting loss certificates, even when positive error is
allowed. The bound concerns that certificate interface, not arbitrary
approximate classifiers or counting formulas.

In particular, the later [robust two-model certificate](robust-root-isolation.md#8-the-older-pair-potential-exclusion-does-not-automatically-transfer)
has a separate score s and off-root clock loss J=sum_(x!=R)(hA-h-s)^2.
For exact canonical s, the same trade only gives J>=4/5601, below its
allowed J<9/8. No exclusion of that certificate follows from this bound;
the [six-relation follow-up](clock-window.md) excludes a passing
augmented-pair clock on these widths even for an unrestricted score.

## 1. A fourteen-state integral certificate

Put B_t=A_16^t(1^16). The following signed coefficients d_t have total
zero and annihilate every function of any one or two augmented cells:

| t | d_t | t | d_t |
| ---: | ---: | ---: | ---: |
| 35 | -2 | 177 | 15 |
| 47 | 2 | 203 | 15 |
| 71 | 15 | 235 | 2 |
| 99 | -2 | 247 | -15 |
| 103 | -15 | 301 | 2 |
| 145 | -2 | 347 | -13 |
| 169 | -15 | 379 | 13 |

Their time moment is small but nonzero:

    sum_t d_t = 0,            sum_t t d_t = 4.             (3)

All coefficients and times are integers. Cancellation therefore holds
in every abelian group, including groups with torsion. It is not a
rational-rank argument that implicitly divides by a group order.

There is a short structural way to check the certificate. The earlier
[pair-marginal cube](pair-marginal-obstruction.md) gives a trade d^cube
with time moment -36. Its three spatial blocks have lengths 5,6,5,
and each block's mass is unchanged by its binary choice. A new trade is

    (t,d^new_t) = (35,-1), (47,1), (71,1), (99,-1),
                  (103,-1), (145,-1), (169,-1), (177,1),
                  (203,1), (235,1), (247,-1), (301,1).

Its time moment is 236. These twelve states split into blocks of lengths
8,3,5. The first block takes three values of mass eight; the second takes
three values of mass six; the last takes two values of mass two. Every
pair of whole-block values has signed multiplicity zero. This can be
checked directly from twelve recorded states along the literal history,
or by comparing the stored block-value tables.

Since each earlier block has fixed mass, an augmented cell depends only
on the choice of its own block. Thus an arbitrary function of two
augmented cells depends on at most two block choices and cancels. The
same reasoning applies to the old cube. Finally

    d = 2 d^new + 13 d^cube,
    2*236 + 13*(-36) = 4.

This proves the prefix-aware pair cancellation in (3), not just the raw
occupancy cancellation. The proof allows arbitrary nonlinear functions
of the augmented cell values.

## 2. Lifting the relation without learning a new orbit

A finite base certificate gives

    (B_t)_15 = 0 for 1<=t<=435,
    (B_t)_0 <= 15 for 0<=t<=435.

The first property makes every boundary between repeated sixteen-cell
blocks inert during these sweeps. As in the earlier block-lift proof,
for n=16q+r and 0<=t<=435,

    A_n^t(1^n) = B_t^q || T_r(t),                        (4)

where T_0 is empty, T_1=(1), and T_2 alternates (1,1),(2,0).
All certificate times are odd, so the tail is constant on its support.
Prefix masses in repeated block b differ from the base masses by the
constant 16b. A pair in distinct copies therefore reduces to a base
pair observation, or a unary observation when internal indices agree.
Tail observations are constant. This proves the same cancellation and
time moment at every stated width.

These states are canonical because A_n^(n-1)R_n=1^n. No state in (4)
is the root: its head is at most fifteen. Consequently p_n>=n+435>4.
This lower bound needs only the 435-step base certificate, not an
assumption about large-period growth or a supplied full canonical lap.

Now suppose F is any augmented-pair function with
F(A_n x)-F(x)=h constant along this part of the orbit. Then
F(A_n^t 1^n)=F(1^n)+th. Applying (3) gives

    4h=0.                                                (5)

Over the reals, h=1 is impossible, proving the consequence (2). Over a
finite group, the order of h must divide four. The theorem does not say
that an order-four phase actually exists on every canonical orbit.

## 3. Consequence for reusable rotor encodings

Use the charge group, common-period theorem, and module interface of
[recurrent rotor counting](recurrent-rotor-counting.md#4-autonomous-clocks-cannot-supply-a-missing-occupancy-update-for-free).
Each complete sweep invocation adds g to total memory charge, with
ord(g)=D, the recurrent memory period, and p_n dividing D.

Replace its affine data assumption by

    C_data(r) = c_0 + sum_i f_i(x_i,s_i)
                      + sum_(i<j) f_ij(x_i,s_i,x_j,s_j).   (6)

This is an identity of charge, not necessarily a unique bit encoding.
Every other changing switch lies in a disjoint autonomous module called
once per sweep from its fixed entry to its fixed exit. No module is
accessed otherwise, and no changing controller memory is omitted.
If the modules have periods m_j and M=lcm_j m_j, their total fixed
charge increment c satisfies Mc=0, by return of their bits after m_j calls.

The data increment is h=g-c. Equations (3)--(6) give 4h=0. Thus
lcm(4,M) annihilates g, proving (1). Multiple encodings, transient memory,
and arbitrary graph topology do not remove this obstruction. At n=16,
p_16=466 forces 233|M. Independent power-of-two clocks fail there even
with these much richer nonlinear data codes.

The theorem leaves data-dependent module invocations, genuinely joint
data/control charge, and higher-order augmented-cell interactions open.
It requires no branch-output port or count marker.

## 4. A successful learned fit can still be memorization

An exact rational feature fit at width sixteen uses indicators involving
at most three occupancies. The evaluation matrix has row rank 466 on the
466 canonical states, so it can interpolate **any** labels on that orbit.
In particular it fits the unwrapped phase

    V(R_16)=0,       V(A_16^t R_16)=t-466 for 1<=t<466,

and hence satisfies (2) with alpha=466. One fit has 458 nonzero terms:
one constant, 55 unary, 198 pair, and 204 triple terms. Its rational
coefficients have at most 17 numerator bits and two denominator bits.
The construction explicitly pays the whole 466-sweep orbit first.

Even an initial cross-width test is misleading. Apply this same formula
to the first sixteen cells at widths 16q, q>=2, starting from all ones.
It has the desired increment +1 on the first **436** sweeps. On sweep
437 the increment is -1359 while the input is not a root. This failure
is uniform in q: (4) gives identical first eighteen cells at time 435,
and two further sweeps determine the first sixteen cells using only
that prefix. The explicit width-thirty-two two-step calculation supplies
the finite witness.

This does not refute all three-coordinate potentials, or their use in
learning. It shows exactly why the reported fit is not a fast constructor
and why validation should cross changes in the interaction between blocks,
not merely change width within a long interval of repeated block behavior.

## 5. Reproducible checks and cost

`pair_charge_clock.py` supplies the integer certificate, augmented-pair
checker, uniform lift, necessary clock divisor, and capped rational phase
learner. `pair_charge_audit.py` writes the [audit and frozen learned
coefficients](results/pair-charge-clock.json). The learner reports its
source orbit cost and never labels a fitted model as a fast constructor.
Feature, elimination, and sweep caps produce an inconclusive result or
an explicit source-cap exception, not a successful fit.

The audit checks both whole-block trades, then directly verifies the
fourteen-state relation at twelve lifted widths from 16 through 130.
These checks cover 33,736 augmented-cell scopes and 472,304 signed
histogram insertions. Independent literal lifts cost 5,220 sweeps and
313,200 gates, in addition to the 435-sweep base certificate.

The width-sixteen fit pays another 466 sweeps, retains 7,456 source
coordinates, and uses 7,083 encountered features. Exact elimination takes
2,205,679 rational row-entry updates, plus recorded normalization and
back-substitution work. Four transfer runs at widths 32,48,64,128 each
find the first failure at sweep 437. A separate two-step, eighteen-cell
calculation proves the uniform failure after the lifted prefix: its
potential values are -16,-15,-1374. No larger-width period is used.

Six focused tests and all 161 related tests pass:

```sh
python -m pytest -q test_pair_charge_clock.py test_recurrent_rotor_counting.py \
  test_pair_marginal_obstruction.py test_rotor_period.py test_rotor_clock_obstruction.py -W error
python pair_charge_audit.py results/pair-charge-clock.json
```

The all-width statements follow from the integral trade, block lift,
charge argument, and prefix-dependence proof. The finite checks verify
their certificates and implementation; no asymptotic fit is used.
