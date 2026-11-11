# Approximate static potentials can certify exact counts

An exactly invariant potential difference is sufficient, but is not
necessary for exact counting. The single-potential compiler also gives a
rigorous rounding certificate when its loss is positive and small enough.
This relaxes the representation target for both linear feature discovery
and general weighted-automaton synthesis.

The subsequent [amplification theorem](amplified-potential-counting.md)
can count from the much weaker loss E<=c/C_n for fixed c<1. It sharpens
the score with a degree-O(n) polynomial and computes its moments using
multisets of automaton states. This costs subexponential work for a
supplied o(n)-state model of subexponential encoding size. The direct
rounding method below remains useful for larger, more accurate models.

The later [robust score-and-clock theorem](robust-root-isolation.md)
allows independently represented scores and clocks with fixed positive
global error budgets. A cubic score readout suffices for exact counts.
Its off-root clock loss J differs from E below, so the pair-potential
floor in section 6 does not automatically exclude that newer interface.

Let N=|C_n| be the Catalan number, and use the definitions from the
[exact potential construction](potential-only-counting.md):

    P=1+h(R)-h(AR),       g=hA-h+P*1_[root],
    E=sum_x (g(Ax)-g(x))^2,
    V=sum_x x_last*g(x),  S(m)=m(m^2-1)/12.

For every real h, without an invariance or membership assumption,

    |P-p_n|^2 <= S(p_n) E <= S(N) E,
    |V-v_n|^2 <= S(N) E.                                (1)

Consequently, for n>=2, the sufficient condition

    E < 3 / (N(N^2-1))                                 (2)

certifies both counts by rounding P and V to their nearest integers.
The loss need not be zero, and g need not be Boolean or invariant.
The terminal parity identity then gives the exact physical pulse count.
Width one has N=1, E=0, P=V=1 and is handled separately.

All quantities in this test are computed by the existing second-moment
compiler. No orbit, true period, or membership labels are supplied to
the verifier. The denominator in (2) has O(n) bits. This is an exact
rational comparison, not a floating-point tolerance.

## 1. A cycle estimate with an explicit constant

Consider a cycle of length m with values u_0,...,u_(m-1), u_0=0.
Write r_j=u_(j+1)-u_j with cyclic indices and energy e=sum r_j^2.
For any weights 0<=b_t<=1,

    sum_t b_t u_t = sum_j q_j r_j,
    q_j=sum_(t=j+1)^(m-1) b_t.

Since sum r_j=0, subtract the mean of q. For j<k,
0<=q_j-q_k<=k-j, and hence

    sum_j (q_j-mean(q))^2
      = (1/m) sum_(j<k) (q_j-q_k)^2
      <= (1/m) sum_(j<k) (k-j)^2
      = m(m^2-1)/12 = S(m).

Cauchy--Schwarz proves

    |sum_t b_t u_t| <= sqrt(S(m)e).                     (3)

If instead mean(u)=0, write
u_t=(1/m) sum_s (u_t-u_s). Apply (3) with each s as the cyclic
anchor and average. The same estimate follows. These arguments include
m=1, where both the error and S(m) vanish.

## 2. Apply the estimate to every cycle

Let f be the true canonical indicator and u=g-f. This is a proof
device; neither f nor the cycle decomposition is computed.

On the canonical cycle, u(R)=0 because g(R)=1. On every other cycle,
g=hA-h has mean zero, so u has mean zero. Also uA-u=gA-g on all
cycles, since f is invariant.

For any observable 0<=b(x)<=1, apply (3) on each cycle C, then use
Cauchy--Schwarz across cycles:

    |sum_x b(x)(g(x)-f(x))|^2
      <= (sum_C S(|C|)) E <= S(N) E.                    (4)

The last inequality follows from
S(a+b)-S(a)-S(b)=ab(a+b)/4>=0. Taking b=x_last proves the terminal
bound. Taking b=1 gives the period bound, since sum_x g(x)=P. In this
case every noncanonical cycle contributes exactly zero, so the sharper
constant S(p_n) applies. This proves (1).

More generally, any efficiently aggregated observable in [0,1] has the
same absolute-error certificate. For an observable bounded in absolute
value by B, splitting positive and negative parts is always valid;
the [0,1] statement alone suffices for the two counts here.

### Membership has a weaker sufficient loss target

There is also a pointwise bound

    |g(x)-f(x)|^2 <= N E/4 for every x.                  (4a)

On a root cycle of length m, the two paths from the root to phase t
give energy at least u_t^2/t+u_t^2/(m-t). Therefore
u_t^2<=t(m-t)E_C/m<=m E_C/4. On a nonroot cycle, write a value as
the average of its differences from all possible anchors and apply
the same path estimate. This proves (4a), including singleton cycles.

Thus E<1/N certifies exact canonical membership by the rule g(x)>1/2.
Evaluating this rule needs two evaluations of h and one sweep; it does
not require finding an orbit phase. This target is much weaker than
the sufficient counting target (2). Even when thresholding g is an
exact membership test, simply summing its unrounded values can give
the wrong integer. The sharpness family below supplies an actual
width-four example with E=2/35<1/14 but P=7 instead of p_4=6.
Both counts require their own rounding checks.

## 3. A stronger test using the actual readouts

Let q be the nearest integer to a rational readout z, with either fixed
tie convention. The distance from z to every other integer is at least

    d(z)=1-|z-q|.

Thus a squared error bound B certifies that the true integer is q when

    B < d(z)^2.                                        (5)

Apply this separately to P and V with B=S(N)E. Condition (2) implies
both tests because d(z)>=1/2. Test (5) can also succeed at larger loss
when the readouts are close to integers. Equality is inconclusive, not
a certificate. The verifier returns the pulse count only when both
integer readouts are certified.

## 4. A relaxed, constructive synthesis target

For a supplied rational linear family h_theta, E(theta) is a positive
semidefinite quadratic. The exact normal-equation solver already obtains
its global minimum without an orbit traversal. Replacing the requirement
min E=0 by (2) is therefore a complete decision procedure for whether
this family meets that sufficient loss target. A positive minimum no
longer automatically disqualifies the family from exact counting.

The readout-dependent test (5) can additionally certify the minimizer.
If it fails, another point in the family might still pass (5); minimizing
E alone does not decide that larger feasibility problem.

It now suffices to construct, uniformly in subexponential work, a
rational linear feature family of subexponential total encoding size
whose minimum loss satisfies (2). Exact representability is unnecessary.
The compilation, rational solve, re-verification, and rounding have
polynomial bit cost in n and the supplied architecture size.

For an unrestricted d-state real weighted automaton, the same relaxed
target is a strict polynomial inequality of degree at most 4n+4 in
2d^2+2d parameters. Its threshold adds only O(n) coefficient bits.
The preceding existential-real construction therefore retains the bound

    exp(O(d^2 log(n+d+1))) poly(n).

All feasible models have P and V within 1/2 of the same true integers.
Feasibility queries with P<=k+1/2 or V<=k+1/2 recover those integers
by O(n) binary-search queries. Thus the earlier sufficient dimension
bound d=o(sqrt(n/log n)) now only needs approximate loss (2), rather
than an exact canonical potential. General nonlinear real feasibility
is still not implemented, and no such dimension bound is proved.

## 5. Why the cubic loss scale cannot be discarded

The period estimate in (1) is sharp. On the actual canonical p-cycle,
number phases t=0,...,p-1 from the root, p>=2, and prescribe

    g_t=1+c*t*(p-t),   c=6*delta/(p(p^2-1)),
    P=sum_t g_t=p+delta.

Set g=0 on other cycles. There is a potential realizing these values:
h_0=0 and h_t=sum_(j=0)^(t-1) g_j-P for 1<=t<p; set h=0 elsewhere.
Its normalization is exactly P, and direct summation gives

    E=12*delta^2/(p(p^2-1)),
    |P-p|^2=S(p)E.                                     (6)

At delta=1 the period readout is the wrong integer despite loss of
order p^-3. At delta=1/2 the rounding boundary is reached exactly.
These are conditioning witnesses, not small-model constructions: their
definition supplies the period and phases. They do not prove a spatial
representation lower bound or assume exponential growth of p_n.

An average loss is particularly misleading. A constant h has P=1 and
E=2 for n>=2, so E/N=2/N tends to zero while the count is wrong for
every n>=2. A numerical or sampled low average is not the certified
global accuracy in (2). Exact rational aggregation avoids that ambiguity.

## 6. Pair features cannot meet even the relaxed loss certificate

The [prefix-aware pair trade](pair-charge-clock-obstruction.md) supplies
fourteen integers d_t with sum d_t=0 and sum t*d_t=4. At every
n=16q+r, q>=1, r in {0,1,2}, it annihilates every sum of arbitrary
functions of at most two augmented cells (occupancy and prefix mass):

    sum_t d_t h(A^t O_n)=0.                             (7)

All times lie between 35 and 379. The established block lift gives a
root-free interval through time 435 after O_n=A^(n-1)R_n; in particular
p_n>=n+435. No large-width orbit enumeration is needed for this fact.

Define the finite integer tails

    c_s=sum_(t>s) d_t,       0<=s<379,
    a_j=sum_(s>j) c_s,       0<=j<379.

Direct integer summation of the fourteen-entry certificate gives

    sum c_s=4,       sum a_j^2=37900734.                 (8)

There is no root in the interval used by (7), so it says
sum_s c_s g(A^(n-1+s)R)=0. Subtract the canonical value one and write
u_t=g(A^t R)-1, with u_0=0. Thus

    sum_s c_s u_(n-1+s)=-4.

Expanding each u_t as the sum of the first t residuals r_j=g(A^(j+1)R)
-g(A^j R), the coefficients are four on the first n-1 edges and then
the a_j in (8). All these edges are distinct because of the root-free
interval. Cauchy--Schwarz therefore gives the all-width lower bound

    E >= 16 / (16(n-1)+37900734)
      = 8 / (8n+18950359).                              (9)

This is an inverse-linear loss floor, not merely a proof that E!=0.
At n=16, S(C_n) times the bound (9) is already greater than one, and
this inequality persists as n increases: Catalan numbers at least double
at each step, while the denominator in (9) grows linearly. Since the
right side of the rounding test (5) is at most one, **no potential in
this augmented-pair class can pass either loss-based rounding test** at
any stated width, regardless of coefficient values or table size.
Already N times (9) exceeds one at n=16 and thereafter, so these
potentials cannot meet even the weaker membership condition E<1/N.

The conclusion is about this certificate interface. It does not say a
pair formula can never output the right two numbers by coincidence or
after being supplied the period, nor does it exclude richer potentials.
It also does not depend on an exponential-period conjecture or ETH.

## 7. Scope of the progress

This relaxes a sufficient representation hypothesis; it is not yet a
subexponential Snaperz counter. The next constructive target can be an
approximately correct compact potential, with the explicit global loss
budget above. The quantitative pair-feature obstruction shows that this
relaxation still requires a richer architecture at infinitely many widths.

## 8. Implementation and verification

[approximate_potential.py](approximate_potential.py) wraps the existing
exact compiler and linear-family solver. It uses rational comparisons
throughout, exposes separate membership and count certificates, rejects
equality at a rounding boundary, and returns no pulse count unless both
readouts pass. Failed tests are inconclusive. Its pair-family bound is
computed from the fourteen-entry integer trade without orbit enumeration.

The [saved audit](results/approximate-potential-counting.json) includes:

* 200 independent permutation-cycle checks, with 183 mixed-cycle cases
  and 4931 literal states. These check the pointwise, period, and
  terminal error bounds; 107 cases certify both integer readouts.
* Twenty sharpness controls, including exact rounding ties and a wrong
  integer period at loss 12/(p(p^2-1)).
* Perturbed Snaperz models at widths 1,2,4,8,12 (width one has zero
  loss), plus a width-four affine family whose exact minimum is positive
  but whose rounded counts are certified. These controls explicitly pay
  for the source canonical orbit; they are not fast constructors.
* A width-four model with certified threshold membership on all fourteen
  states and period readout seven, whereas the true period is six. Its
  count certificate correctly fails.
* Direct augmented-pair cancellation and the new residual dual identity
  at widths 16,17,18,32,33,34,64,130. The finite prefix simulations are
  charged separately from the uniform bound calculation.
* A constant-model control at width fifty whose average loss is 2/C_50,
  whose period readout is one, and which receives no count certificate.

```sh
python approximate_potential_audit.py results/approximate-potential-counting.json
python -m unittest test_approximate_potential test_potential_counter test_algebraic_membership test_binary_power_rank
```

Twenty-six focused tests pass. They include foreign-cycle contamination,
exact-arithmetic input validation, resource-cap failures, a positive
minimum that succeeds by rounding, and a positive minimum that remains
inconclusive. No general nonlinear feasibility solver is implemented.
