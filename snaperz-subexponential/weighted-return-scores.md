# Score certificates on weighted return maps

**Result.** Exact counting certificates can be evaluated directly on a
first-return map without expanding its physical excursions. The correct
clock loss divides each squared return residual by its duration. This
is the exact minimum physical clock loss over all intermediate potential
values. Dyadic divisors lose a factor less than two while avoiding
uncontrolled denominators when durations are large binary integers.

For the known sixteen-zero section, every return lasts at least 467
sweeps. The robust membership certificate can therefore allow clock
loss below 9*467/16, rather than the full-domain budget 9/8, while keeping
the same Booleanity, invariance, and counting-error budgets. This is a
conditional counting route. A compact constructor for the needed return
correlations and a uniformly feasible score family remain missing.

## 1. Weighted permutation and observables

Let F permute a finite section Y, with root r. Each y has a positive
integer return duration t(y). An integer q(y) between zero and t(y)
counts a selected observable along the half-open excursion from y to
F(y). If C is the root F-cycle, the required counts are

    P=sum_(y in C) t(y),       V=sum_(y in C) q(y).       (1)

For the terminal-one section, q=1 identically, so V is its number of
visits and P is the ordinary period. For Snaperz n>=2, the pulse count
is (1+(V mod 2))*P-n+1. For the sixteen-zero section, t(y)=y_0+466 in
the certified reduced coordinates; q is the actual number of terminal
ones during that excursion and must be supplied or computed exactly.

Choose positive rational divisors b(y)<=t(y). For scores s and section
potentials H, put

    J_b=sum_(y!=r) (H(Fy)-H(y)-t(y)s(y))^2/b(y).        (2)

Only the root section edge is omitted. No omitted foreign edge or
unverified stopping condition is permitted.

## 2. Exact invariant scores

If s(Fy)=s(y) on all Y and s(r)=1, then

    0 <= sum_Y t s^2-P <= J_b,
    0 <= sum_Y q s^2-V <= J_b.                         (3)

Indeed, s is one on C. On another cycle D it is constant, say a, and
the numerator residuals telescope to -a*W, where W=sum_D t. Weighted
Cauchy--Schwarz gives

    sum_D residual^2/b >= a^2 W^2/(sum_D b) >= a^2 W.

Summing over foreign cycles proves both inequalities because 0<=q<=t.
Thus J_b<1 certifies P and V by flooring the two squared-score sums.
Signed and non-Boolean scores are allowed.

For supplied rational linear score and clock families, invariance and
normalization impose linear constraints, and (2) is a positive semidefinite
quadratic. Exact constrained quadratic minimization therefore decides
whether that family meets this sufficient certificate. It still needs
the exact aggregate coefficients; a tabulated implementation does not
make those aggregates cheap on an exponentially large section.

If H is unrestricted, there is also a sharp cyclewise formula. Write
S_D=sum_D t*s and B_D=sum_D b. On a foreign cycle D the minimum loss
is S_D^2/B_D: choose its edge residuals as -S_D*b/B_D, after which the
required increments of H sum to zero. On the root cycle every included
edge can be made exact. Thus the full minimum is

    min_H J_b = sum_(foreign cycles D) S_D^2/B_D.       (3a)

For an exactly invariant score and b=t, this is precisely the elapsed
squared-readout excess in (3). The clock test is then sharp. Formula
(3a) is not a cheap evaluation rule: obtaining its cycle decomposition
may itself be costly. It also explains why a clock loss alone cannot
isolate arbitrary signed scores, whose weighted cycle means may cancel.

## 3. Why duration division is the exact contraction

Replace each y by t(y) physical phases (y,0),...,(y,t(y)-1), with the
last phase advancing to (Fy,0). Lift s constantly along each excursion
and prescribe h(y,0)=H(y).

For y!=r, the t(y) physical clock residuals sum to

    H(Fy)-H(y)-t(y)s(y).

Their minimum sum of squares is its square divided by t(y). It is
attained by the linear interpolation

    h(y,j)=H(y)+j*(H(Fy)-H(y))/t(y).

On the root excursion, omit the residual at (r,0). Set the remaining
intermediate values backwards from H(Fr), with increments s(r). Their
residuals are all zero; the free first jump absorbs the discrepancy.
This includes t(r)=1, when there are no remaining residuals on that arc.

Therefore, with b=t,

    min_(intermediate h) physical off-root loss = J_t. (4)

This is an exact elimination of intermediate variables, not an
approximation to their dynamics. For b<=t, J_t<=J_b, so a passing (2)
still supplies a physical certificate. The interpolation is an existence
proof and a random-access formula; the implementation need not expand
any of the t(y) phases.

An unweighted visit-count loss using H(Fy)-H(y)-s(y) cannot control
elapsed counts. For two fixed section states r,u, let t(r)=1, t(u)=M,
s(r)=1, s(u)=1/2, H=0. The visit loss is 1/4, but the elapsed squared
readout is 1+M/4. It is wrong by an arbitrarily large amount. In (2)
the correct loss is at least M/4, so it rejects when M>=4.

## 4. Nearly Boolean scores and a larger clock budget

Exact score invariance is optional if the following global bounds hold:

    B=sum_Y t s^2(s-1)^2 <= 9/256,
    I=sum_Y (s(Fy)-s(y))^2 < 1/2,
    s(r)>1/2,
    J_b < 9*rho/16,                                   (5)

where rho is a proved lower bound on the total duration of every foreign
F-cycle. The cheap choice rho=min_Y t is always valid, even when F has
foreign fixed points. A stronger bound needs its own justification.

The Booleanity bound implies each s is within 1/4 of its threshold bit
f=[s>1/2], and

    sum_Y t(s-f)^2 <= (16/9)B.

If f changes around an F-cycle, it changes at least twice, giving I>=1/2.
Hence f is invariant and root acceptance includes C. On any other
accepted cycle D, s>=3/4. Telescoping and weighted Cauchy--Schwarz give

    J_b >= (sum_D t s)^2/(sum_D b)
        >= (9/16) sum_D t >= 9*rho/16,

contradicting (5). Thus f is exactly the root-cycle indicator. With
g(z)=3z^2-2z^3, the cubic bound then gives

    |sum_Y t g(s)-P| <= (56/9)B <= 7/32,
    |sum_Y q g(s)-V| <= (56/9)B <= 7/32.                (6)

Rounding recovers both integers. These are total losses over Y, not
sample averages. The larger clock budget does not relax B or I.

In the sixteen-zero return map, t>=467, so rho=467 is available without
finding any cycle. Its clock budget is 4203/16. Using an unweighted
return-cycle length bound would miss this gain: a single fixed point
of F still represents at least 467 physical states.

## 5. Dyadic normalization and exact arithmetic

For integer t>=1 define b=2^floor(log2(t)). Then

    b<=t<2b,           J_t<=J_b<2J_t when J_t>0.       (7)

Both certificates remain valid. For any fixed score/clock family, the
minimum dyadic loss is between the minimum contracted loss and twice
that minimum (with both zero if the minimum is zero). A model passing
the contracted budget with a factor-two margin therefore passes the
dyadic version as well.

Unlike unrelated denominators t(y), all dyadic denominators divide one
power of two. If max t has L bits, and the supplied score and potential
values have a common denominator D, the loss denominator divides
D^2*2^(L-1). Its bit length is at most 2 log2 D+L. The numerator additionally
needs the bit lengths of the values, weights, and log2|Y|. No sum of
t(y) physical states is required. Constructing exact rational aggregates
still has its own cost; a compact encoding must make that aggregation
possible, not merely evaluate one return query.

## 6. Research consequence

The surviving block family exposes why return-side enumeration is not
automatically cheap. At physical width 48, its words 001, 010, and 011
lie on foreign return cycles with respectively 1,850, 963, and 493
section states and physical periods 869024, 452502, and 231724. The
canonical period is 115198. A cycle-following rejection can therefore
cost more than traversing the canonical cycle. These are finite exact
controls, not growth bounds.

The constructive target is now precise: construct score/clock features
whose weighted moments and return correlations are computable without
listing the section, and satisfy (3) or (5). The sixteen-zero clocks
are known, but neither a uniformly feasible feature family nor a cheap
general return-correlation compiler is supplied here. On the terminal-one
section, q=1 simplifies the observable, while obtaining exact t remains
part of the original hard problem. No subexponential counter follows yet.

## 7. Implementation and finite verification

`weighted_return_scores.py` implements exact rational verification of
both certificates, random access to the minimizing physical clock, and
constrained quadratic synthesis for supplied affine feature tables.
It also minimizes clocks for fixed nearly Boolean scores. All section
rows are read; no claim of compressed construction is made. Invalid
permutations, nonpositive durations, out-of-range observables, floating
point inputs, and exceeded synthesis caps cannot produce a certificate.

`weighted_return_score_audit.py` constructs every return state at residual
widths one through six, decodes it physically, and executes its complete
excursion. Across these widths it checks 196 return edges and 91,764
physical sweeps, including their exact terminal-one counts and the
absence of earlier section returns. A separately executed physical root
counter agrees with every recovered period and observable parity.

The coordinate family has a constant and every indicator [y_i=a] for
0<=a<m, with separate affine coefficients for score and clock. Its exact
constrained optima are:

| Physical width | Section states | Root return visits | Period | Terminal-one visits | Minimum J_t |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 1 | 1 | 467 | 436 | 0 |
| 18 | 2 | 1 | 468 | 218 | 0 |
| 19 | 5 | 2 | 936 | 364 | 0 |
| 20 | 14 | 1 | 470 | 73 | 0 |
| 21 | 42 | 4 | 1874 | 995 | approximately 18552.91139 |
| 22 | 132 | 2 | 940 | 192 | 60869 |

The width-21 minimum is stored as an exact rational in the artifact.
The last two results exclude this whole affine family for the
exact-invariant certificate at those widths. They do not exclude other
scores, the robust route, or the same family at other widths. Successful
positive robust controls use explicitly paid root labels and small
rational perturbations, so they test the theorem without pretending to
discover an efficient membership representation.

The saved audit also reproduces the width-48 foreign periods in section
6 by return-cycle traversal, charging every reduced sweep, and independently
computes the canonical physical period. It does not execute full physical
laps of the three foreign cycles.

Reproduce the artifact and the 31 focused tests with:

```sh
python weighted_return_score_audit.py
python -m unittest test_weighted_return_scores test_invariant_score_counter test_robust_root_isolation
```

The new tests include independent minimization of expanded physical
clocks, the exact cycle-balance optimum (3a), signed invariant scores,
foreign return fixed points, strict budget boundaries, randomized
permutations, dyadic denominator bounds, and binary durations as large
as 10^100 without phase expansion. The artifact is
`results/weighted-return-scores.json`, with hashes of its implementation
and verification sources.
