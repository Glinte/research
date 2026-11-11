# Polynomial shear lifts cannot give short circuits for global long powers

The compact [paired-register lift](finite-polynomial-group-obstruction.md)
has a stronger limitation than infinite ambient order: its exact global
t-step map needs **Omega(t log n) arithmetic gates**. The same is true
of its ambient terminal-coordinate query, and of the cumulative terminal
sum once t is larger than a constant. Division and arbitrary constants
are allowed. This rules out fast global powering of this lift, even
when each requested horizon gets a separately constructed circuit.

A more general result covers every scalar polynomial version of the
same reversible construction. If f and g interpolate a non-involutive
permutation of finitely many distinct real numbers and its inverse,
then the lift

    Phi(x,y) = (y+f(x), x-g(y+f(x)))                        (1)

requires at least t+1 binary arithmetic gates to represent Phi^t as a
rational function. This holds for **every** choice of the interpolating
polynomials, without a degree or constructor-size restriction. In
particular it applies to a scalar encoding of a canonical cycle with
period greater than two, even if its interpolants are supplied for free.

These are global-function statements. A circuit required to agree only
on encoded Catalan states can use different polynomials of much smaller
degree. The theorem does not exclude that approach, an implicit quotient
calculation, or a scalar period algorithm that avoids global iteration.
It supplies no growth lower bound for p_n.

## 1. The lift is conjugate to a second-order polynomial recurrence

Set h=f-g and V_f(x,y)=(x,y+f(x)). Direct substitution gives

    V_f Phi V_f^-1(x,y) = (y, x+h(y)).                      (2)

This is a generalized Hénon form when deg h>=2. The classical setting
is described by [Friedland and Milnor](https://homepages.math.uic.edu/~friedlan/friedmilnor.pdf).
Here both the conjugacy and the necessary degree calculation are proved
directly; no entropy or classification theorem is needed.

Write (u_j,v_j)=Phi^j(x,y). From (1),

    u_0=x,           u_1=y+f(x),
    u_(j+1)=u_(j-1)+h(u_j),       j>=1,
    v_j=u_(j-1)-g(u_j),           j>=1.                    (3)

Let a=deg f, b=deg g, m=deg h, and suppose a,b,m>=2. Induction gives

    deg u_j = a m^(j-1),
    deg v_j = a b m^(j-1),         j>=1.                   (4)

At each recurrence step the composed h term has strictly larger degree
than the other summand, so cancellation of its highest term is impossible.
The same strict comparison applies to g(u_j). These degrees also hold
on the line y=0; no multivariate genericity assumption is involved.

## 2. Non-involutive finite real permutations force all three degrees

Let S be a finite set of distinct real numbers, let sigma permute S,
and suppose f(s)=sigma(s), g(s)=sigma^-1(s). If f were affine, it would
be an increasing or decreasing bijection of the ordered finite set S.
It would therefore be the identity or order reversal, both involutions.
Thus a>=2 when sigma is not an involution, and the same argument gives
b>=2.

Suppose h(s)=alpha*s+beta with h affine. Its values on S are real, so
alpha and beta are real. Summing over S gives beta=-alpha*mean(S).
Now

    sum_(s in S) (s-mean(S)) [sigma(s)-sigma^-1(s)] = 0,    (5)

because reindexing one cross-product sum by sigma makes it the other.
Substituting the affine expression gives

    alpha sum_(s in S) (s-mean(S))^2 = 0.

The sum of squares is positive, so alpha=beta=0. Hence sigma=sigma^-1,
a contradiction. Therefore m>=2. This proves the hypothesis needed
for (4), even when f and g have arbitrary additional terms vanishing
on S. For complex coefficients the same argument applies: an affine
function real at two distinct real points has real coefficients.

The real-domain condition matters. For example, on F_3 the non-involutive
three-cycle s->s+1 has affine forward and inverse interpolants. The
real ordering and positive sum of squares cannot be replaced by a
finite-field argument.

## 3. Exponential degree forces a linear circuit size

Consider a straight-line arithmetic circuit with variable and scalar
inputs, binary +,-,*,/ gates, and no free power, composition, comparison,
or iteration instruction. It must represent the requested map as a
rational function, not merely at finitely many selected points.

After s arithmetic gates, every value can be written as a quotient of
polynomials whose numerator and denominator degrees are at most 2^s.
This follows inductively by writing each operation over a common
denominator: the new degree is at most the sum of the two previous
degree bounds. Reduction by common factors can only decrease degrees.
If the final rational function is a polynomial P, its reduced
denominator is constant, and deg P<=2^s.

By (4), a circuit for Phi^t must therefore satisfy

    s >= log2(a b m^(t-1)) >= t+1.                        (6)

The circuit may depend on t, share arbitrary intermediate results, and
use constants of unlimited size. The construction of f and g may be
free. None changes this gate bound. Exponentiation by a supplied
integer must be expanded into its charged arithmetic circuit; treating
it as a free instruction would change the model.

A birational coordinate change cannot remove the bound at zero cost.
If C and C^-1 have total circuit size q, and an s-gate circuit computes
the conjugated t-step map, composing the three circuits computes Phi^t.
Thus q+s>=t+1. This also covers a coordinate change chosen for that
particular horizon, provided both directions are constructed and charged.

## 4. The implemented Snaperz lift has a uniform invariant plane

Let Phi_n be the actual 2n-coordinate lift. Fix a rational mass M and
embed a plane by

    x=(0^(n-2), u, M-u),
    y=(0^(n-2), v, -v).                                   (7)

Both polynomial gate extensions fix (0,b) for every b and preserve
pair mass identically. Thus all leading zeroes stay zero under both
sweep extensions, and (7) is invariant under Phi_n. The restricted
map is precisely (1), where

    f(u)=u-1+delta_0(u)+(M-u+1)delta_1(u),
    g(u)=u+(1-delta_0(u))(1-u delta_0(M-u)).                 (8)

The indicators are the width-n polynomials from the construction.
Their leading coefficients give, for every M and n>=2,

    deg f=n+1,      deg g=deg(f-g)=2n+1.

For example, the leading coefficient of g is (-1)^n/(n!)^2;
that of f is (-1)^n/(n-1)!. They are nonzero, and their degrees differ.
Equation (4) therefore gives the following exact degrees on the plane:

| Requested ambient output | Degree on the plane |
| --- | ---: |
| Complete Phi_n^t, t>=1 | (n+1)(2n+1)^t |
| Last data coordinate at time t>=1 | (n+1)(2n+1)^(t-1) |
| Sum of last data coordinates at times 0,...,t-1, t>=2 | (n+1)(2n+1)^(t-2) |

For the last row, the last data coordinate is M-u_j. These polynomials
have strictly increasing degrees, so the highest-degree summand cannot
cancel. Restriction to an affine plane cannot increase degree. Thus
the displayed quantities lower-bound the degrees of the original
ambient outputs and give Omega(t log n) circuit bounds as t grows.

The [bound calculator](polynomial_power_obstruction.py) keeps these
degrees factored and returns a certified integral lower bound. It never
constructs an exponentially large degree integer or infers a canonical
period from a supplied horizon. The same bounds hold after a charged
birational reparameterization, as in Section 3. Observable bounds concern
the same physical observable expressed in the new input coordinates;
an additional output decoder must also be charged. Summing a different
transformed coordinate would be a different query.

The plane (7) is generally outside the Catalan domain. That is valid
for testing **global polynomial identities**, and is exactly why this
proof does not establish a bound for circuits required to agree only
on encoded Catalan points. Also, the uniform width-n gate extensions
are the implemented ones; specializing later gates to smaller Catalan
fibres could change their off-domain dynamics. No assertion about every
multivariate polynomial extension is made.

## 5. Exact scope controls and the quotient-ring opening

If sigma is an involution, choose f=g to interpolate it. Then (2) is
just the swap, and Phi^2 is globally the identity. This remains true
for nonlinear f. Thus the class contains genuine constant-size global
long-power formulas; the non-involution hypothesis is essential.

For a non-involutive control, take the cycle 0->1->2->0 and

    f(x)=1+(5/2)x-(3/2)x^2,
    g(x)=2-(7/2)x+(3/2)x^2.

Its ambient lift has degree 2^(t+1) at time t>=1. Yet its third power
is the identity on the three encoded points (0,0),(1,0),(2,0).
Given this known three-cycle, any finite-domain query is answered from
t mod 3. Ambient degree therefore cannot be used as a lower bound for
that finite-domain query. The same distinction applies to Snaperz.

Working modulo the ideal of the finite encoded domain can remove the
degree growth. However, materializing its coordinate algebra lists c_n
independent point functions; even the cyclic linear span of the root
indicator under A has dimension exactly p_n, since its p_n translates
are the distinct point indicators on the canonical orbit. Those explicit
linear representations retain the previous state-space cost.

Implicit quotient calculations or aggregate identities need not list
that basis and are not excluded. No subexponential constructor for
such a calculation has been obtained here. Close the proposed route
of globally powering this polynomial lift: its constant-size description
does not compress a long computation into a short arithmetic circuit.
The canonical counting objective remains unresolved.

## 6. Reproduction

```sh
python -m unittest test_polynomial_power -v
python polynomial_power_audit.py results/polynomial-power-obstruction.json
```

Seven tests pass. The audit constructs all 152 permutations of two
through five rational points and their forward/inverse interpolants.
It checks the full polynomial conjugacy in every case and 660 exact
iterate-degree identities for the 110 non-involutions. Those small
tables are charged audit inputs; they are not canonical-orbit data.

Separate checks compare the symbolic pair restrictions with 456
evaluations of the implemented gate extension, verify 114 leading
coefficients, and replay 56 full-vector lift calls on the invariant
planes. Bounded rational polynomial expansions reach degree 405 and
check the cumulative observable as well as endpoints. The involution,
known three-cycle, and nine-point F_3 controls test the stated limits.

The saved large-horizon controls keep the degree factored. For example,
at n=50 and the **supplied** horizon t=10^12, the complete ambient
iterate needs at least 6,000,000,000,006 arithmetic gates under this
model. This is not a claimed Snaperz period. No canonical period is
computed by the audit, and caps never produce a counting conclusion.
