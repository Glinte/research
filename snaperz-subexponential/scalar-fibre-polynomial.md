# Scalar clocks: an exact minimum and a polynomial degree obstruction

**Result.** If a Catalan section target ends in a maximal run of L>=2
ones, its fibre size is at least 2L-2. The existing inverse-prefix test
is necessary and sufficient for equality. This gives a polynomial-time
test for the minimum clock, including on erodible targets; it does not
compute larger clocks.

Separately, an ordinary real polynomial in the physical occupancies
that equals the scalar fibre clock on every width-n Catalan section
target has degree at least floor(n/2)-1 for n>=6. Width-dependent
coefficients are allowed. The same linear degree bound, with an additive
constant loss, holds after restriction to chi=eta=0. These are
**full-domain representation bounds**. The proof does not establish a
degree bound on the erodible domain alone, or a counting-time lower bound.

The later [scalar congruence theorem](scalar-clock-congruence.md) supplies
an erodible-domain obstruction for a different formula class: integer
polynomials of any degree, and odd-denominator rational expressions,
cannot compute section clocks. It also gives a degree bound for
globally integer-valued interior-wait polynomials. Arbitrary real or
rational polynomial formulas on the erodible promise remain outside
those conclusions; the scope distinction above still applies.

## 1. A trailing timer can only lose mass before its collapse

Write I=A^-1, let q(y) be the first positive inverse terminal-one time,
and write y=u||1^L with L maximal and L>=2. If u is nonempty it is
Catalan and ends in zero. The inverse sweep processes gates from right
to left. A change introduced at the first cell of a suffix after its
internal sweep can affect at most one further suffix cell per later
sweep. Thus two suffix evolutions with the same initial state but
different left-boundary actions agree at their last cell for the first
L-1 sweeps.

For 0<=t<=L-1, the actual suffix has the form

    (1+t-r_t, 1^(L-1-t), 0^t),

where r_t counts extractions into the prefix during the first t sweeps.
This follows by induction. Its internal inverse sweep moves one unit
from the following one into its head. The resulting head is positive;
the boundary either does nothing, if the old prefix terminal cell is
zero, or extracts exactly one unit into the prefix. In particular
0<=r_t<=t, so the head never vanishes during this phase. There is no
positive-time section hit through t=L-1. At that time the suffix is

    (L-r, 0^(L-1)),  where r=r_(L-1).

If r=0, the standalone suffix is R_L. Its first inverse terminal-one
time is L-1. Boundary actions cannot change its last cell during those
L-1 further sweeps, so q(y)=2L-2.

If r>0, put b=L-r<L. The standalone suffix is R_b||0^(L-b).
Its trailing zeros stay zero forever: inverse gates (0,0) and (1,0)
are fixed, and the terminal cell of a Catalan R_b orbit is always 0 or 1.
The same rightward propagation bound means that the actual suffix has
last cell zero for another L-1 sweeps. Hence q(y)>2L-2.

Finally, r=0 precisely when no boundary interaction occurs in the first
L-1 sweeps. Until the first interaction, the prefix evolves as I^t u.
Consequently

    q(y)=2L-2  iff  (I^j u)_last=0 for every 0<=j<=L-2.

The empty-prefix condition is vacuous. For L=1 the clock is 1: either
the state has width one or its final inverse gate is (0,1). At most
L-2 prefix inverse sweeps decide the equality case. All costs are
polynomial in the physical width.

## 2. An affine family with one exceptional clock

For m>=3 and a in {1,...,m}, set

    u_a = (a, m-a, 0^(m-2)),
    y_a = u_a || 1^m.

These are width-2m Catalan section targets, affine in a. Their maximal
trailing run is exactly m. For j<=m-2, the last cell of I^j u_a agrees
with that of the standalone suffix (m-a,0^(m-2)): a left-boundary
change cannot reach the last cell of this width-(m-1) suffix before
sweep m-1.

For a>=2 that suffix has mass at most m-2. It is either all zero or
a root followed by at least one inert zero. Its terminal cell stays
zero, so section 1 gives

    q(y_a)=2m-2  for a=2,...,m.

For a=1 the standalone suffix is R_(m-1); its first inverse terminal
one occurs at time m-2. The equality condition therefore fails, and

    q(y_1)>2m-2.

This proof does not evaluate the exceptional clock. It only checks a
linear time horizon. The exceptional target is erodible: its prefix is
R_1||R_(m-1), and root append followed by one appends preserves c=0.
The constant-clock points need not be erodible.

An arbitrary fixed Catalan prefix v may be prepended to every y_a.
The same suffix propagation argument applies without change. This
allows padding to every width and, using R_4 or R_5 as prefix, placing
the entire affine family inside chi=eta=0.

## 3. Degree consequence and its limits

Let P be an exact polynomial clock formula at width 2m. Its restriction
p(a)=P(y_a) is a univariate polynomial of degree at most deg P. The
polynomial p(a)-(2m-2) vanishes at the m-1 distinct points 2,...,m
and is nonzero at 1. Thus deg P>=m-1.

For arbitrary n>=6 choose m=floor(n/2) and prefix either the empty
state or R_1. This gives deg P>=floor(n/2)-1. For the joint-color
restriction, n>=10, choose m=floor((n-4)/2) and prefix R_4 or R_5;
then deg P>=floor((n-4)/2)-1. The argument works over characteristic
zero. It does not automatically give the same bound for modular clocks.

The same proof excludes bounded-degree rational formulas N/D whose
denominator is nonzero at every promised target: N-(2m-2)D has the same
m-1 roots and is nonzero at the exceptional point. Therefore
max(deg N,deg D)>=m-1. Likewise, composing a degree-d polynomial decoder
with occupancy-polynomial features of degree at most e requires de>=m-1.
This does not cover threshold indicators or arbitrary feature maps.

A dense complete polynomial feature basis through the required degree
has exponentially many monomials. However, high degree alone does not
force a large sparse expression or arithmetic circuit. A piecewise
formula can also escape this obstruction. Do not infer an exponential
scalar algorithm lower bound, or an erodible-domain obstruction, from
these statements. A general erodible-domain scalar rank bound remains
open, separately from the proved erodible endpoint-relation rank bound.

For learning, the minimum-clock predicate is now an exact preprocessing
rule. The useful remaining labels are the excess clock and endpoint on
its failure cases, especially the saved expensive canonical queries.
Full-domain low-degree regression cannot be an exact universal formula;
this theorem leaves erodible-only formulas and nonlinear coordinates open.

## 4. Finite checks and the remaining scalar question

The [audit](results/scalar-fibre-audit.json) checks the minimum-clock
equivalence on all 23714 section targets through width eleven. Its
reference labels come from full forward endpoint tables, charging 82499
physical sweeps. It separately checks every shrinking-timer intermediate
state. Bounded inverse probes check 3268 affine witnesses with m=3,...,40
and prefixes empty, R_1, R_4, R_5, reaching width 85. These cost 170544
inverse sweeps and 10659912 gates. They do not evaluate the exceptional
long clocks; the proof requires only absence of a hit through 2m-2.

The erodible restriction is a real remaining gap. The joint-color
witness `(4,0,0,0,2,2,0,0,1,1,1,1)` has surviving core width eight.
Prepending R_2 to the unpadded affine prefixes is not a general repair:
it works for every a through m=12, but `(2,0,2,11,0^11)` is a shielded
width-15 state. Both scope controls are independently classified in the
audit. No inference from those first twelve widths is used in the proof.

For a separate erodible scalar control, let

    D_0=(1,1), D_1=(2,0),
    z_(s,t)=R_4 || D_(s_1)...D_(s_r) || D_(t_1)...D_(t_r)
            || R_2 || 1^3,
    Q_r[s,t]=q(z_(s,t)),  s,t in {0,1}^r.

Every cross target is erodible with chi=eta=0, by repeated root appends
and final one appends. Unlike the constant-clock witnesses in the
endpoint-rank theorem, these scalar clocks are nonconstant. The saved
matrices have full rank modulo 1000003:

| r | Width | Matrix size and rank | Literal inverse sweeps for labels |
| ---: | ---: | ---: | ---: |
| 1 | 13 | 2 | 381 |
| 2 | 17 | 4 | 5435 |
| 3 | 21 | 8 | 71156 |
| 4 | 25 | 16 | 778435 |

For example Q_1 is `[[52,76],[226,27]]`. Nonzero modular determinants
also prove full rational rank at these four sizes. This is finite
evidence only: no full-rank recurrence or all-r lower bound is proved.
The audit retains all matrix entries and charges the long clock-label
generation; a compact target constructor is not a fast label generator.

The three saved width-50 exceptions normalize after L-1 inverse sweeps
to deficient root suffixes with (L,r)=(6,3),(10,1),(10,1). Their remaining
reference clocks are 293547,1393,1393. The normalized states and source
artifact hash are saved, with 23 sweeps and 1127 gates charged for the
normalization. Their original long-clock labels are explicitly reused,
not newly computed. This gives a concrete surplus-prefix/deficient-suffix
input form for further exact rules; the normalization itself saves only
a linear number of steps.

[scalar_fibre_audit.py](scalar_fibre_audit.py) generates the checks.
Four focused tests verify the timer formula against forward fibres,
the affine witnesses and domain failures, the saved ranks and independent
forward-cycle labels at r=1, and the canonical normalization provenance.

```sh
python scalar_fibre_audit.py results/scalar-fibre-audit.json
python -m unittest test_scalar_fibre_audit test_inverse_silence_counting
```
