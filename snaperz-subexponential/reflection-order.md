# Polynomial coordinates for one reflection, and the cost of the other

There is a polynomial-time rank/unrank map for all Catalan states in
which the retiming reflection D has at most two interval-isometry pieces.
This extends the previous fixed-point constructor to the entire domain.
It does not traverse an orbit or store an exponentially large table.

Two explicit choices for the remaining recursive order are considered
below. With ordinary lexicographic fallback, the companion H=A^-1 D
and the sweep A require Theta(C_n) pieces. Using the new order itself
recursively also fails: exponentially many pieces are forced along an
infinite subsequence of widths. These are representation bounds, not
lower bounds on canonical counting or on every order normalizing D.

Implementation: [reflection_order.py](reflection_order.py). The fixed
counts and their generating functions come from
[reflection-fixed-points.md](reflection-fixed-points.md).

## 1. Full head/run coordinates

Let L add a head unit and J=A L. For x in C_n, n>=2, set a=head(x)
and let b be its initial positive-run length (b=n for all ones). Then
there is a unique parked forest z such that

    X_(a,b)(z) = (a, J^(b-1)(0,z)) = x,
    |z|=n-2,  mass(z)=n-a-b+1,  separators(z)=a+b-3.       (1)

The allowed heads satisfy a,b>=1 and 3<=a+b<=n+1. Invert J on the
tail b-1 times to recover (0,z). Inverse injection removes one head
unit after inverse sweep, preserving the suffix inequalities. Conversely
the indicated injections preserve them, and the final total mass gives
the Catalan prefix inequalities. Thus (1) is an exhaustive bijection.

On positive-head words L and J commute. The creation identities
D L=J D, D J=L D, together with D(1,0,z)=(1,0,A D z), give

    D X_(a,b)(z) = X_(b,a)(A D z).                       (2)

For a>1 the ordinary sweep is

    A X_(a,b)(z) = X_(a-1,b+1)(z).                       (3)

Equation (3) is the existing first-return tower, in different notation.
It is not an additional dimension reduction. The order constructed next
need not keep these towers contiguous: already at width three the tower
over (1,1) has ranks 4 and 1. The earlier contiguous-tower obstruction
therefore does not by itself settle this proposal.

## 2. Rank an involution by its pairs

For R_s=A^s D, put N=C_n, f=|Fix(R_s)| and r=(N-f)/2. Order its states
as follows: fixed points in the previous fixed-point order; one chosen
representative of each nontrivial pair; and the partners in reverse order.
If the pair representative has index j, its two full ranks are f+j and
N-1-j. Consequently the ranked reflection is exactly

    i -> i,             0<=i<f;
    i -> N+f-1-i,       f<=i<N.                          (4)

The substantive part is constructing pair representatives without
listing the domain. Reduce phase s to D for even s and H for odd s by
conjugation with A^((s+(s mod 2))/2). These powers are literal and charged.

For D, use (2). When a<b, choose that side of the pair and rank its
arbitrary forest z. When a>b, apply AD to z and swap the heads to
recover the chosen representative. When a=b, the side is decided by
the recursively paired AD-forest. Order these pair branches by increasing
(a,b), a<=b. For H, remove one head unit: H L=L D, so the problem is
the D-action on a forest with one separator.

For a forest y_0||0||...||0||y_k, block j carries reflection phase
s+sum_(i<j)|y_i|. Use its first nonfixed block to choose the side.
Earlier blocks use fixed-point ranks; later blocks are arbitrary. If
the first nonfixed block is on the right, reflect the remaining blocks
as well when normalizing the pair. For a product with first-factor
counts (f_1,r_1) and remaining counts (N_2,r_2), there are

    r_1 N_2 + f_1 r_2                                  (5)

pairs. The total number of arbitrary forests of mass M with k separators is

    B(M,k) = (k+1)/(2M+k+1) * binomial(2M+k+1,M).        (6)

This is the coefficient of the (k+1)-st power of the Catalan generating
function; the usual Catalan coefficient formula gives (6). Exact quotient
and remainder with these counts implement ranking and unranking.

For arbitrary blocks there are two explicit options:

* **Lex fallback:** ordinary Catalan lexicographic rank.
* **Recursive fallback:** this same D-normal rank on each smaller block.

Both use the same fixed-point ordering. Every nonempty recursive call
reduces mass, or splits it between smaller blocks. The recursive fallback
is therefore well founded. There are polynomially many count entries,
all with O(n) bits, and polynomial work per supplied rank. A coarse
bounded-phase construction bound is O(n^3) local gates. The optional
pair-branch cache stores O(n^3) integers, at most O(n^4) bits. This is
not an algorithm for a large binary phase: its literal |s| sweeps remain
part of the cost.

## 3. Lex fallback retains an entire old companion action

Write rho_n for the lex-fallback D-normal rank and lambda_m for ordinary
lex rank. For every v in C_m, put n=m+3 and

    x(v)=(1,2,0)||A_m v.

The first pair branch is (a,b)=(1,2), with forest (1,v). The next is
(1,3), whose leading-empty forest block ranks before its nonempty ones.
Direct substitution in (1) and H=A^-1D gives

    rho_n(x(v)) = f_n + lambda_m(v),
    rho_n(H x(v)) = f_n + C_(n-2) + lambda_m(H_m v).     (7)

Thus two contiguous rank blocks contain the entire lexicographic action
of H_m, with no orbit discovery involved.

That old action has exponentially many forced cuts. Define
Prim(u)=(u_0+1,u_1,...,0), with Prim(empty)=(1). The forest identity
and H L=L D imply, for |u|=k,

    H(Prim(u)||s) = Prim(Du)||A^k D(s).                  (8)

The five C_3 states in lex order are 111,120,201,210,300. Their images
under A^kD, expressed as lex ranks, are:

| k mod 5 | Rank permutation | A bad adjacent source edge |
| --- | --- | --- |
| 0 | 4,2,1,3,0 | 0--1 |
| 1 | 3,1,4,0,2 | 0--1 |
| 2 | 0,4,3,2,1 | 0--1 |
| 3 | 2,3,0,1,4 | 1--2 |
| 4 | 1,0,2,4,3 | 1--2 |

Each u in C_(m-4) gives a distinct adjacent pair in (8) whose images
are not adjacent. In a permutation, every such edge forces an interval
cut. Combining (7) and (8), for all n>=7,

    P_rho(H_n) >= 1+C_(n-7),
    P_rho(A_n) >= C_(n-7).                              (9)

Here P counts disjoint translation/reflection pieces. The second bound
uses H=D A, P(D)<=2, and P(f g)<=P(f)+P(g)-1. The trivial upper bound
is C_n; hence both counts are Theta(C_n).

The proof persists under arbitrary changes outside the two blocks in
(7), and translations or reversals of each whole block. It does not
cover arbitrary reorderings within them. The recursive fallback changes
those internal orders, so it needs a different argument.

## 4. The recursive fallback also forces exponentially many cuts

Now write rho for the recursive-fallback D-normal rank. If v is AD-fixed
of width m, then the width n=m+3 state

    x(v)=(2,1,0)||A v = X_(2,2)(0,v)                    (10)

is D-fixed. These states occur consecutively within the head-two fixed
branch as v runs through the phase-one fixed-point ordering. Moreover

    H x(v)=(3,0,0)||v,
    rho_n(H x(v))=C_n-1-C_(n-2)-rho_m(v).               (11)

For the rank formula, Hx lies on the right of branch (1,3); its normalized
forest is (0,v). The preceding (1,2) branch has C_(n-2) pairs.

Take an odd M>=3, a D-fixed head-two state u of width M, and a phase-M
fixed state w of width four. Set

    v=J(u||0||w),       n=M+8.                          (12)

The forest inside J is D-fixed. Since AD J=J D, v is AD-fixed. For a
fixed u, consecutive w in their phase-M fixed-point ordering give
consecutive v in the phase-one fixed-point ordering, hence consecutive
x(v) in (10).

Write u=X_(2,2)(z_u). The head/run decomposition of (12) is

    v=X_(2,3)(z_u||0||A^-1 w).                         (13)

To verify (13), inject once in the tail of u||0||w, then undo two
tail injections. The deficient prefix remains parked, so the separating
zero stays inert and the remaining suffix receives one inverse sweep.
Equivalently J((0,z_u)||0||A^-1 w)=J(0,z_u)||0||w, which substituted
in (1) proves the displayed equality. Thus, with u fixed, differences
of rho_m(v) are exactly differences of rho_4(A^-1 w). All earlier forest
blocks and their masses are identical.

Only two four-cell seeds are necessary. The first two H-fixed points
in the fixed-point ordering are

    y_0=(1,2,1,0),    y_1=(2,0,2,0).

Their A-cycles and recursive D-normal ranks are

    y_0: 1210 -> 3010 -> 2200 -> 1210,
    ranks: 5, 10, 1;

    y_1: 2020 -> 1300 -> 4000 -> 3100 -> 2110 -> 1111 -> 2020,
    ranks: 12, 3, 9, 8, 7, 6.

For M=2t+1, the first two phase-M fixed points are w_j=A^(t+1)y_j,
so A^-1 w_j=A^t y_j. Their rank pairs, by t modulo six, are

    (5,12), (10,3), (1,9), (5,8), (10,7), (1,6).         (14)

Every difference has absolute value greater than one. Equations
(10)--(14) therefore give one distinct bad adjacent source edge for
every D-fixed head-two u. There are g(M-3,1,1) such prefixes. For
every odd n>=11,

    P_rho(H_n) >= 1+g(n-11,1,1),
    P_rho(A_n) >= g(n-11,1,1).                          (15)

For even q, g(q,1,1)>=h_q by the empty-first-block term. The even
H-fixed generating function has radius 1/sqrt(8), as proved in the
fixed-point theorem. Hence the right side of (15) has exponential
limsup growth at least 2 sqrt(2) as n increases through odd widths.
This already rules out a uniform exp(o(n)) piece bound. No even-width
claim or asymptotic lower bound on the canonical period is needed.

The constructors `embedded_witness` and `recursive_witness` produce
individual witnesses from supplied ranks in polynomial work. They
do not enumerate all witnesses to obtain the lower bounds.

## 5. Scope and consequence

If k partial interval isometries directly cover all nontrivial H-edges,
their domain and image endpoints cut the rank line into at most 4k+1
atoms. H is an isometry on each covered atom and identity on the rest.
Thus P(H)<=4k+1. The lower bounds above force respectively

    k >= ceil(C_(n-7)/4),
    k >= ceil(g(n-11,1,1)/4) on odd n>=11.               (16)

Consequently the explicit interval-pairing route fails for both proposed
orders. This does not exclude other normalizing orders, a different set
of generators for the same orbit relation, auxiliary states, an implicit
recursive algorithm, or a canonical-only restriction. The ranked
terminal observable has not been made simple either. No new pulse
counter follows from (4).

Keep the polynomial full-domain constructor and the exact fixed-point
recursion. Do not make further optimization of these explicit pairing
lists the next research task. The unresolved constructive question is
how to compose the two recursive involutions along the root component,
including its clock, without expanding its path or their interval pieces.

## 6. Verification

The nine dedicated tests cover full rank bijections, head/run coordinates,
parked-forest pair labels, the exact lex embedding, both witness families,
the six finite seed phases, invalid inputs, and large supplied ranks.
Together with the fixed-point, family-reversal, crossing-duality and
common-reversal suites, all 37 tests pass.
The [audit](reflection_order_audit.py), saved in
[results/reflection-order.json](results/reflection-order.json), checks:

* 237140 state/phase/order cases across both versions through width ten;
* all 197 lex witnesses at widths 7--13 and all 463 recursive witnesses
  at odd widths 11--19, including distinctness of their forced cuts;
* 18 supplied large witnesses through width 201 and 64 supplied-rank
  round trips through width 200;
* the exact seed cycles and all eight recorded source hashes.

The full-domain piece counts at width ten are 8974 for H and A with lex
fallback, and 6699 for both with recursive fallback. These finite counts
are diagnostics, not the proof of exponential growth. The small screen
explicitly lists its domain; large constructions do not. Operation ledgers
count selected arithmetic operations and local gates, not all bit work.
No canonical period is computed by this audit.

Reproduce with:

```sh
python -m unittest test_reflection_order -q
python reflection_order_audit.py
```
