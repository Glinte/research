# Every uniform finite-range additive conservation law is mass

The [nearest-neighbor result](local-density-conservation.md) extends to
**every finite support**, with arbitrary nonlinear dependence on all the
occupancies and coefficients in any abelian group. The proof uses only
the prescribed Snaperz sweep. It does not require individual gates to
preserve the observable.

Let h be a function of r consecutive nonnegative integer occupancies,
where r>=1 is fixed and h(0,...,0)=0. On a finite word x, extended by zeros
on both sides, define

    Q_h(x) = sum_i h(x_i,...,x_(i+r-1)).

**Theorem.** If Q_h is conserved by the ordinary sweep on every Catalan
state, at every width, then for one group element c,

    Q_h(x) = c * sum_i x_i

on every finite word x. Equivalently,

    h(w) = c*w_0 + u(w_1,...,w_(r-1)) - u(w_0,...,w_(r-2)).     (1)

Thus the entire class of uniform additive local conservation laws carries
no orbit information beyond total mass. Finite nonlinear combinations of
such conserved quantities remain constant at fixed mass. This includes
modular charges, not just real or rational linear-algebra searches.

This is not an impossibility theorem for the canonical counter. It does
not cover densities chosen separately for each width, boundary-specific
or nonlocal functions, canonical-only conservation, equivariant quantities,
or false-positive filters that need not be conserved on every cycle. Nor
does it prove nonintegrability or a lower bound on the canonical period.

The [autonomy follow-up](local-autonomy.md) now also settles summaries
that change under a closed update: if the same uniform additive local
summary satisfies Q(Ax)=F_n(Q(x)) on every C_n, even with arbitrary nonlinear
F_n, it is still just mass. Changes depending on additional state or
boundary information are not covered by that closed-update requirement.

## 1. Normalize the density

The locality bridge proved in the preceding note converts all-width
Catalan conservation to conservation on arbitrary zero-padded finite
words. It uses the separated Catalan embedding

    (H) 0^(r+1) x 0^m,    H=r+length(x)+2,    m=sum x,

and subtracts conservation on the isolated root R_H.

Now put, for a length-r word w,

    q(w) = Q_h(w)-Q_h(w_1,...,w_(r-1)).                       (2)

Adding a leftmost cell changes only windows within distance r of it.
Consequently q has support r, q(0,...) is identically zero, and

    Q_h(x) = sum_(i>=0) q(x_i,...,x_(i+r-1)).                 (3)

Only finitely many summands are nonzero. In particular this change of
density preserves the observable exactly. More explicitly,

    q(w)=h(w)+u(w_0,...,w_(r-2))-u(w_1,...,w_(r-1)),
    u(v)=sum_(j=1)^(r-1) h(0^j,v_0,...,v_(r-j-1)).           (4)

The empty sum handles r=1. No division is needed.

## 2. A prefix identity from the prescribed sweep

Suppose r>=2. Let b be a cell, z a word of length r-2, and u an additional
cell. The first gate of (1,b,z,u) produces (b+1,0); the zero in the second
position leaves the remaining word to undergo its ordinary sweep. Thus

    A(1,b,z,u) = (b+1,0,A(z,u)),

where trailing zeros can be freely appended. Subtract conservation on
(z,u), and use q(0,...)=0. This gives

    q(1,b,z) + q(b,z,u)
        = q(b+1,0, first_(r-2)(A(z,u))).                    (5)

The first term on the left does not depend on u. For two values u,v,
equation (5) therefore transfers the last-coordinate difference of q
to the difference on the right.

## 3. Each transfer removes a possible interaction

For r=2 the right side of (5) has no dependence on u, so the last
coordinate is immediately irrelevant. For r>=3, sweep just the internal
gates of z. Write the result as (y,a), with a the final carry. The first
r-2 outputs of A(z,u) are

    (y,0)       if a=0,
    (y,u+1)     if a=1,
    (y,a-1)     if a>=2.

If a is not one, the difference vanishes. If a=1, equation (5) gives

    q(b,z,u)-q(b,z,v)
      = q(b+1,0,y,u+1)-q(b+1,0,y,v+1).                    (6)

This has the same form with the new prefix (b+1,0,y). Its tail has one
less unit of mass, since sum(z)=sum(y)+1. More strongly, the number of
leading zeros in that tail increases by at least one: internal sweeps
cannot remove leading zeros, and the transformation prepends another.

There are only r-2 tail positions. After at most r-2 resetting transfers,
the tail must be all zero and the next carry cannot be one. Hence the
difference is zero. The entire argument uses at most r-1 applications
of (5), independently of the sizes of any occupancies.

Thus q is independent of its last coordinate. It is now a normalized
density of support r-1 representing exactly the same conserved observable.
Repeat until the density is a unary function F(a), with F(0)=0. The
one-sweep identity

    (1,b) -> (b+1,0)

implies F(b+1)=F(1)+F(b), so F(a)=a*F(1) for every nonnegative integer a.
Equations (3) and (4) prove the theorem and the normal form (1).

## 4. Finite certificates and an explicit mass bound

The argument supplies a formal identity even for a density that is NOT
conserved. Write E(x)=Q_h(Ax)-Q_h(x). One transfer satisfies

    D_in-D_out = E(z,u)-E(z,v)-E(1,b,z,u)+E(1,b,z,v).       (7)

When the carry is not one, D_out=0. Iterating (7) expresses any
last-coordinate difference of the normalized density as at most 4(r-1)
actual full-sweep defects, with integer coefficients +1 or -1. Every
source has width at most r+1. If both compared windows have mass at
most M, every source has mass at most M+r-1: a reset keeps the prefix
mass fixed and increases both compared rightmost values by one.

This gives a finite version of the theorem. Put

    K = M + r(r-1)/2,    M>=1.

If Q_h is conserved on every finite word of width at most r+1 and mass
at most K, then (1) holds on every density window of mass at most M.
To prove this, reducing support s to s-1 spends at most s-1 units of
the available mass cap. The accumulated loss is r(r-1)/2. At each
stage equality of the old and reduced observables holds on arbitrary
words within the reduced mass cap, so conservation on the shorter
probes is inherited. The final unary probes have width two and mass
at most M.

Using the locality bridge, it is sufficient instead to assume conservation
on all Catalan states through mass

    M + r(r-1)/2 + 2r+3.                                  (8)

The additional term is the largest required isolated head H. These
finite bounds are sufficient, not claimed optimal. No fixed-cutoff rank
calculation or presumed eventual stabilization is used.

The implementation in [local_range_reduction.py](local_range_reduction.py)
constructs (7) and checks it as an identity between integer coefficient
vectors on the original density table. Thus its checks range over every
possible density value, rather than random candidate densities. It can
also turn a supplied nonzero last-coordinate difference into a genuine
Catalan transition violating conservation.

The compact-cycle charges from the previous note do not contradict this
theorem: they conserve only below a mass cutoff. They now have an
all-support structural obstruction to extension, over every abelian
coefficient group, rather than only the previously certified fields.

## 5. Constructing a violation from any non-mass window

The `conservation_witness` routine accepts an exact density oracle and
a window w for which the normalized value differs from c*w_0, where
c=Q_h(1). It returns an actual finite-word violation and an actual
Catalan violation, within the bounds above. It does not enumerate an
orbit or the density table.

Define q_s(v)=q(v,0^(r-s)) for 1<=s<=r. Telescoping the successive
supports shows that either some last-coordinate difference is nonzero,
or the unary residual q_1(w_0)-c*w_0 is nonzero. Equation (7) turns the
first case into a nonzero defect E_s. In the unary case, binary search
on the endpoints of a nonzero difference of F(a)-ca finds a violated
probe (1,b). No monotonicity is needed: at least one half of a nonzero
endpoint difference remains nonzero.

To raise a defect from support s to s+1, use

    E_s(x) = E_(s+1)(x)
             + sum_(windows of x) D_(s+1)
             - sum_(windows of Ax) D_(s+1).

Either E_(s+1)(x) is already nonzero, or one of the displayed window
differences is nonzero. Equation (7) converts that difference to a
defect at support s+1. Continue until support r, whose observable equals
the original Q_h. This adaptive construction follows one nonzero term
at each stage; it does not expand an exponentially branching proof tree.

There are O(r^2) tested defects and O(log(M+1)) unary bisection steps.
Each defect uses O(r) normalized-density queries, each of which uses
O(r) original-density queries. Thus O(r^4+r*log(M+1)) density queries
suffice, with polynomial coordinate arithmetic. The cost of evaluating
the supplied density and operating on its returned values is additional.
All generated occupancies have O(log(M+r+1)) bits.

The final Catalan embedding is retained as a short prefix and a trailing
zero count. Its total width is bounded by (8), but need not be expanded.
The head and the source word evolve independently across the separating
zeros, so both endpoints and their defect can be constructed in compressed
form. The literal helper `last_coordinate_witness` also exists for small
examples; it materializes its Catalan sources and must pay their width.

Returning no witness means only that the supplied window has the mass
normal form. It does not certify the density on an unexamined infinite
domain. Conversely, any charge value Q_h(x) different from c*sum(x)
supplies a non-mass normalized window by (3).

## 6. Consequences for invariant-based recognition and local embeddings

Any collection of conserved observables in this class gives identical
values on all states of a fixed mass. Therefore a recognizer using only
these values cannot distinguish canonical from foreign cycles. Nor can
such values determine the period of an arbitrary input cycle: at mass
four the canonical root (4,0,0,0) has period six, while (1,2,1,0) lies on
a foreign cycle of period three. This is an obstruction to the specified
invariant-only interface, not to computing the canonical period from n
by other means.

There is also a consequence for the proposed change-of-structure route.
Suppose a uniform, translation-equivariant local encoding maps vacuum to
vacuum and intertwines Snaperz sweeps with another dynamics. A finite-range
additive conserved charge of the target pulls back to a finite-range
additive conserved charge here: simply compose its density with the local
encoding. The pullback must therefore be a multiple of mass. In particular
any proposed encoding that gives two equal-mass Snaperz states different
values of such a target charge cannot satisfy all these assumptions.
An embedding whose image has degenerate target charges is not excluded,
and neither are nonlocal or boundary-dependent encodings.

This distinguishes the present result from a general claim about
integrability. For comparison, [Gombor and Pozsgay](https://arxiv.org/abs/2112.01854)
prove extensive families of local conserved charges for a class of
Yang-Baxter block cellular automata. The theorem here excludes importing
nontrivial charges of that uniform additive finite-range form. It does
not transfer a classification from their models, or rule out all algebraic
interpretations of Snaperz.

## 7. Independent verification

Eight tests pass. The [independent audit](results/all-range-local-conservation.json)
reconstructs 9,006 coefficient identities using a separate window
enumeration and scalar sweep, with 158,148 verification gates. These
identities cover every possible density assignment on their tested
windows. Another 32 controls attain the maximum r-1 transfer steps,
through support 34, including very large compared occupancies.

Of 3,955 candidate windows for the audited nonlinear densities over the
integers and moduli 2,4,6,17, the constructor supplies 911 nonzero
counterexamples. Independent scalar replay and exact charge evaluation
verify every result, including both ways of raising a reduced defect to
the original support. Four controls reject the earlier compact-cycle
densities and return Catalan witnesses of widths 14,18,27,28.

A density whose first unary defect occurs at occupancy 10^100+17 supplies
a Catalan witness of width 10^100+25. Construction uses 1,359 density
queries, 333 bisection steps, and ten scalar gates, with zero full-state
materializations. An independent eleven-gate active-prefix replay checks
the claimed transition and its nonzero charge defect. This verifies the
compressed representation; it is not a canonical counting benchmark.

Run `python -m unittest test_local_range_reduction` and
`python local_range_reduction_audit.py` to reproduce the checks. The audit
includes source hashes and the exact witnesses. The proof, rather than
the finite sample, establishes the all-range and all-occupancy statements.
