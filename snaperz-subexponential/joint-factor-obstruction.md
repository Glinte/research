# Shared exact sweep and return factors must retain every state

**Theorem.** A common exact autonomous representation of the ordinary
sweep A_n and the leading-one return map F_n=E_n P_n is injective on C_n
if it supports either of these readouts:

- the exact test `x=R_n`;
- the exact F-step duration `x_0+1` in the width-(n+1) physical system.

It therefore has exactly C_n distinct reachable representation values.
An explicit common transition table requires exponential size and
construction work, with no assumption about canonical-period growth.
Adding arbitrary finite phase memory cannot give a smaller exact quotient
under this interface.

This is a state-cardinality and explicit-table obstruction. A lossless
arithmetic encoding can still use O(n) bits, and an implicit algorithm
need not enumerate its distinct values. Return-only representations,
operator-dependent encodings, scheduled uses on restricted domains, and
direct aggregate counting remain outside the theorem.

The [potential follow-up](potential-factor-obstruction.md) removes the
exact root-readout requirement when the quotient instead preserves an
integer root-visit count up to an arbitrary telescoping state potential.
A unit charge on exactly one cycle cannot wrap an integer weighted
quotient, so uniform fibres again force injectivity. Duration alone up
to a potential has a different, cycle-mean criterion; the all-width
singleton-clock proof below does not extend to it automatically.

There is also a lower bound when only canonical parent membership is
retained. At lower width 49 it forces at least

    1088786848674395594133779

common factor states, about 1.09e24, even without a root marker or clock
readout. That finite bound uses a separately computed section count; it
is not an all-width exponential theorem for membership-only factors.

## 1. The representation contract

Let X=C_n and let phi:X -> Q have finite image Q_0=phi(X). The ambient
space Q can be arbitrary, including real vectors, and the maps can depend
on n. Require exact autonomous updates

    phi(A x)=U(phi(x)),       phi(F x)=V(phi(x)).          (1)

There is one shared representation value. U and V need not be linear,
efficient, or supplied as tables. Both A and F permute X, so U and V
map Q_0 onto itself and hence are bijections there. Inverse generator
updates on the image are therefore well defined too.

The previous [joint-transitivity theorem](recursive-invariant-obstruction.md#2-ordinary-and-leading-one-return-dynamics-are-jointly-transitive)
proves that A and F generate a transitive action on X at every width.
Its induction uses the leading-one embedding C(y)=(1)||y and

    A_(n+1)^(y_0+1) C(y) = C(F_n y),
    A_(n+1)^(-1) F_(n+1) C(y) = C(A_n y).

The first identity is the positive section return. The second lifts a
lower ordinary sweep. Together they connect the whole section and then
the whole larger domain. Neither map alone is asserted transitive.

## 2. Uniform fibres and the singleton-readout theorem

**Lemma.** Every fibre phi^(-1)(q), q in Q_0, has the same size h.

**Proof.** Given x,x' in X, joint transitivity supplies a word W in the
two generators and their inverses taking x to x'. By (1), W induces a
bijection on Q_0. The physical permutation W maps the complete fibre of
phi(x) bijectively onto the fibre of phi(x'): the reverse inclusion follows
by applying W^(-1). All fibres therefore have the same size.

Suppose an exactly retained readout has a value assumed by only one
physical state x_*. Its representation fibre is then the singleton
{x_*}, so h=1. The uniform-fibre lemma makes every other fibre a singleton
as well. This proves injectivity.

The root marker has a singleton one-level. The return duration is
`x_0+1`; its maximum n+1 is attained only at R_n because all occupancies
are nonnegative with total mass n. Either readout supplies the singleton
needed for the theorem.

Consequently

    |Q_0| = C_n >= 4^n/((n+1)(2n+1)).                   (2)

Every explicit deterministic common transition table has at least this
many reachable states. Its constructor cannot run in exp(o(n)) time
while writing the table. The same conclusion holds for a model that
first enumerates all these factor values and then counts a selected
root orbit. It is independent of the value or growth of p_n.

The conclusion concerns distinct values, not vector dimension or bit
length. An injective continuous embedding, a compact arithmetic update
program, or the original occupancy coordinates do not require C_n
storage merely because they have C_n possible inputs. No lower bound
for their general evaluation or aggregation time follows from (2).

## 3. Restricting to a domain closed under both updates cannot help

If D contains R_n and is closed under A and F, finite permutation closure
also makes it closed under their inverses. Joint transitivity gives

    D=C_n.                                               (3)

Thus a root-containing restriction cannot avoid (2) while still allowing
both generators arbitrarily. The erodible domain is not such a closed
restriction. For example

    x=(1,3,0,0),       F(x)=(3,0,1,0).

The first state empties under erasure in seven steps; the second has
erasure core four. The finite audit independently verifies both facts.

An algorithm with a prescribed schedule may use A only in certain modes
or at certain states. Its reachable domain need not be closed under every
word in A and F. Such a schedule changes the representation contract and
is not excluded. Nor is a representation supporting F alone on its
canonical cycle. Exact per-step clocks are also stronger than aggregate
clock identities or a weight corrected by a telescoping state potential.

## 4. A divisibility bound for canonical membership alone

Let S be any nonempty subset whose indicator is determined by phi(x).
It is a union of whole fibres. The lemma gives

    h divides |X|,       h divides |S|,
    |Q_0|=|X|/h >= |X|/gcd(|X|,|S|).                    (4)

For the leading-one reduction, let O_n^F be the canonical F_n orbit of
R_n, and write r_n=|O_n^F|. It is precisely the set of lower states y for
which `(1)||y` belongs to the ordinary canonical orbit at width n+1.
Therefore a shared autonomous representation retaining only that
canonical membership bit satisfies

    |Q_0| >= C_n/gcd(C_n,r_n).                           (5)

This does not require the root marker or the duration to be recoverable.
If the gcd is one, the membership bit itself forces full injectivity.
The value r_n may be expensive to obtain; (5) is a representation bound,
not a cheap constructor for it.

Selected exact instances from independent complete physical root laps are:

| Lower width n | Physical width | Physical period | r_n | gcd(C_n,r_n) | Minimum common factor states |
|---:|---:|---:|---:|---:|---:|
| 11 | 12 | 34 | 8 | 2 | 29393 |
| 15 | 16 | 466 | 112 | 1 | 9694845 |
| 31 | 32 | 6590 | 1568 | 7 | 2077805148460987 |
| 49 | 50 | 439822 | 104832 | 468 | 1088786848674395594133779 |

At the last width the target physical lap has 439822 states, while even
the membership-only common factor needs over 10^24 values. This gap is
caused by demanding both autonomous updates throughout the jointly
reachable domain. It is not a lower bound for a canonical F-only index.

Complete finite refinement through width eleven finds an even stronger
phenomenon: for n=3,...,11, the smallest shared factor retaining canonical
F membership is fully injective. The all-width theorem proved here uses
the singleton readout; this stronger membership-only observation is not
extrapolated to all widths or to primitivity of the generated group.

## 5. What the phase-residue investigation established

On an ordinary A cycle of length p, let b_t be the required canonical
parent-membership bit of C(A^t x). If its primitive cyclic word period is
d, every exact autonomous A-factor that supplies this readout needs at
least d phase states on that cycle. Its image is a cycle of some length
q dividing p, and the readout period d divides q. Conversely phase modulo
d realizes exactly d states when the word and phase coordinate are given.

This is the cyclic-clock contract. Taking a chosen representative phase
in {0,...,p-1} modulo k when k does not divide p need not update by a
uniform cyclic increment at the wraparound, so that different interface
must not be silently identified with an autonomous k-state clock.

For sparse marks, their cyclic gap word computes d without expanding p
positions. If the gap word has primitive length s, then d is the sum of
its first s gaps. The [implementation](joint_factor_obstruction.py) uses
linear work in the number of supplied marks, with O(log p)-bit integers.
It still needs the marks, p, and a phase coordinate to be supplied or
constructed. It does not discover them from the original state cheaply.

Phases 0 and n-1 of the lower canonical cycle are always marked:
`C(R_n)=A_(n+1)^(-1)(R_(n+1))` and `C(1^n)=1^(n+1)` are both upper
canonical states. That they are usually the only marks is a finite
observation, not a proved all-width restriction.

Complete physical laps for lower widths 3,...,39 show:

- The lower canonical cycle meets O_n^F only at phases 0 and n-1 in every
  checked width except n=6, where the marks are 0,5,8,11.
- The corresponding bit word has the full lower period except at n=4,
  where it has period three on a six-state cycle.
- At n=31 this demands 115318 explicit phase states although the parent
  physical period is 6590. At n=39 it demands 705972 phase states while
  the parent period is 21606.

These are finite facts, not an all-width two-intersection theorem.
The width-49 child lap hit its two-million-sweep cap. Its completed
width-50 parent lap still proves the last row of (5); no child period or
primitive child readout period is inferred from the unfinished lap.

A large phase period does not force a large arithmetic description.
When the marks are 0 and n-1, a modular counter and two equality tests
describe the readout compactly once p and phase are known. The missing
construction remains significant. The phase-state lower bound must not
be promoted to an arithmetic-description or general runtime bound.

The earlier joint-transitivity theorem also does not hold with an
arbitrary A^k substituted for A. At width four, A^3 and F have a root
component of only seven of the fourteen states. The audit records that
component explicitly. No such unsupported strengthening is used in
sections 1--4.

## 6. Verification and next constructive target

The [audit](results/joint-factor-obstruction.json) records full A and F
tables through width eleven, separately charging their sweeps and local
gates. Partition refinement covers every word in the two generators,
and a separate verifier checks that the final updates and readouts are
well defined. Root-marker and clock factors retain every state.

The controls matter: a constant readout permits one common factor state,
and a root marker under A alone has only p_n+1 states when nonroot cycles
exist. At width eleven the A-only and F-only marker factors have 65 and
9 states respectively, while their common factor has all 58786. A
separate six-state cyclic example attains a nontrivial uniform-fibre
quotient when the readout has no singleton level.

The physical phase-label constructor, the capped child traversal, and
the exact section counts have their own work records. Including the cap,
the phase profiles use 5584483 literal sweeps and 230004490 local gates.
The complete small tables enumerate 82499 states and the five factor
controls process 10578782 refinement rows. None of these enumerations
is presented as an accelerated counter.

    python -m unittest test_joint_factor_obstruction test_recursive_invariant_obstruction
    python joint_factor_audit.py

The constructive search should now favor representations specific to
the required return map, scheduled interfaces with proved conversion
costs, or lossless arithmetic descriptions with efficient aggregation.
An explicit common finite quotient of the ordinary and induced dynamics
cannot supply the desired subexponential method under the stated root
or clock contract. The unrestricted counting objective remains open.
