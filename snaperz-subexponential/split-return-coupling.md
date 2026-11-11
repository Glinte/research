# Every canonical leading-one return crosses the product cut

**Outcome of the coupling test.** The product return K=A^(-1)F cannot
be used as an uninterrupted local model on any step of the canonical
F orbit. At every step the first prime factor changes length. Combining
the two alternating coupling steps yields exactly the already known
family P^3 A E, with its existing head-plus-four clock. Thus this attempt
returns to the earlier arithmetic-family bottleneck; it does not provide
a new recursively closed counting algorithm.

Here F=E P is the leading-one return, P is the tail sweep, and K is the
operator of [the split-return calculation](split-return-product.md),
not a reversor. Composition is read right to left.

## 1. An invariant alternating sector

For n>=2 let

    H_n = {x in C_n : x_0=1},
    Z_n = {x in C_n : x_1=0}.

These sets are disjoint: a Catalan state with head one must have a
positive second coordinate. Both have size c_(n-1), using the bijections
(1)||y and (y_0+1,0,y_1,...), respectively.

**Theorem.** F exchanges H_n and Z_n. In particular its root orbit
lies in their union and alternates between them at every step.

For x=(1)||y, the tail sweep gives (1)||A(y). E equals A on a head-one
state, so

    F((1)||y) = A((1)||A(y)).

The first gate makes the second coordinate zero and the first at least
two. Hence this image is in Z_n.

For x=(a+1,0,z), put y=(a,z) in C_(n-1). The existing injection identity

    E(a+1,0,w) = (1)||E(a,A(w))

and the inactive tail-head gate give

    F(a+1,0,z) = (1)||E(a,A^2(z)).                       (1)

Thus F maps Z_n into H_n. Its bijectivity and the equal finite sizes
make both inclusions equalities. R_n is in Z_n, proving the orbit claim.

Every H_n state has first prime length one; every Z_n state has first
prime length at least two. The first-prime length therefore changes at
**every** canonical F step. In contrast, K preserves that length on its
whole domain. Consequently F(x) differs from K^j(x) for every integer j
and every x on this canonical F orbit.

This rules out skipping a canonical F step using only a power of the
fixed first-prime product return. It does not rule out a coupled block
identity involving additional operators or a changing decomposition.

## 2. Two coupling steps recover the old arithmetic family exactly

Use raw reduced coordinates y=(a,z) for x=(a+1,0,z) in Z_n. Equation
(1) and the H_n formula give the raw two-step map

    M = P A E P^2.

Normalize the reduced coordinate by v=P^2 y. The induced map becomes

    P^2 M P^(-2) = P^3 A E = F_(3,1).                  (2)

P fixes the head, so the two F-return clocks are a+2 and 2. Their sum
is a+4, exactly the natural clock of F_(3,1). The root reduces to the
smaller root because all tail powers fix it.

This is a legitimate one-coordinate contraction of the F state, but
it is the previously certified two-zero return of the original physical
sweep. The [arithmetic-family work](arithmetic-induction-closure.md) has
already followed this reduction to the unresolved positive-power family.
Renaming (2) as a tree coupling rule does not remove that retained work.

## 3. The physical section and terminal-parity transport

For a normalized v=(a,z) in C_m, define

    D(v) = (a+1,0,A^(-2)z),
    C(v) = (1)||D(v),
    Q(v) = (a+2,0,0,A^(-1)z).

Then A(C(v))=Q(v), and, writing v'=F_(3,1)(v) and t=a+4,

    A^t C(v) = C(v'),       A^t Q(v) = Q(v').            (3)

The first identity is the two successive leading-one returns; the
second follows by shifting the entire excursion one physical sweep.
The Q section is exactly the existing two-zero section.
Alternation makes two F steps the first positive return to Z, so these
are also first returns to their respective C and Q sections.

Let V_C and V_Q count the physical terminal-one bits at the t input
states of these respective excursions. The shift changes the count by
an endpoint difference:

    V_Q(v) = V_C(v) + C(v')_last - C(v)_last.             (4)

Thus terminal parity transfers with this explicit boundary correction.
It telescopes to zero around a complete induced cycle. The two local
trace counts need not be equal on an individual excursion.

## 4. Verification and decision

The bounded audit checks the alternating-sector theorem on every sector
state through width 9, and (2)--(4) on every reduced Catalan state
through width 8. It independently replays the physical excursions,
checks their first-return conditions, and charges all gates. No large
canonical orbit or product period is an input to these checks.

Reproduce the checks with

    python -m unittest test_split_coupling test_split_return
    python split_coupling_audit.py > results/split-return-coupling.json

The [saved audit](results/split-return-coupling.json) includes source
hashes. The parity test includes nonzero endpoint corrections; it does
not silently assume that the two shifted local traces have equal counts.

Close direct transfer of the K-product shortcut here. Its split-input
lcm construction remains valid, but the canonical F orbit lies entirely
on coupling transitions. Two-step elimination reproduces the old map.
A subsequent proposal needs a new identity for coupled blocks, with
its construction cost and clock, or a different construction altogether.
This conclusion is about this proposed shortcut, not a lower bound on
general canonical counting time or on the growth of p_n.
