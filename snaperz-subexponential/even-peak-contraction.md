# An input-dependent contraction of the even canonical cycle

The current research direction is exact transformations of return
computations, rather than further filter or automaton refinements. A
bounded probe first tests whether complete lower ECO cycles provide
cheap reusable building blocks. They do not in the tested examples.
The structural calculation does, however, give a different exact
transformation: a parity-controlled sweep on one fewer coordinate,
with a nonconstant clock and a local terminal-parity observable.

This is not a subexponential counter. The transformed canonical cycle
has p_n-1 states, so direct iteration saves only one step. The new
ingredient is an explicit input-dependent map outside the earlier
straight-line natural-clock language. It also has a signed determinant
identity that isolates the canonical period and terminal parity from
all the other cycles. Evaluating that identity succinctly remains open.

## 1. Delete the last peak on the even sector

Let n>=2 be even, m=n-1, and let S=S_0 union S_1 be the known alternating
sector of C_n. A pair (a,b) is good when either a=0 and b is even, or
both a and b are odd. In S_0 all aligned pairs are good. In S_1 the
head is positive and even, the last coordinate is zero, and all
staggered pairs are good. The ordinary sweep exchanges S_0 and S_1.
The root R_n lies in S_1 and its successor X_n=(n-1,1,0^(n-2)) in S_0.

Write pi for deletion of the rightmost Dyck peak, equivalently retaining
only the first m units of mass and the first m coordinates. Put D_m=pi(S).

**Theorem.** Every y in D_m except R_m has exactly one lift in S.
The only two lifts of R_m are R_n and X_n. Consequently

    pi: S minus {R_n} -> D_m

is a bijection.

**Proof.** Let j be the last occupied coordinate of y. A peak insertion
either increases y_j by one (the top lift), or inserts a singleton at
some k>j, with zeros between and after. In S_0 the last occupied index
is odd; in S_1 it is even. A singleton separated from j by a zero is
impossible: it would finish a pair (0,1), which is not good. Thus the
only possible singleton insertion is at j+1. At most one of that lift
and the top lift can belong to a specified sector.

If j>0, both lifts preserve the head. A positive odd head determines
S_0 and a positive even head determines S_1. Hence at most one lift
lies in their union. If j=0, y=R_m, and direct substitution gives
exactly the two displayed lifts. Both are Catalan. This proves the claim.

An inverse L:D_m->S minus {R_n} is explicit. At y=R_m use X_n.
Otherwise, if j mod 2 equals y_0 mod 2, use the top lift; if they differ,
insert a singleton at j+1. Checking the resulting sector membership
decides y in D_m in O(n) local operations. No orbit is used.

## 2. The contracted map, its clock, and its terminal observable

Let P(y) apply only the gates strictly before y's last occupied cell.
This P is the stopped sweep, not the tail sweep in the earlier A/P/E
operator language. Define on D_m

    B_m(y) = P(y),  if j mod 2 = y_0 mod 2;
             A_m(y), otherwise.                         (1)

Set z_m=(1,m-1,0^(m-2)) for m>=3, and z_1=(1). Define

    t(y)=1+[y=z_m],
    q(y)=[y_0 odd and y_(m-1)=1].                        (2)

**Theorem.** B_m is a permutation of D_m, and

    A_n^{t(y)}(L(y)) = L(B_m(y)),                       (3)

where the exponent means t evaluated at y. There is no intermediate
visit to S minus {R_n}. The number of terminal-one states on this
half-open physical excursion is exactly q(y).

**Proof.** The complete ECO projection theorem says the next projected
state is A_m(y), except that a top lift over a down-height edge projects
to P(y). On an up or flat edge, P(y)=A_m(y), since the remaining gate
has left occupancy zero or one and right occupancy zero. Thus choosing
P on every top lift gives (1). The lift at R_m is the singleton X_n,
consistent with its unequal parities (also when m=1).

The only missing state of S is R_n. Its predecessor is
(1,n-1,0^(n-2)), whose projection is z_m. At this input one extra sweep
passes through R_n and reaches X_n, with the same projection R_m.
Every other step remains in the retained section. First return to a
section of a permutation is a permutation, proving (3) and the clock.

For the observable, a top lift has terminal occupancy zero. A singleton
lift ends in one precisely when j=m-1 and it is in S_0, equivalently
y_(m-1)=1 and y_0 is odd. The omitted root also ends in zero. This gives
q even for the exceptional two-step edge and the n=2 boundary case.

In particular, if ell is the B_m period of R_m and V is the sum of q
on that cycle, then

    p_n=ell+1,  epsilon_n=V mod 2,
    T_n=(1+(V mod 2))*(ell+1)-n+1.                     (4)

The root parent is anchored at A_n R_n rather than R_n; full-cycle
counts do not depend on this phase choice. A direct B evaluator costs
O(n) operations per step and still takes ell=p_n-1 steps.

Do not extend (1) to all of C_m and assume it is a permutation. At m=5
it has only 36 distinct images on the 42 Catalan states. The domain D_m
is part of the theorem. Nor is a further deletion uniquely invertible:
already D_5 has fibres of sizes one through five over C_4. A next
reduction must preserve that additional information.

In fact the root fibre grows at every width. For each odd m>=3, all m
ordinary ECO children of R_(m-1) lie in D_m: R_m itself, and

    y_j=(m-1, 0^(j-1), 1, 0^(m-j-1)),  1<=j<=m-1.

For even j, L(y_j) has the staggered pair (0,2); for odd j it has
the staggered pair (1,1). Its head m-1 is even and all other pairs
are zero, so it lies in S_1. The root's retained lift lies in S_0.
All these states project to R_(m-1), and they exhaust that ECO fibre.
Thus a full-domain next reduction using this same deletion and an
explicit mode set needs at least m modes. An integer fibre coordinate
uses only O(log m) bits, so this is not a lower bound against arithmetic
controllers or a statement that the canonical cycle visits every child.

## 3. A signed determinant ratio isolates the canonical cycle

All A_n cycles in S have even length because the two sectors alternate.
Contracting the single edge through R_n shortens its cycle by one and
does not change any other cycle. Hence B_m has exactly one odd cycle:
its canonical cycle of length ell=p_n-1.

Let M be the signed permutation matrix with

    M_(B(y),y)=(-1)^q(y).

For a cycle C of length k, its determinant factor is
1-sigma_C z^k, where sigma_C is the product of its edge signs. Every
even cycle contributes the same factor to det(I-zM) and det(I+zM).
They cancel as rational functions, leaving the exact identity

    det(I-zM) / det(I+zM)
        = (1-sigma z^ell)/(1+sigma z^ell),             (5)
    sigma=(-1)^epsilon_n.

This is a canonical isolation identity with no supplied canonical
membership labels. It follows from the explicit contracted dynamics
and sector alternation, not a fit to measured periods.

There is a small-output extraction at z=1. Let a,b be the orders of
vanishing there of f=det(I-zM), g=det(I+zM), and let f_a,g_b be their
first nonzero Taylor coefficients about z=1. Then

    a-b=sigma.

If sigma=1, f_a/g_b=-ell/2. If sigma=-1, g_b/f_a=-ell/2. Thus the
valuation difference and one leading-coefficient ratio recover both
required quantities. This avoids specifying a dense degree-ell output
or an exact value at z=2 whose bit length would itself grow with ell.

**Missing construction.** The matrix still has |D_m| exponential in n.
The identity gives no efficient determinant, valuation, or coefficient
ratio algorithm for that implicit matrix. Individual leading coefficients
may be enormous even though their ratio is small. Explicit matrix
construction or a full cycle catalogue would retain the original cost.
An algebraic continuation must exploit the controlled local rule (1)
and cancel the common factors without materializing either determinant.

The [bounded-precision follow-up](modular-determinant-readout.md) now
separates that missing evaluator from the readout. A generic two-phase
construction gives the same cancellation for any signed permutation;
its ratio is equivalent by a fractional-linear transformation to the
root resolvent. Thus cancellation alone is not evidence of special
integrable structure. Conversely, the final count and sign can be
extracted using values and first derivatives in an explicit finite ring
with O(n^2)-bit elements. There is no need to compute the potentially
huge leading Taylor coefficients discussed above.

## 4. Why a complete lower-cycle atlas is not the next constructor

The bijection in section 1 gives an all-even-width cost obstruction:
the physical canonical orbit projects onto exactly p_n-1 distinct lower
states. Therefore a constructor that materializes the lower cycles
containing those projected states must store and process at least
p_n-1 states, even if it knows all cycle identities for free. This is
a period-relative statement; it assumes no exponential growth of p_n.

The finite probe also charges the extra phases needed to close those
lower cycles. At width 24, 941 projected states belong to 17 lower
cycles totalling 79,609 states, versus canonical period 942. At widths
30, 31, and 35, the probe reaches its 300,000-lower-state cap. These
budget failures are not lower bounds for a succinct recursive algebra.

This ends the proposed explicit cycle-atlas experiment. It is not a
reason to keep expanding its budgets. The surviving constructive
direction is an arithmetic or algebraic treatment of conditional maps
such as (1), with independent clocks and observables; no closed recursive
family or subexponential evaluation bound has yet been established.

## 5. Verification and scope

The implementation is `even_peak_contraction.py`; the reproducible audit
is `eco_splice_probe.py`. The saved file
`results/even-peak-contraction.json` includes eight source hashes.

Complete even sectors through physical width twelve give 3,538 reduced
states. Every state is checked against its literal one- or two-sweep
physical excursion, including endpoint, first return, and the full
terminal-one count. This costs 37,240 physical gate evaluations. Every
reduced permutation has exactly one odd cycle. Computing the two
determinant orders and leading coefficients from all its cycle factors
recovers the correct canonical period and parity without selecting a
canonical factor in the extraction. That finite catalogue is explicitly
paid; it is not the missing succinct determinant algorithm.

The matrix identity (5) has a separate check by rational Gaussian
elimination on the actual signed matrices through width eight, at z=2
and z=3/2. It does not reuse the cycle-product determinant formula.
Nineteen canonical controls, all even widths through thirty and widths
32, 40, 48, 50, agree with independent physical period/midpoint counters.
The contracted counters execute 603,713 steps in total, exposing rather
than hiding the retained long-cycle work.

The five lower-cycle probes record upper-orbit discovery, extra scans
for classifying joining events, completed lower cycles, and unfinished
lower cycles separately. Neither an upper discovery cap nor a lower
catalogue cap yields a claimed completed count.

Reproduce the audit and the 25 focused and dependency tests with:

```sh
python eco_splice_probe.py
python -m unittest test_even_peak_contraction test_mass_prefix test_local_score_obstruction
```

This transformation currently applies only to even physical widths.
The original objective still concerns every width. Further work needs
a recursively usable arithmetic or algebraic construction, with its
total construction cost included; another finite catalogue or another
single-coordinate reduction alone would not meet that objective.
