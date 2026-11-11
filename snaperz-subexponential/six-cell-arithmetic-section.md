# Six cells reduce to a one-parameter section with exact arithmetic clocks

The complete five-cell classification does not extend by retaining its
finite list of cycle types. Six-cell mass shells already have many more
long return cycles. A different reduction does work: outside two smaller
invariant systems and short section cycles, every orbit reaches a section
with only one free integer after fixing the mass.

The first return to this section has an exact endpoint, elapsed time and
integer terminal-one count computable in polynomial work in binary mass.
An arbitrarily long part of the return is compressed by one division by
four. This is a proved transformation of long computations, not a fitted
period formula.

The implemented counter still iterates the new section orbit: its bound
is O(M polylog(M)) at fixed width six and mass M. It is not yet polynomial
in log M, and this fixed-width result does not settle canonical counting
as width grows.

Code: [six_cell_returns.py](six_cell_returns.py).
Exact symbolic certificate: [six_return_certificate.py](six_return_certificate.py).
These are separate from the older six-cell floor-invariant construction.

## 1. The section and the exceptional pieces

Normalize a positive-head ordinary state to (1,z), where z has five
coordinates. The existing saturated injection algorithm performs the
normalization in polynomial binary work. Its head-one first return is

    T(z)=J^(z_0) A_5(0,z_1,z_2,z_3,z_4),    clock z_0+1.

At most four injections are explicit; the rest increment the last cell.
Let S be the set of tails with at least three coordinates at most five.
Remove the two invariant pieces z_0=0 and (z_0,z_1)=(1,0). Their physical
dynamics are respectively an ordinary four-cell suffix and a product of
a two-cycle with an ordinary three-cell suffix; the previous solvers
already count both.

**Entrance theorem.** Every remaining nonnegative tail satisfies at least
one of the following:

* It reaches S in at most eleven T steps.
* It reaches the arithmetic region in Section 2 in at most five T steps.
* It returns to itself in 3,4,5,6,8,9 or 12 T steps.

The final alternative need not assert a primitive return; direct checking
finds the first return within twelve steps. If the cycle is disjoint from
S, this suffices to count its entire period. Between successive head-one
states the ordinary head is greater than one, so summing the section
clocks preserves primitive ordinary periods.

The proof partitions the entire nonnegative integer domain into 741
interval boxes. The exact checker verifies every gate branch and each
symbolic entrance/return identity. It also verifies pairwise disjointness
and coverage without replacing infinity by a large integer: assign the
point z probability 2^(-5-sum(z)). Each box has an explicitly summable
rational mass. The disjoint boxes have total mass exactly one; every
missing integer point would have strictly positive mass.

The certificate has 2 smaller-piece boxes, 446 section-entrance boxes,
6 arithmetic-region boxes and 287 return-identity boxes. All interval
calculations and identities are exact. Finite simulations validate the
implementation independently; they are not the proof of coverage.

## 2. A six-return drift with constant clock and observation

Write

    Y(A,B,C)=(1,A,3,B,C),        A>=10, B>=8, C>=6.

The successive T states are

    (1,A,3,B,C)
    (A,0,2,B,C+2)
    (1,B+2,1,C+4,A-4)
    (B+2,0,C+5,0,A-3)
    (1,C+4,A-2,3,B-2)
    (C+4,0,A-3,3,B)
    (1,A-4,3,B+4,C).

These identities follow by four-injection saturation. Every one of the
six pre-states lies outside S. The elapsed clocks are

    2, A+1, 2, B+3, 2, C+5,

so the macro costs A+B+C+15=M+10 ordinary sweeps, where
M=A+B+C+5 is the full six-cell mass. Its terminal-one counts on the six
excursions are respectively 0,1,0,2,0,1: exactly four visits in total.
The symbolic checker verifies these using the first five pre-states
of each excursion and its only possible late terminal-one visit, at
time six. It does not scan an unbounded excursion.

Set q=floor((A-6)/4), a=A-4q, so 6<=a<=9. After q macros, the next two
T steps give the first entrance into S. Thus the whole passage has

    endpoint = (1, B+4q+2, 1, C+4, a-4),
    elapsed  = q(M+10)+a+3,
    visits   = 4q+1,
    T steps  = 6q+2.

The endpoint is a tail; prepend its ordinary head one. All earlier
states lie outside S: the macro table shows exactly two small coordinates
until the final two-step exit makes a-4<=5. The remaining exit contributes
a+3 sweeps and one terminal-one visit. The formulas therefore give a
first entrance, not merely a convenient later visit.

Combining this formula with the entrance theorem computes any positive
first return from S using at most thirteen explicit T steps and one
division-based jump. Its endpoint, clock and readout are all included.
The runtime stops at the first actual section visit; it does not infer
a first return merely from a symbolic return identity.

For a concrete unbounded example, take q>=1 and the physical section
state (1,10,0,4q+7,3,4), of mass M=4q+25. Its first head-one excursion
costs eleven sweeps, contributes one terminal-one visit, and reaches
Y(4q+6,8,6). The first S return is therefore

    (1,10,0,4q+7,3,4) -> (1,1,4q+10,1,10,2),
    elapsed = 4q^2+35q+20,
    visits = 4q+2,
    head-one returns = 6q+3.

The implementation uses one explicit head-one excursion and one
arithmetic jump for this whole quadratic-time passage. These are first
return gaps, not a claim about the primitive period of this family.

## 3. A finite union of integer intervals

Fix the mass M. A tail in S has at most two coordinates greater than five.
If exactly two are large, choose their positions (at most ten choices)
and the three small coordinates (at most 6^3 choices). If the first large
coordinate is u, the other equals M-1-s-u, where s is the small-coordinate
sum. Thus this chart is an integer interval with endpoints 6 and
M-7-s. There are at most 2160 such interval charts.

With one large coordinate there are at most 5*6^4=6480 singleton charts;
with none there are at most 6^5=7776. Mass and the two excluded invariant
pieces decide which charts are actually present. Their construction and
rank/unrank cost are bounded by a constant number of binary operations,
independent of M; the constants are substantial but finite.

Consequently |S|=O(M). Iterating the new first-return map once around its
primitive cycle gives an exact O(M polylog(M)) counter with O(log(M+1))
working bits. Leading-zero inputs use the complete five-cell solver.
The supplied implementation includes an explicit return cap and raises
on exhaustion rather than presenting a partial clock as a period.

The same reasoning gives a uniform O(M^3) upper bound on every six-cell
ordinary primitive period. Each section gap is O(M^2), and there are
O(M) section states. The smaller pieces, short cycles, and leading-zero
five-cell systems satisfy smaller bounds. This is an upper bound, not
a claim that cubic periods occur.

## 4. Toward interval orbit counting

There is more structure than a linear-sized section list. Split each
interval chart by u modulo four, and write u=4t+r. During any bounded
literal part of a return, each coordinate is an affine function of t
with slope 0 or +/-4. The only unbounded repeat uses
floor((A-6)/4), which is affine in t on this residue chart.

A symbolic compiler can split the t interval at every gate or section
comparison, execute the same bounded return program, and identify its
output chart. Terminal observations use bounded prefixes and threshold
comparisons, so they admit the same splitting. The number of comparisons
is uniformly bounded; no loop over M or a physical clock is required.

The two varying coordinates initially have slopes +4 and -4. Literal
branches move or translate coordinates without duplicating them. The
arithmetic jump either retains these slopes or cancels both. Cancellation
on a multi-point input interval would contradict injectivity of a first
return, so any such branch has at most one point. Hence every non-singleton
output chart coordinate is t'=t+c or t'=-t+c. Its clock and terminal count
are affine functions of t, with O(log(M+1))-bit coefficients.

This proves existence of a uniformly bounded piecewise interval-isometry
description with affine weights, and gives a finite symbolic construction
procedure. The present code implements the pointwise return and its
coverage certificate; it does not yet implement that interval compiler.

The older [interval-pairing proposal](interval-pairing-proposal.md) sought
a compact representation of full-domain Snaperz generators. This new
construction uses an induced section at fixed width. It therefore avoids
the specific full-domain ordering obstructions, without contradicting
them or extending automatically to arbitrary width.

Agol, Hass and Thurston's weighted orbit-counting theorem applies to
explicit interval pairings with piecewise constant weights, and runs
in polynomial time in their descriptions and binary interval size
([primary paper, Section 6](https://arxiv.org/pdf/math/0205057)). Our clocks
are affine, so that theorem cannot simply be invoked unchanged. The
subsequent [affine-weight extension](affine-interval-orbits.md) now proves
and implements the needed orbit-sum operation. The whole interval compiler
and its integration are now implemented and checked in the
[six-cell interval counter](six-cell-interval-counter.md), completing
polynomial binary-mass counting at this fixed width. No canonical
subexponential result has been obtained as width grows.

## 5. Validation

Five tests check the 741-box proof and reject incomplete/overlapping
certificates; compare actual first passages on complete selected mass
shells; replay 252 arithmetic-region passages; exercise all four residues
with 1001-bit-scale parameters; test all certificate boxes at large mass;
and compare the exact counter on complete small six-cell cycles.

The [full-cycle audit](six_return_audit.py), saved in
[results/six-cell-arithmetic-section.json](results/six-cell-arithmetic-section.json),
enumerates all 1947792 six-cell states at masses 0..30, covering 53116
cycles. It compares every cycle's primitive period and terminal count
with the new counter, and checks 232841 first passages at head-one
states outside the smaller pieces. Endpoints, elapsed times, head-one
return counts and terminal-one counts all agree. Another 45415 head-one
states belong to the separately solved smaller pieces.

The reference uses 1947792 ordinary sweeps and 9738960 local gates.
Pointwise return checks use at most nine explicit T steps and one jump
on these shells; the universal theorem allows thirteen. At mass 30 the
longest ordinary period is 2261 and the largest number of section returns
used by the counter is 315. These are finite audit values, not asymptotic
formulas.

All 741 certificate boxes also have large binary controls, reaching
2004-bit entrance clocks with at most twelve explicit T steps. Four
additional actual S inputs test all residues of a long arithmetic passage:
their masses have 1002 bits and their first-return clocks have 2000 bits.
Independent seven-return decompositions check the endpoint, clock and
readout identities using 796 gates. Neither the skipped return sequence
nor its physical time interval is enumerated. Construction/query work is
recorded separately from reference replay. All eleven source hashes
verify, and all 26 related tests pass.

```sh
python six_return_certificate.py
python -m unittest test_six_cell_returns -q
python six_return_audit.py
```
