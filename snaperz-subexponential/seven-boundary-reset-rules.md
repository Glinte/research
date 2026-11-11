# Complete boundary returns for the three missing small-coordinate cases

For every physical state

    x=(1,1,b,1,a,c,1),      b>=18, a in {4,5,6}, c>=19,

the positive first return to

    Q={(1,1,B,1,A,C,1): B,A,C>=0}

now has an exact endpoint, elapsed-time, terminal-count and head-one-return
formula. There are 49 rules on unbounded residue domains: 17 for a=4,
16 for a=5 and 16 for a=6. Their construction and evaluation have cost
independent of orbit length. Query work is polynomial in the bit length
of the mass, including construction of the finite rule table.

These are complete first returns on the stated source domain. That domain
is not invariant: the targets can have smaller b or a different small
coordinate. The rules therefore do not yet give full periods for the four
channel residues left open by the [closed-cycle theorem](seven-boundary-cycles.md).

Implementation and unbounded compiler: [seven_boundary_reset_rules.py](seven_boundary_reset_rules.py).
Primitive drift proofs: [seven_boundary_drift_certificate.py](seven_boundary_drift_certificate.py).

## 1. Concrete consequences

The a=6 case has a single formula, valid without a residue condition:

    (b,6,c) -> (c-1,b+6,1),
    elapsed=5b+4c+88, terminal visits=21, T returns=30.       (1)

Here triples denote the free coordinates of a Q state. Thus this reset
exchanges the two large parameters and enters the c=1 face. In particular,
the old q parameter, defined through b=4q-2, need not survive.

The other cases depend on b and c modulo four. For example,

    (18,4,24) -> (24,2,20), elapsed=985, visits=86, T=126;
    (18,5,24) -> (17,5,25), elapsed=1833, visits=157, T=234.

The second example leaves b>=18. Each displayed return is the first Q
return, not an arbitrarily chosen occurrence of its endpoint.

The original cubic channel reaches K(q,e,B+7), with e in {2,...,6} and
B>=17. The new table covers its three cases e=4,5,6 for every q>=5.
The e=3 channel residue was already closed. For e=2 the boundary has
c=5k+19 with k>=1; its earlier reset followed by k+2 decrements reaches
a=6, c=5k+15. This table applies there too. Subsequent targets still
require more coverage.

## 2. The wide drift, including its missing boundary value

T is the positive return to physical head one. Write
H(u,A,C,d)=(1,u,1,A,C,d) for a six-cell tail. For u=2 or u>=6,
A>=2, C>=4 and d>=4, eight T steps give

    H(u,A,C,d) -> H(u+4,A,C,d-4).                         (2)

The clock is M+8. The terminal count is four for d=4 or 5, and five
for d>=6. Every pre-state is outside Q; the endpoint belongs to Q
exactly when d=5. The d>=5 cases were proved in the previous boundary
theorem. The two new unbounded d=4 certificates complete the rule.

Put r=floor(d/4) and delta=d mod 4. All r repetitions of (2) can be
replaced by

    endpoint=H(u+4r,A,C,delta),
    elapsed=r(M+8), visits=5r-1_{delta<=1}, T returns=8r.   (3)

No Q state is skipped: delta=1 reaches Q at the final endpoint, and
the other residues have no Q visit during the whole passage.

The compiler also has a separately certified thin drift. For u>=3,
A>=8 and d>=2, six T steps send

    H(u,A,2,d) -> H(u+1,A,2,d-1),

with clock M+8 and terminal count 8+1_{u=3}-1_{d=2}.
There is no earlier Q visit. All d-1 repetitions therefore have clock
(d-1)(M+8), count 8(d-1)+1_{u=3}-1, and 6(d-1) T returns. This rule
is useful on another boundary face. The present 49-rule construction
uses only the wide drift; its thin-drift branch is never entered.

## 3. Finite compilation over infinite domains

Fix a in {4,5,6} and the two input residues b,c modulo four. The initial
domain is the entire quadrant b>=18,c>=19 with those residues, not a
bounded sample. Every live state coordinate is a constant or one original
variable plus an integer offset. Gate cases split the domain by exact
integer inequalities. After every split, its bounds are rounded to the
fixed residues; empty residue domains are discarded.

At each positive step the compiler first splits off states in Q. On
every remaining domain it applies (3) if its complete guard holds;
otherwise it takes one exact T step. The native T step uses the bounded
injection formula, and terminal observations use the separately proved
bounded physical prefix plus possible late singleton visit.

The complete symbolic calculation terminates after at most 148 operations
on any branch, including at most four arithmetic jumps. It examines 3057
symbolic pre-states and produces the 49 terminal rules. Its operation cap
is an assertion: any unclassified domain causes failure, rather than
being omitted or interpreted as a result. The cap is not a finite cutoff
on parameter values.

All splits are exhaustive. In addition, a separate partition check verifies
pairwise disjointness and exact geometric mass one in each residue
quadrant, after mapping its coordinates to nonnegative integers. Every
integer point has positive mass, so this establishes coverage of the full
unbounded source domain. The only quadrant requiring two final boxes is
a=4, b=2 mod 4, c=3 mod 4, split into c=19 and c>=23.

The clock is accumulated as an exact rational polynomial in the basis
1,b,c,b^2,bc,c^2. The endpoint coordinates remain affine; the terminal
count and T count are affine on each rule. Divisions by four occur only
on the fixed residue domains where the quotient is integral. All output
weights are checked to be integral when evaluated. The formulas are
derived by symbolic execution and exact drift summation, not fitted.

The absence of an earlier Q visit holds for every native T step and every
compressed drift. Since Q is contained in the head-one section, no
intermediate ordinary state can supply an omitted Q visit. This proves
positive first-return minimality throughout the compiled program.

## 4. Cost and the remaining closure problem

The compiler's entire input consists of the three fixed values of a and
the sixteen residue pairs. Its 49 rules and coefficient lengths are fixed,
independent of queried mass M. Selecting a rule, evaluating its endpoint
and its degree-two weights therefore costs polynomial work in log(M+2).
No O(M) list, orbit scan or parameter-sized discovery cost is hidden in
the construction.

At fixed M, c=M-b-a-4. Each source rule is consequently a one-dimensional
residue interval; endpoint coordinates are affine in its rank and clock
weights have degree at most two. This is suitable input data for a later
weighted interval construction. Such a construction must also include
all reachable target families. The present module does not invent closing
edges or identify partial passage weights with primitive periods.

The next return targets are the small-c faces (especially c=1), the small-b
targets such as b=3 and b=5. The subsequent
[nested-return compiler](seven-boundary-outer-return.md) covers boundary
a=3 at all b residues in its stated domain, using 153 additional rules.
Its targets can have a=2 at new b residues. The current source families
are not closed, so neither a complete seven-cell counter nor the
growing-width canonical objective is established.

## 5. Verification

Five tests check the unbounded certificates and exact partition, independently
replay three points on every rule with ordinary gates, and compare all
49 binary-parameter controls with a separate numerical execution of the
proved drifts. They also check (1) and guard failures.

The [independent audit](seven_boundary_reset_audit.py) and
[saved results](results/seven-boundary-reset-rules.json) replay all 768
sources with 18<=b<=33, 19<=c<=34 and a=4,5,6. They exercise every rule
and compare the first endpoint, clock, terminal count and T count, using
838944 ordinary sweeps and 5033664 local gates. Eleven source hashes record
the implementation. Each rule also has a control with parameters up to
1003 bits and elapsed time up to 2006 bits. All twelve reset-rule and
closed-boundary regression tests pass. Those binary controls execute the
proved drifts numerically; they are not literal enormous-orbit replays.

```sh
python seven_boundary_reset_rules.py
python seven_boundary_reset_audit.py
python -m unittest test_seven_boundary_reset_rules -q
```
