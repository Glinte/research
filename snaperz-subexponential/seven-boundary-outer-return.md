# A nested boundary passage and complete a=3 return rules

The division-by-three transfer alone did not finish boundary coverage.
Two a=3 residue quadrants contain repeated passages that already include
unbounded eight-return drifts. Those repetitions now have their own exact
summation rule. It closes the first-return construction for every source

    (1,1,b,1,3,c,1),       b>=18, c>=19.                    (1)

The resulting 153 rules compute the positive first return to
Q={(1,1,B,1,A,C,1)}, with its exact endpoint, elapsed time, terminal-one
count and head-one return count. Query work is polynomial in binary mass.
The source family is not invariant, so this is still not a complete-period
algorithm for all seven-cell states or for growing-width canonical inputs.

Code: [symbolic constructor](seven_boundary_symbolic.py),
[nested transfer](seven_boundary_outer_transfer.py), and
[a=3 counter](seven_boundary_a3_rules.py).

## 1. The outer lap

Write

    F(A,C,D)=(1,1,9,1,A,C,D),       M=A+C+D+12.

For A>=17, C>=14, D>=27 and

    A=1 mod 4,       C=2 mod 4,       D=3 mod 4,

there is an exact passage

    F(A,C,D) -> F(A,C+4,D-4).                              (2)

It avoids Q throughout, including both endpoints. Its weights are

    elapsed=((M+8)^2+4)/2,
    terminal visits=5(M+8)/2,
    head-one returns=4M+20.                               (3)

M is even under the guards. In particular the lap's clock depends only
on the total mass, although its internal return gaps vary with all three
parameters.

## 2. Two parameter rotations prove the lap

Consider the broader section consisting of all states of the form F.
Two exact positive first returns to that section are enough. Both avoid
Q, a condition checked separately at every intermediate head-one state.

On the domain of (2), the first return sends

    (A,C,D) -> (C+2,D+7,A-9).

Put R_1=(A+2C+2D+41)/4. Its clock, terminal count and T count are

    R_1(M+8)+6,       5R_1+1,       8R_1-10.              (4)

The symbolic proof uses 139 operations, five of which are complete
arithmetic drifts. It produces one unbounded domain with no unresolved
parameter split.

For the second return, write the input parameters as (U,V,W). Its guard is

    U>=16, V>=34, W>=8,       (U,V,W)=(0,2,0) mod 4.

It sends (U,V,W) to (W+9,U+2,V-11). With R_2=(W+8)/4, its weights are

    R_2(M+8)-4,       5R_2-1,       8R_2-2.               (5)

Its proof needs fifteen operations, including one arithmetic drift, and
again has one final unbounded domain. The first endpoint satisfies this
entire guard: C+2>=16, D+7>=34, A-9>=8, with the required residues.
The verifier checks these inequalities and residue identities explicitly.

Composing the parameter rotations gives (2). At the second input,
R_2=(A-1)/4, hence

    R_1+R_2=(M+8)/2.

Adding (4) and (5) proves all three formulas in (3). The computer-assisted
proof derives both rotations from the existing exact gate, injection and
observation rules, then checks these factored polynomial identities.
No interpolation or finite parameter bound is used.

## 3. Summing all outer repetitions

Set r=(D-23)/4. This is a positive integer on the source domain. Every
one of the r laps satisfies the guard: A stays fixed, C increases by four,
and the last pre-lap D is 27. The complete passage is

    F(A,C,D) -> F(A,C+4r,23),
    elapsed=r[(M+8)^2+4]/2,
    terminal visits=5r(M+8)/2,
    head-one returns=r(4M+20).                            (6)

It remains Q-free. The complete clock is cubic in the parameters, and
the two counts are quadratic; all are evaluated by one division and a
bounded amount of binary arithmetic.

This also gives a first-visit statement. The two rotations are positive
first returns to the F section. Their intervening F state has last
coordinate A-9, which is zero modulo four, whereas every completed lap
has last coordinate three modulo four. The completed-lap D values strictly
decrease by four. Therefore the endpoint in (6) is first visited at the
stated time. No canonical reachability assertion is made for this family.

## 4. Completing the a=3 boundary program

The general constructor tracks source residues modulo twelve, allowing
exact division by three and by four. It combines the wide drift, thin
drift, [three-unit transfer](seven-boundary-three-transfer.md), and (6)
with native head-one returns. The outer passage is tried before the wide
drift that it contains. When Q is reached, that branch terminates.

All coordinates remain constants or original coordinates plus integer
offsets on the domains used here. The constructor rejects a proposed
merger of two independent coordinates instead of silently losing a
parameter. Clock and count weights are sparse exact rational polynomials;
there is no affine-only clock assumption.

For (1), the complete run proves:

* 144 initial residue quadrants and 153 final rules;
* 25217 symbolic pre-states;
* at most 1805 operations and 59 arithmetic jumps on any branch;
* elapsed-time degree at most three, and count degrees at most two.

Only the two quadrants (b,c)=(7,8) or (11,8) modulo twelve need the new
outer jump. Its source guard includes the finite-edge cases A=17; omitting
those cases would leave an unbounded b family unresolved.

Each operation partitions its entire unbounded input domain. A separate
exact disjoint geometric-measure check verifies all terminal boxes against
their initial residue box, including bounded sub-boxes. The cap of 2048
operations is a checked assertion: the constructor would fail if any
domain remained, and all domains terminate below it. It is not a finite
cutoff on b or c.

Q is contained in the head-one section. Native steps are positive first
head-one returns, and every compressed passage has a proved Q-avoidance
property. Thus the generated endpoint is the positive first Q return
among ordinary states, not merely the next endpoint inspected by the
program.

The whole finite constructor and its coefficient sizes are independent
of queried mass. Selecting a rule and evaluating its fixed-degree weights
therefore takes polynomial work in log(M+2), including construction.
For later integer-polynomial interval integration, rational coefficient
denominators can be cleared uniformly across the fixed rule table and
the final sums divided exactly.

## 5. Independent checks and scope

Eight tests verify the unbounded rotations, complete a=3 construction,
ordinary passages and returns, binary controls, old b=2 mod 4 formulas,
input guards, residue guards and explicit cap failure. The outer-lap tests
independently replay 27 single laps and 27 complete repeated passages.

The [separate audit](seven_boundary_a3_audit.py) and
[saved results](results/seven-boundary-a3-rules.json) replay 306 positive
ordinary first returns, exercising every one of the 153 rules. They use
1871625 ordinary sweeps and 11229750 local gates. Seventeen source hashes
record the implementation. Every rule also has a differential control
using a separate numerical execution of the proved jumps, with parameters
up to 1004 bits and clocks up to 3010 bits. Those controls are not literal
enormous-orbit replays.

For example, (b,c)=(67,20) first returns to boundary coordinates
(67,2,21) after 104508 sweeps. The proved table gives 1125330021100242
sweeps for (b,c)=(100003,200000), with endpoint (100003,2,200001).
The latter number is obtained from the exact return formulas, not ordinary
replay. These endpoints illustrate the remaining gap: the a=3 source
family is not invariant, and the next a=2 state can have b=3 mod 4,
outside the old b=4q-2 reset theorem.

The subsequent [bulk passage theorem](seven-boundary-bulk.md) now handles
all Q states whose three free parameters are at least 64, including long
drifts and closed bulk cycles. Return coverage must still include the
small targets above and the other small boundary faces.
A closed first-return system, its complete construction
cost and an integration that counts its entire orbit are still needed.
Even a completed fixed-width-seven solver would need a growing-width
bound before establishing the original exp(o(n)) canonical objective.

```sh
python seven_boundary_outer_transfer.py
python seven_boundary_a3_rules.py
python seven_boundary_a3_audit.py
python -m unittest test_seven_boundary_outer_transfer test_seven_boundary_a3_rules -q
```
