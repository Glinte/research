# Controlled peak deletion and a three-state particle carrier

Full and stopped sweeps form an exact recursively closed **one-step**
description. Deleting a rightmost peak chooses the lower control from a
single equality test; an integer fibre records the deleted peak. In
ordered-particle coordinates, every sweep transmits only a velocity in
`{-1,0,1}`. This supplies a concrete boundary rule for further reduction
research. It does not compress a long computation or establish a
subexponential counting algorithm.

This extends the ordinary ECO lift table to stopped sweeps. The older
[mass-prefix result](mass-prefix-obstruction.md) already identified the
two possible projected maps. The additions here are the full controlled
fibre update, its repeated-deletion interpretation, and a bounded carrier
that evaluates the resulting feedback without an explicit fibre catalogue.
This is not a new identification with ordinary whirling; that comparison
was already closed in [Round 53](round53.md).

## 1. Deleting a peak removes the outer control

Let A be the ordinary left-to-right sweep, P the sweep stopping strictly
before the original last occupied coordinate, and pi deletion of the
rightmost unit followed by removal of the final coordinate. For every
Catalan state x of width at least two,

    pi A(x) = pi P(x).                                      (1)

To prove this, first perform the gates defining P. Let j be the original
last occupied coordinate and c the resulting occupancy at j. There is
still no occupancy to its right. If c is zero or one, the remaining full
gates do nothing. If c>=2 and j is not terminal, the next gate moves
exactly one unit to j+1; that singleton cannot advance farther. Deleting
the rightmost unit gives the same state as deleting one of the c units
at j before this final move. At a terminal j there is no remaining gate.
These cases prove (1).

In particular, the information distinguishing A from P is entirely in the
deleted particle after this step. It can affect lower mass labels later;
(1) is not a semiconjugacy pi A = A pi.

## 2. Closed controlled fibre rule

For a width-m base y, write h=m-lastpos(y). Its ECO children lambda(y,r)
have 0<=r<=h. At r=h add a unit to the final occupied segment; at r<h
place a singleton at coordinate m-r. Every child has height r+1.

For either upper control U in {A,P}, the next base is

    y' = A(y), if r<h;
         P(y), if r=h.                                     (2)

For r<h the added singleton is to the right of the base. The ordinary
base updates run before it, giving A(y) after deletion. For r=h the extra
unit prevents the base's last unit from being pushed out of its final
segment: deletion gives P(y). Equation (1) makes the same conclusion
valid for a stopped upper sweep.

Put delta=h(A(y))-h(y), which lies in {-1,0,1}. The updated fibre is:

| Condition | Upper A: r' | Upper P: r' |
| --- | ---: | ---: |
| r=h, delta=+1 | h+1 | h+1 |
| r=h, delta=0 or -1 | h-1 | h |
| r<h, delta=+1 | r | r |
| delta=0, r=h-1 | h | h |
| delta=0, r<h-1 | r | r |
| delta=-1, r=h-2 | h-1 | h-1 |
| delta=-1, r=h-1 | h-2 | h-1 |
| delta=-1, r<h-2 | r | r |

Rows with impossible indices are omitted. In particular h=1 cannot
have delta=-1. The height change in this table always refers to A(y),
including when (2) selects P(y).

The A column is the existing ECO table. For P, the only possible change
from A is retaining its last unit at the pre-push position, as in the
proof of (1). On a top lift r=h, either the preceding gate pulls the
segment left (delta=+1), or P leaves the extra unit joined at the old
position. On a singleton lift, the only additional suppressed push is
delta=-1, r=h-1. This gives exactly the P column.

Thus a full/stopped computation on width m+1 is exactly a computation on
width m with one integer r, a feedback control [r=h], and the table above.
No enumeration of the h+1 fibres is needed. This rule can be applied again
at every lower width. Keeping all those integers still retains the full
state; recursive closure of a one-step rule is not temporal acceleration.

For the [even-sector contraction](even-peak-contraction.md), the upper
choice is P when lastpos(x) and x_0 have equal parity. At its odd reduced
width, lastpos(lambda(y,r)) has parity r. The head is y_0 except for a
top lift over a root, where it increases by one. Hence this particular
feedback law also has a direct arithmetic expression in the lifted
coordinates; an explicit catalogue of modes is unnecessary.

## 3. Ordered particles and the bounded carrier

Number the units of mass from 1 through n, and let p_i be their positions.
The Catalan domain is exactly

    p_1=0,  p_i<=p_(i+1),  p_i<=i-1.

Deleting rightmost peaks truncates this list. The height of its first i
particles is i-p_i. For i<n, (2) therefore chooses a stopped sweep on
those i particles exactly when p_(i+1)=p_i. At i=n the supplied external
control makes that choice.

Every particle moves at most one cell in a sweep. Put v_1=0. For i>=2,
let g=p_i-p_(i-1), let v=v_(i-1) be the already computed velocity, and
let s=[p_(i+1)=p_i]. At i=n set s=0 for A and s=1 for P. The new velocity
is given by the following complete rule on reachable inputs:

| Old gap g | Incoming v | Outgoing v_i |
| --- | ---: | ---: |
| 0 | -1 | -1 |
| 0 | 0 | 1-s |
| 1 | -1 | 0 |
| 1 | 0 | -1 |
| 1 | +1 | 1-s |
| 2 | +1 | -1 |
| 2 | -1 or 0 | 0 |
| >=3 | any | 0 |

Then p_i'=p_i+v_i. The missing case g=0,v=+1 is unreachable: a particle
pushed right was last in its old segment, so the next old particle cannot
have shared that position.

One way to derive the table is to substitute h_i=i-p_i and
r_i=h_(i+1)-1 in Section 2. There is a minor distinction at a top lift:
the lower step is P, whose height change is +1 exactly when the ordinary
change is +1, and is zero otherwise. At a non-top lift the lower step is
A. These substitutions give all eight rows above and prove the rule
inductively from the fixed first particle. This also proves the claimed
one-cell velocity bound, without assuming it as an extra hypothesis.

The representation uses O(n log(n+1)) bits and O(n) arithmetic operations
per sweep. The bounded carrier refers to spatial evaluation of one sweep;
it does not bound the number of possible boundary histories over time.

## 4. An exact causal boundary, with a sharp speed

If two equal-width initial particle lists agree on their first k+1
entries, the first k entries agree after one step, regardless of their
outer A/P controls. Indeed the first k outputs use only those k+1 old
entries, starting with the same carrier v_1=0. Induction gives:

    agreement on the first k+t initial particles
       => agreement on the first k particles after t sweeps.          (3)

Each trajectory may choose its outer control arbitrarily at every step,
including in response to its own current state. Such choices do not enter
the first k local updates while a particle remains to their right.

The loss of one mass label per step is sharp. Start both trajectories at
R_n, take A in one and P in the other, then take A in both. At time t,
1<=t<n, they agree on the first n-t particles and differ at particle
n-t+1. This follows directly from the root expansion
A^t R_n=(n-t,1^t,0^(n-t-1)). Thus an exact fixed spatial buffer can hide
the control for a bounded time, not indefinitely.

## 5. Clock, parity and a failed shortcut

The pre-sweep terminal-one bit is [p_n=n-1], and a root is recognized by
p_n=0. For a supplied control word, the implementation returns

    (endpoint, number of sweeps, XOR of pre-sweep terminal bits).

Composition concatenates endpoints, adds durations, and XORs parities.
The word is still processed literally. With the contracted even map,
the physical clock and parity must instead be the supplied t(y),q(y)
from that contraction; the raw terminal bit is not interchangeable with
q(y).

Replacing every long stopped run by convergence to a root is invalid.
There is already a nontrivial P-cycle in C_5:

    (1,2,1,0,1) -> (3,0,1,0,1) -> (2,2,0,0,1) -> (1,2,1,0,1).

More generally any A-cycle on C_m that always has terminal coordinate
zero embeds in P on C_(m+1) by appending a singleton. The additional
boundary gate has left occupancy zero and is inert. The displayed
example comes from the terminal-avoiding three-cycle at width four.
This excludes the convergence shortcut, not efficient powering of P.

The later [constant-overhead embedding](stopped-sweep-embedding.md) gives
a stronger comparison: arbitrary ordinary A_n trajectories occur inside
P_(n+7) with every step and a specified inner terminal observable intact.
A second fixed buffer removes period-factor ambiguity with a gcd. Thus
unrestricted constant stopped runs include the original counting task;
canonical entrance or P-root basin promises require separate analysis.

## 6. Bounded audit and research decision

Run from this directory:

```sh
python -m unittest test_controlled_peak test_even_peak_contraction
python controlled_peak_audit.py > results/controlled-peak-recursion.json
```

The audit checks both particle and fibre formulas on all Catalan states
through width ten; it also compares four-step controlled compositions,
including their endpoint, elapsed time, and visit parity, through width
six. Canonical controls at widths 16, 21 and 31 use literal physical
sweeps as an independent reference and charge both complete traversals.
They validate the representation, not a reduction in orbit work.

The next useful target would be a **temporal** composition identity for
this carrier feedback, derived without reading the complete trajectory.
Neither the small carrier nor (3) supplies it. The closest earlier route
is the [lazy queue cascade](lazy-deletion-counting.md): it too has a
compact local interface but unresolved long waiting times. The new
interface retains ordered particle endpoints and an exact full/stopped
feedback rule, but no construction-cost advantage is established yet.

Consequently this bounded cycle closes the one-step representation and
the stopped-convergence shortcut. Do not expand the state catalogue or
treat another literal orbit benchmark as progress toward a fast count.
A further attempt must supply a nontrivial long-block identity, or move
to a different construction.
